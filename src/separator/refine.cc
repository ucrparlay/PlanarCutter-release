// Band refinement of a separator candidate.
//
// RefineCandidate looks for a smaller vertex separator close to a candidate X
// with one maximum-flow computation, and replaces X by it if the new separator
// still splits the piece.
//
// Terms:
//   sides A, B  The two heaviest connected components of the piece minus X, by
//               vertex weight. Every other component is "free"; its weight is
//               counted on the lighter side B.
//   band        The vertices within H hops of X, in layers: layer d holds the
//               vertices at distance d, so layer 0 is X.
//   ties        The outermost band layer of A is joined to the source, that of
//               B to the sink.
//   network     The band with every vertex v split into an arc v_in -> v_out
//               of capacity 1. A minimum source-sink cut is then a minimum
//               vertex separator between the two tied layers.
//   K           The size |X| of the candidate. Arcs that must not be cut get
//               capacity K: only a cut smaller than K is of interest, and such
//               a cut cannot contain an arc of capacity K, so K acts as
//               infinity.
//
// The flow is computed with the Boykov-Kolmogorov algorithm on one thread, and
// the new separator is the minimum cut closest to the source. For the pieces
// of the parallel path the band, the network and the cut are computed in
// parallel.
#include "src/separator/refine.h"

#include <parlay/parallel.h>
#include <parlay/primitives.h>
#include <parlay/sequence.h>

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "src/graph/embedding.h"
#include "src/util/params.h"
#include "src/util/profile.h"

namespace planarcutter {

StatCounter g_refine_calls, g_refine_improved, g_refine_gain,
    g_refine_parallel_calls, g_refine_parallel_micros;

int RefineBand(const PlanarPiece& piece) {
  return piece.weight >= g_params.big_weight ? g_params.band_big
                                             : g_params.band_small;
}

namespace {

// Runs f(0) .. f(n-1): in parallel if `parallel` is set, else on the calling
// thread.
template <class F>
void ParallelForIf(bool parallel, size_t n, F&& f) {
  if (parallel) {
    parlay::parallel_for(0, n, f);
  } else {
    for (size_t i = 0; i < n; i++) {
      f(i);
    }
  }
}

// Returns a sequence of n copies of x.
template <class T>
parlay::sequence<T> Filled(bool parallel, size_t n, T x) {
  auto s = parlay::sequence<T>::uninitialized(n);
  ParallelForIf(parallel, n, [&](size_t i) { s[i] = x; });
  return s;
}

// Replaces a by its exclusive prefix sums and returns the total.
template <class T>
T ExclusiveScan(bool parallel, parlay::sequence<T>& a) {
  if (parallel) {
    return parlay::scan_inplace(a);
  }
  T sum = 0;
  for (auto& x : a) {
    const T value = x;
    x = sum;
    sum += value;
  }
  return sum;
}

// Where a piece vertex lies relative to a separator.
enum : uint8_t { kOnSeparator = 0, kSideA = 1, kSideB = 2, kFreeSide = 3 };

// The weight and the id of a component.
using ComponentWeight = std::pair<uint64_t, uint32_t>;

// Computes the connected components of the piece minus the vertices with
// side[v] == kOnSeparator. Sets comp[v] to the component of v (kNone on the
// separator) and returns the components with their weights. Components are
// numbered in order of their smallest vertex on both paths: the sequential
// one runs a DFS from each smallest unvisited vertex, the parallel one uses
// union-find, whose roots are the smallest vertices.
std::vector<ComponentWeight> ComponentWeights(
    const PlanarPiece& piece, const parlay::sequence<uint8_t>& side,
    bool parallel, parlay::sequence<uint32_t>& comp) {
  const uint32_t num_real = piece.num_real;
  std::vector<ComponentWeight> weights;
  if (!parallel) {
    comp = Filled<uint32_t>(false, num_real, kNone);
    std::vector<uint32_t> stack;
    for (uint32_t start = 0; start < num_real; start++) {
      if (side[start] == kOnSeparator || comp[start] != kNone) {
        continue;
      }
      const uint32_t c = weights.size();
      uint64_t weight = 0;
      stack.push_back(start);
      comp[start] = c;
      while (!stack.empty()) {
        const uint32_t v = stack.back();
        stack.pop_back();
        weight += WeightOf(piece.gid[v]);
        for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
          const uint32_t u = piece.adj[a];
          if (side[u] != kOnSeparator && comp[u] == kNone) {
            comp[u] = c;
            stack.push_back(u);
          }
        }
      }
      weights.push_back({weight, c});
    }
    return weights;
  }
  UnionFind uf(num_real);
  parlay::parallel_for(0, piece.num_edges, [&](size_t e) {
    const uint32_t u = piece.edge_u[e], v = piece.edge_v[e];
    if (side[u] != kOnSeparator && side[v] != kOnSeparator) {
      uf.Unite(u, v);
    }
  });
  // kOnSeparator is 0, so side doubles as the "active" flags.
  parlay::sequence<uint32_t> comp_size;
  const uint32_t num_comps =
      LabelComponents(uf, num_real, side.begin(), comp, comp_size);
  parlay::sequence<uint64_t> comp_weight;
  if (g_vertex_weight.empty()) {
    comp_weight = parlay::map(
        comp_size, [](uint32_t size) { return static_cast<uint64_t>(size); });
  } else {
    // Separator vertices go to an extra bucket that is ignored.
    auto keyed_weights = parlay::delayed_tabulate(num_real, [&](uint32_t v) {
      const bool in_comp = side[v] != kOnSeparator;
      return std::make_pair(
          in_comp ? comp[v] : num_comps,
          in_comp ? static_cast<uint64_t>(g_vertex_weight[piece.gid[v]]) : 0);
    });
    comp_weight = parlay::reduce_by_index(keyed_weights, num_comps + 1);
  }
  for (uint32_t c = 0; c < num_comps; c++) {
    weights.push_back({comp_weight[c], c});
  }
  return weights;
}

// Determines the sides of the separator sep. A is the heaviest component of
// the piece minus sep and B the second heaviest (among equal weights, the
// larger component id wins); all other components are free and their weight is
// added to B. Sets side[v], weight_a and weight_b. Returns the number of
// components; A and B both exist iff it is at least 2.
uint32_t TwoHeaviestSides(const PlanarPiece& piece,
                          const parlay::sequence<uint32_t>& sep, bool parallel,
                          parlay::sequence<uint8_t>& side, uint64_t& weight_a,
                          uint64_t& weight_b) {
  side = Filled<uint8_t>(parallel, piece.num_real, kFreeSide);
  for (uint32_t v : sep) {
    side[v] = kOnSeparator;
  }
  parlay::sequence<uint32_t> comp;
  std::vector<ComponentWeight> weights =
      ComponentWeights(piece, side, parallel, comp);
  std::sort(weights.rbegin(), weights.rend());  // heaviest first
  const uint32_t comp_a = weights.size() > 0 ? weights[0].second : kNone,
                 comp_b = weights.size() > 1 ? weights[1].second : kNone;
  weight_a = weights.size() > 0 ? weights[0].first : 0;
  weight_b = weights.size() > 1 ? weights[1].first : 0;
  for (size_t i = 2; i < weights.size(); i++) {
    weight_b += weights[i].first;
  }
  ParallelForIf(parallel, piece.num_real, [&](size_t v) {
    if (side[v] != kOnSeparator) {
      side[v] = comp[v] == comp_a   ? kSideA
                : comp[v] == comp_b ? kSideB
                                    : kFreeSide;
    }
  });
  return weights.size();
}

// The band around a separator and its ties. Band vertices are numbered layer
// by layer; these numbers are the band ids 0 .. size()-1.
struct Band {
  // Build the band and everything derived from it in parallel.
  bool parallel = false;
  // Band id -> piece vertex.
  parlay::sequence<uint32_t> vertex;
  // Piece vertex -> band id, kNone outside the band.
  parlay::sequence<uint32_t> band_id;
  // Band id -> hops from the separator. A byte suffices because band widths
  // are limited to 255.
  parlay::sequence<uint8_t> layer;
  // Band id -> whether the vertex is tied to the source / to the sink.
  parlay::sequence<uint8_t> to_source, to_sink;

  uint32_t size() const { return vertex.size(); }
};

// Returns the next BFS layer: the neighbours of the layer cur that are not in
// the band yet. Each is claimed once by marking its band_id. The sequential
// version returns them in discovery order; the parallel one in an arbitrary
// order, which the caller sorts.
parlay::sequence<uint32_t> NextLayer(const PlanarPiece& piece,
                                     const parlay::sequence<uint32_t>& cur,
                                     parlay::sequence<uint32_t>& band_id,
                                     bool parallel) {
  // Placeholder band id of a vertex of the next layer until BuildBand numbers
  // the layer.
  constexpr uint32_t kClaimed = kNone - 1;
  if (!parallel) {
    parlay::sequence<uint32_t> next;
    for (uint32_t v : cur) {
      for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
        const uint32_t u = piece.adj[a];
        if (band_id[u] == kNone) {
          band_id[u] = kClaimed;
          next.push_back(u);
        }
      }
    }
    return next;
  }
  return parlay::flatten(parlay::map(cur, [&](uint32_t v) {
    std::vector<uint32_t> found;
    for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
      const uint32_t u = piece.adj[a];
      if (band_id[u] == kNone &&
          __sync_bool_compare_and_swap(&band_id[u], kNone, kClaimed)) {
        found.push_back(u);
      }
    }
    return found;
  }));
}

// Builds the band of band_hops hops around sep by a layered BFS in the piece.
// The parallel version sorts every layer by vertex id, which makes the band
// ids independent of the schedule.
void BuildBand(const PlanarPiece& piece, const parlay::sequence<uint32_t>& sep,
               int band_hops, Band& band) {
  const bool parallel = band.parallel;
  band.band_id = Filled<uint32_t>(parallel, piece.num_real, kNone);
  std::vector<parlay::sequence<uint32_t>> layers(band_hops + 1);
  parlay::sequence<uint32_t> cur(sep.begin(), sep.end());
  uint32_t band_size = 0;
  for (int d = 0; !cur.empty(); d++) {
    if (parallel) {
      cur = parlay::sort(cur);
    }
    ParallelForIf(parallel, cur.size(), [&](size_t i) {
      band.band_id[cur[i]] = band_size + static_cast<uint32_t>(i);
    });
    band_size += cur.size();
    parlay::sequence<uint32_t> next =
        d < band_hops ? NextLayer(piece, cur, band.band_id, parallel)
                      : parlay::sequence<uint32_t>();
    layers[d] = std::move(cur);
    cur = std::move(next);
  }
  band.vertex = parlay::sequence<uint32_t>::uninitialized(band_size);
  band.layer = parlay::sequence<uint8_t>::uninitialized(band_size);
  size_t offset = 0;
  for (int d = 0; d <= band_hops; d++) {
    const parlay::sequence<uint32_t>& layer = layers[d];
    ParallelForIf(parallel, layer.size(), [&](size_t i) {
      band.vertex[offset + i] = layer[i];
      band.layer[offset + i] = static_cast<uint8_t>(d);
    });
    offset += layer.size();
  }
}

// Ties the outermost band layer of side A to the source and that of side B to
// the sink; the separator and the free components stay untied. A band vertex
// with a neighbour outside the band lies in the last layer, so the outermost
// layer of a side is its band border, or simply its last layer if the side
// ends inside the band. Returns false if A or B has no vertex in the band,
// which happens for a band of 0 hops.
bool TieOutermostLayers(const parlay::sequence<uint8_t>& side, Band& band) {
  const uint32_t band_size = band.size();
  int last_a = 0, last_b = 0;
  for (uint32_t i = 0; i < band_size; i++) {
    const uint8_t s = side[band.vertex[i]];
    if (s == kSideA) {
      last_a = std::max<int>(last_a, band.layer[i]);
    } else if (s == kSideB) {
      last_b = std::max<int>(last_b, band.layer[i]);
    }
  }
  if (last_a == 0 || last_b == 0) {
    return false;
  }
  band.to_source = parlay::sequence<uint8_t>::uninitialized(band_size);
  band.to_sink = parlay::sequence<uint8_t>::uninitialized(band_size);
  ParallelForIf(band.parallel, band_size, [&](size_t i) {
    const uint8_t s = side[band.vertex[i]];
    band.to_source[i] = s == kSideA && band.layer[i] == last_a;
    band.to_sink[i] = s == kSideB && band.layer[i] == last_b;
  });
  return true;
}

// The flow network of a band in CSR form. Every arc is stored together with
// its reverse arc, which starts with capacity 0.
//
// Band vertex i has the nodes in_i = 2i and out_i = 2i + 1; the source and the
// sink are the last two nodes. Let j_1 .. j_d be the band neighbours of i in
// adjacency order, and c_i = 1, or K if i is a non-core vertex (those are
// never cut). The arcs of each node are stored in this order:
//
//   in_i:   in_i -> out_i (c_i);  reverse of out_j -> in_i for j = j_1 .. j_d;
//           reverse of source -> in_i
//   out_i:  reverse of in_i -> out_i;  out_i -> in_j (K) for j = j_1 .. j_d;
//           out_i -> sink (K)
//   source: source -> in_i (K) for every i tied to the source, by band id
//   sink:   reverse of out_i -> sink for every i tied to the sink, by band id
//
// The last arc of in_i / out_i exists only if i is tied to the source / sink.
struct Network {
  uint32_t num_nodes = 0, source = 0, sink = 0;
  // The arcs of node x are first[x] .. first[x + 1] - 1.
  parlay::sequence<uint64_t> first;
  // Per arc: its head, the index of its reverse arc, its residual capacity.
  parlay::sequence<uint32_t> to, rev;
  parlay::sequence<int> capacity;
};

// Sizes the nodes of the network and fills net.first. Also sets
// source_pos[i] / sink_pos[i] to the position of band vertex i's arc among the
// arcs of the source / sink. Returns the number of arcs.
uint64_t LayOutArcs(const PlanarPiece& piece, const Band& band, Network& net,
                    parlay::sequence<uint32_t>& source_pos,
                    parlay::sequence<uint32_t>& sink_pos) {
  const bool parallel = band.parallel;
  const uint32_t band_size = band.size();
  source_pos = parlay::sequence<uint32_t>::uninitialized(band_size);
  sink_pos = parlay::sequence<uint32_t>::uninitialized(band_size);
  parlay::sequence<uint64_t>& first = net.first;
  first = parlay::sequence<uint64_t>::uninitialized(net.num_nodes + 1);
  // First the degree of every node, then one exclusive scan turns the degrees
  // into offsets. The degrees of the source and the sink are the numbers of
  // ties, which the scans of the tie flags return.
  ParallelForIf(parallel, band_size, [&](size_t i) {
    const uint32_t v = band.vertex[i];
    uint32_t num_neighbors = 0;
    for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
      num_neighbors += band.band_id[piece.adj[a]] != kNone;
    }
    source_pos[i] = band.to_source[i];
    sink_pos[i] = band.to_sink[i];
    first[2 * i] = 1 + num_neighbors + band.to_source[i];
    first[2 * i + 1] = 1 + num_neighbors + band.to_sink[i];
  });
  first[net.source] = ExclusiveScan(parallel, source_pos);
  first[net.sink] = ExclusiveScan(parallel, sink_pos);
  first[net.num_nodes] = 0;
  return ExclusiveScan(parallel, first);
}

// Returns the index, among the band neighbours of band vertex j, of the
// occurrence-th occurrence (0-based) of the piece vertex v. Parallel edges
// make a neighbour occur several times; the n-th occurrence of u at v is
// paired with the n-th occurrence of v at u.
uint32_t NeighborSlot(const PlanarPiece& piece, const Band& band, uint32_t j,
                      uint32_t v, uint32_t occurrence) {
  const uint32_t vj = band.vertex[j];
  uint32_t slot = 0;
  for (uint32_t a = piece.rot_first[vj]; a < piece.rot_first[vj + 1]; a++) {
    const uint32_t u = piece.adj[a];
    if (band.band_id[u] == kNone) {
      continue;
    }
    if (u == v) {
      if (occurrence == 0) {
        return slot;
      }
      occurrence--;
    }
    slot++;
  }
  return kNone;
}

// Builds the network of the band; inf_cap is the capacity K of the arcs that
// must not be cut.
void BuildNetwork(const PlanarPiece& piece, const Band& band, int inf_cap,
                  Network& net) {
  const bool parallel = band.parallel;
  const uint32_t band_size = band.size(), source = 2 * band_size,
                 sink = 2 * band_size + 1;
  net.num_nodes = 2 * band_size + 2;
  net.source = source;
  net.sink = sink;
  parlay::sequence<uint32_t> source_pos, sink_pos;
  const uint64_t num_arcs = LayOutArcs(piece, band, net, source_pos, sink_pos);
  const parlay::sequence<uint64_t>& first = net.first;
  net.to = parlay::sequence<uint32_t>::uninitialized(num_arcs);
  net.rev = parlay::sequence<uint32_t>::uninitialized(num_arcs);
  net.capacity = parlay::sequence<int>::uninitialized(num_arcs);
  parlay::sequence<uint32_t>& to = net.to;
  parlay::sequence<uint32_t>& rev = net.rev;
  parlay::sequence<int>& cap = net.capacity;
  ParallelForIf(parallel, band_size, [&](size_t i) {
    const uint32_t v = band.vertex[i];
    // The first arcs of in_i and of out_i.
    const uint64_t in = first[2 * i], out = first[2 * i + 1];
    to[in] = 2 * i + 1;
    cap[in] = piece.NonCoreClass(v) ? inf_cap : 1;
    rev[in] = out;
    to[out] = 2 * i;
    cap[out] = 0;
    rev[out] = in;
    uint32_t slot = 0;  // band neighbours of i so far
    for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
      const uint32_t u = piece.adj[a], j = band.band_id[u];
      if (j == kNone) {
        continue;
      }
      uint32_t occurrence = 0;
      for (uint32_t b = piece.rot_first[v]; b < a; b++) {
        occurrence += piece.adj[b] == u;
      }
      const uint32_t peer_slot = NeighborSlot(piece, band, j, v, occurrence);
      // out_i -> in_j.
      to[out + 1 + slot] = 2 * j;
      cap[out + 1 + slot] = inf_cap;
      rev[out + 1 + slot] = first[2 * j] + 1 + peer_slot;
      // The reverse of out_j -> in_i.
      to[in + 1 + slot] = 2 * j + 1;
      cap[in + 1 + slot] = 0;
      rev[in + 1 + slot] = first[2 * j + 1] + 1 + peer_slot;
      slot++;
    }
    if (band.to_source[i]) {
      // source -> in_i and its reverse.
      const uint64_t at_node = in + 1 + slot,
                     at_source = first[source] + source_pos[i];
      to[at_source] = 2 * i;
      cap[at_source] = inf_cap;
      rev[at_source] = at_node;
      to[at_node] = source;
      cap[at_node] = 0;
      rev[at_node] = at_source;
    }
    if (band.to_sink[i]) {
      // out_i -> sink and its reverse.
      const uint64_t at_node = out + 1 + slot,
                     at_sink = first[sink] + sink_pos[i];
      to[at_node] = sink;
      cap[at_node] = inf_cap;
      rev[at_node] = at_sink;
      to[at_sink] = 2 * i + 1;
      cap[at_sink] = 0;
      rev[at_sink] = at_node;
    }
  });
}

// Computes a maximum flow from net.source to net.sink with the
// Boykov-Kolmogorov algorithm, stopping as soon as the flow reaches inf_cap
// (= K: such a flow proves that there is no cut below K). Leaves the residual
// capacities in net.capacity, sets num_augmentations and returns the flow.
//
// Two search trees, one rooted at the source and one at the sink, are kept
// across augmentations. Each round has three stages:
//   grow     Expand the trees from a FIFO of active nodes along residual arcs
//            until an arc joins the two trees.
//   augment  Push the bottleneck along the source path, the joining arc and
//            the sink path. A tree arc that gets saturated orphans its child.
//   adopt    Give every orphan a new parent in its own tree whose path still
//            reaches the root, preferring the one closest to the root. An
//            orphan without such a parent becomes free and orphans its
//            children.
int BoykovKolmogorovFlow(Network& net, int inf_cap,
                         uint64_t& num_augmentations) {
  const uint32_t num_nodes = net.num_nodes, source = net.source,
                 sink = net.sink;
  const uint64_t* first = net.first.begin();
  const uint32_t* to = net.to.begin();
  const uint32_t* rev = net.rev.begin();
  int* cap = net.capacity.begin();
  enum : uint8_t { kFreeNode = 0, kSourceTree = 1, kSinkTree = 2 };
  // parent_arc[x] is the arc parent -> x for a node of the source tree and the
  // arc x -> parent for a node of the sink tree; either way, the arc on which
  // flow moves towards the sink. The roots, the orphans and the free nodes
  // have the special values below.
  const uint64_t kNoArc = UINT64_MAX, kRoot = kNoArc - 1, kOrphan = kNoArc - 2;
  std::vector<uint8_t> tree(num_nodes, kFreeNode), active(num_nodes, 0);
  std::vector<uint64_t> parent_arc(num_nodes, kNoArc);
  // stamp[x] == epoch means that x's path to its root has been verified since
  // the last augmentation; dist[x] is then the length of that path.
  std::vector<uint32_t> stamp(num_nodes, 0), dist(num_nodes, 0);
  // The FIFO of active nodes is queue[head ..].
  std::vector<uint32_t> queue;
  size_t head = 0;
  std::vector<uint32_t> orphans;
  uint32_t epoch = 1;

  auto activate = [&](uint32_t x) {
    if (!active[x]) {
      active[x] = 1;
      queue.push_back(x);
    }
  };
  auto parent_of = [&](uint32_t x) -> uint32_t {
    const uint64_t arc = parent_arc[x];
    return tree[x] == kSourceTree ? to[rev[arc]] : to[arc];
  };

  // Returns an arc with residual capacity that leads from the source tree to
  // the sink tree, or kNoArc if neither tree can grow any further.
  auto grow = [&]() -> uint64_t {
    for (; head < queue.size(); head++) {
      const uint32_t p = queue[head];
      const uint8_t p_tree = tree[p];
      if (p_tree != kFreeNode) {
        for (uint64_t b = first[p]; b < first[p + 1]; b++) {
          const uint32_t q = to[b];
          // The arc p -> q in the source tree, q -> p in the sink tree.
          const uint64_t arc = p_tree == kSourceTree ? b : rev[b];
          if (cap[arc] <= 0) {
            continue;
          }
          if (tree[q] == kFreeNode) {
            tree[q] = p_tree;
            parent_arc[q] = arc;
            stamp[q] = stamp[p];
            dist[q] = dist[p] + 1;
            activate(q);
          } else if (tree[q] != p_tree) {
            // p stays at the head of the queue, so its remaining arcs are
            // scanned in the next round.
            return arc;
          }
        }
      }
      active[p] = 0;
    }
    return kNoArc;
  };

  // Pushes amount along the tree path from x to root. A tree arc that gets
  // saturated makes its child an orphan.
  auto push_to_root = [&](uint32_t x, uint32_t root, int amount) {
    while (x != root) {
      const uint64_t arc = parent_arc[x];
      const uint32_t parent = parent_of(x);
      cap[arc] -= amount;
      cap[rev[arc]] += amount;
      if (cap[arc] == 0) {
        parent_arc[x] = kOrphan;
        orphans.push_back(x);
      }
      x = parent;
    }
  };

  // Augments along the path through the joining arc by its bottleneck, capped
  // at inf_cap - flow. Returns the amount pushed.
  auto augment = [&](uint64_t joining_arc, int flow) -> int {
    // The joining arc leads from a node of the source tree to one of the sink
    // tree.
    const uint32_t source_end = to[rev[joining_arc]],
                   sink_end = to[joining_arc];
    int amount = std::min(cap[joining_arc], inf_cap - flow);
    for (uint32_t x = source_end; x != source; x = parent_of(x)) {
      amount = std::min(amount, cap[parent_arc[x]]);
    }
    for (uint32_t x = sink_end; x != sink; x = parent_of(x)) {
      amount = std::min(amount, cap[parent_arc[x]]);
    }
    cap[joining_arc] -= amount;
    cap[rev[joining_arc]] += amount;
    push_to_root(source_end, source, amount);
    push_to_root(sink_end, sink, amount);
    return amount;
  };

  // Sets d to the length of q's path to its root. Returns false if the path
  // runs into an orphan or a free node instead.
  auto root_distance = [&](uint32_t q, uint32_t& d) -> bool {
    d = 0;
    for (uint32_t x = q;; x = parent_of(x), d++) {
      if (stamp[x] == epoch) {
        d += dist[x];
        return true;
      }
      const uint64_t arc = parent_arc[x];
      if (arc == kRoot) {
        stamp[x] = epoch;
        dist[x] = 0;
        return true;
      }
      if (arc == kOrphan || arc == kNoArc) {
        return false;
      }
    }
  };

  auto adopt_orphans = [&]() {
    while (!orphans.empty()) {
      const uint32_t p = orphans.back();
      orphans.pop_back();
      const uint8_t p_tree = tree[p];
      uint64_t best_arc = kNoArc;
      uint32_t best_dist = UINT32_MAX;
      for (uint64_t b = first[p]; b < first[p + 1]; b++) {
        const uint32_t q = to[b];
        if (tree[q] != p_tree) {
          continue;
        }
        // The arc q -> p in the source tree, p -> q in the sink tree.
        const uint64_t arc = p_tree == kSourceTree ? rev[b] : b;
        uint32_t d;
        if (cap[arc] <= 0 || !root_distance(q, d)) {
          continue;
        }
        if (d < best_dist) {
          best_dist = d;
          best_arc = arc;
        }
        // Remember the distances along q's path.
        for (uint32_t x = q, dx = d; stamp[x] != epoch;
             x = parent_of(x), dx--) {
          stamp[x] = epoch;
          dist[x] = dx;
        }
      }
      if (best_arc != kNoArc) {
        parent_arc[p] = best_arc;
        stamp[p] = epoch;
        dist[p] = best_dist + 1;
        continue;
      }
      // No new parent: p becomes free. Its tree neighbours that could reach it
      // become active, since they may grow into p again, and its children
      // become orphans.
      for (uint64_t b = first[p]; b < first[p + 1]; b++) {
        const uint32_t q = to[b];
        if (tree[q] != p_tree) {
          continue;
        }
        const uint64_t arc = p_tree == kSourceTree ? rev[b] : b;
        if (cap[arc] > 0) {
          activate(q);
        }
        const uint64_t q_arc = parent_arc[q];
        if (q_arc != kRoot && q_arc != kOrphan && q_arc != kNoArc &&
            parent_of(q) == p) {
          parent_arc[q] = kOrphan;
          orphans.push_back(q);
        }
      }
      tree[p] = kFreeNode;
      parent_arc[p] = kNoArc;
    }
  };

  // Once the processed prefix of the queue is this long and makes up more than
  // half of it, it is dropped.
  constexpr size_t kQueueCompactMin = 1u << 20;

  tree[source] = kSourceTree;
  parent_arc[source] = kRoot;
  tree[sink] = kSinkTree;
  parent_arc[sink] = kRoot;
  stamp[source] = stamp[sink] = epoch;
  activate(source);
  activate(sink);
  int flow = 0;
  num_augmentations = 0;
  while (flow < inf_cap) {
    const uint64_t joining_arc = grow();
    if (joining_arc == kNoArc) {
      break;
    }
    if (head > kQueueCompactMin && head * 2 > queue.size()) {
      queue.erase(queue.begin(), queue.begin() + head);
      head = 0;
    }
    flow += augment(joining_arc, flow);
    num_augmentations++;
    epoch++;
    adopt_orphans();
  }
  return flow;
}

// Returns, per node, whether it can be reached from the source along arcs with
// residual capacity. A BFS; the parallel version claims nodes by CAS.
parlay::sequence<uint8_t> ResidualReach(const Network& net, bool parallel) {
  const uint64_t* first = net.first.begin();
  const uint32_t* to = net.to.begin();
  const int* cap = net.capacity.begin();
  parlay::sequence<uint8_t> reach = Filled<uint8_t>(parallel, net.num_nodes, 0);
  reach[net.source] = 1;
  if (!parallel) {
    std::vector<uint32_t> queue{net.source};
    for (size_t head = 0; head < queue.size(); head++) {
      const uint32_t x = queue[head];
      for (uint64_t b = first[x]; b < first[x + 1]; b++) {
        if (cap[b] > 0 && !reach[to[b]]) {
          reach[to[b]] = 1;
          queue.push_back(to[b]);
        }
      }
    }
    return reach;
  }
  parlay::sequence<uint32_t> frontier(1, net.source);
  while (!frontier.empty()) {
    frontier = parlay::flatten(parlay::map(frontier, [&](uint32_t x) {
      std::vector<uint32_t> found;
      for (uint64_t b = first[x]; b < first[x + 1]; b++) {
        const uint32_t y = to[b];
        if (cap[b] > 0 && !reach[y] &&
            __sync_bool_compare_and_swap(&reach[y], uint8_t{0}, uint8_t{1})) {
          found.push_back(y);
        }
      }
      return found;
    }));
  }
  return reach;
}

// Returns the minimum cut closest to the source as piece vertices, in band-id
// order: the band vertices whose in node is reachable from the source in the
// residual network while their out node is not.
parlay::sequence<uint32_t> CutVertices(const Band& band,
                                       const parlay::sequence<uint8_t>& reach) {
  const uint32_t band_size = band.size();
  auto is_cut = [&](uint32_t i) { return reach[2 * i] && !reach[2 * i + 1]; };
  if (!band.parallel) {
    parlay::sequence<uint32_t> cut;
    for (uint32_t i = 0; i < band_size; i++) {
      if (is_cut(i)) {
        cut.push_back(band.vertex[i]);
      }
    }
    return cut;
  }
  auto ids = parlay::filter(parlay::iota<uint32_t>(band_size), is_cut);
  return parlay::map(ids, [&](uint32_t i) { return band.vertex[i]; });
}

// Computes the minimum vertex cut of the band between the two ties and stores
// it in cut if it is smaller than K = inf_cap. A cut of value F < K contains
// no arc of capacity K, so it consists of exactly F arcs v_in -> v_out, i.e.
// of F vertices. Returns true iff 0 < F < K; F = 0 means that the ties are not
// connected inside the band. big selects the profile class.
bool MinCut(const PlanarPiece& piece, const Band& band, int inf_cap, bool big,
            parlay::sequence<uint32_t>& cut) {
  const double network_start = ProfileNow();
  Network net;
  BuildNetwork(piece, band, inf_cap, net);
  const double flow_start = ProfileNow();
  uint64_t num_augmentations;
  const int flow = BoykovKolmogorovFlow(net, inf_cap, num_augmentations);
  const double cut_start = ProfileNow();
  ProfileRefine(big, kRefineNetwork, flow_start - network_start);
  ProfileRefine(big, kRefineFlow, cut_start - flow_start);
  ProfileRefineCounts(big, band.size(), num_augmentations);
  if (flow == 0 || flow >= inf_cap) {
    return false;
  }
  cut = CutVertices(band, ResidualReach(net, band.parallel));
  ProfileRefine(big, kRefineCut, ProfileNow() - cut_start);
  return true;
}

// The body of RefineCandidate: sides of the candidate, band, ties, minimum
// cut, sides of the cut.
bool Refine(const PlanarPiece& piece, Candidate& cand, int band_hops,
            bool parallel) {
  const bool big = piece.weight >= g_params.big_weight;
  const double region_start = ProfileNow();
  Band band;
  band.parallel = parallel;
  parlay::sequence<uint8_t> side;
  uint64_t weight_a, weight_b;
  bool tied = TwoHeaviestSides(piece, cand.sep, parallel, side, weight_a,
                               weight_b) >= 2;
  if (tied) {
    BuildBand(piece, cand.sep, band_hops, band);
    tied = TieOutermostLayers(side, band);
  }
  ProfileRefine(big, kRefineRegion, ProfileNow() - region_start);
  parlay::sequence<uint32_t> cut;
  if (!tied || !MinCut(piece, band, static_cast<int>(cand.k), big, cut)) {
    return false;
  }
  // The cut is accepted if the piece minus the cut still has two sides. They
  // replace those of the candidate, even if the ratio gets worse.
  if (TwoHeaviestSides(piece, cut, parallel, side, weight_a, weight_b) < 2) {
    return false;
  }
  g_refine_improved++;
  g_refine_gain += cand.k - cut.size();
  cand.k = cut.size();
  cand.sep = std::move(cut);
  cand.side_a = weight_a;
  cand.side_b = weight_b;
  cand.ratio =
      SeparatorRatio(cand.k, static_cast<double>(std::min(weight_a, weight_b)));
  return true;
}

}  // namespace

bool RefineCandidate(const PlanarPiece& piece, Candidate& cand, int band_hops,
                     bool parallel) {
  g_refine_calls++;
  const double start = ProfileNow();
  const bool improved = Refine(piece, cand, band_hops, parallel);
  if (parallel) {
    g_refine_parallel_calls++;
    g_refine_parallel_micros +=
        static_cast<uint64_t>((ProfileNow() - start) * 1e6);
  }
  return improved;
}

}  // namespace planarcutter
