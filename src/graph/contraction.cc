// Contraction of the full graph to its core graph, and expansion of the core
// graph's nested-dissection order to an order of all vertices.
//
// Terms:
//   pendant tree   a tree attached to the rest of the graph by one vertex;
//                  found by peeling degree-1 vertices round by round
//                  (g_non_core, g_peel_round).
//   chain          a path u - x1 - ... - xk - w (k >= 1) whose interiors
//                  x1..xk have degree 2 once the pendant trees are removed,
//                  and whose ends u <= w are core vertices.
//   chain edge     the contracted edge u - w of a chain. It is drawn as the
//                  polyline of the chain's k + 1 original segments, so a
//                  crossing of a segment becomes a crossing of the chain edge
//                  at parameter (segment index + parameter on the segment).
//   promotion      making a chain interior a core vertex, where a polyline
//                  edge would break an assumption of the separator search
//                  (see PromoteInteriors).
//   vertex weight  the number of original vertices a core vertex stands for:
//                  itself, the pendant trees hanging from it, and half of
//                  every chain it ends.
//
// ContractedND finds the chains (FindChains), builds the contracted graph and
// its vertex weights, swaps them into the globals for the nested dissection,
// and expands the resulting order (ExpandOrder).
#include "src/graph/contraction.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <tuple>
#include <utility>
#include <vector>

#include "src/graph/embedding.h"
#include "src/graph/graph.h"
#include "src/nd/tree_order.h"
#include "src/util/common.h"
#include "src/util/params.h"

namespace planarcutter {
namespace {

// Promotions that enable further promotions are rare; more rounds than this
// mean a bug.
constexpr int kMaxPromotionRounds = 20;

bool IsTree(uint32_t v) { return g_non_core[v] == 1; }

// The chains of the full graph. Chain c runs
//   u[c] -> interior[first[c]] -> ... -> interior[first[c + 1] - 1] -> w[c].
// A chain with k interiors has k + 1 edges, so in the shared edge array chain
// c owns the slots edge[first[c] + c .. first[c + 1] + c].
struct Chains {
  uint32_t count = 0;
  parlay::sequence<uint32_t> u, w;      // ends, u <= w
  parlay::sequence<uint32_t> first;     // count + 1 offsets into interior
  parlay::sequence<uint32_t> interior;  // interior vertices, walking from u
  parlay::sequence<uint32_t> edge;      // full-graph edges, walking from u

  // Number of interiors (>= 1).
  uint32_t Length(uint32_t c) const { return first[c + 1] - first[c]; }
  // Edge j = 0 .. Length(c) of the walk; it runs from point j to point j + 1.
  uint32_t EdgeAt(uint32_t c, uint32_t j) const {
    return edge[first[c] + c + j];
  }
  // Point j = 0 .. Length(c) of the walk: u, then the interiors.
  uint32_t PointAt(uint32_t c, uint32_t j) const {
    return j == 0 ? u[c] : interior[first[c] + j - 1];
  }
};

// Walks the chain that leaves core vertex u through adjacency slot a of
// g_graph. Calls on_interior(x, e) for every interior x, entered through edge
// e, and returns (end core vertex, last edge, number of interiors).
template <class F>
std::tuple<uint32_t, uint32_t, uint32_t> WalkChain(
    const parlay::sequence<uint8_t>& core, uint32_t u, uint32_t a,
    F&& on_interior) {
  uint32_t prev = u, cur = g_graph.adj[a], e = g_graph.adj_edge[a], len = 0;
  while (!core[cur]) {
    on_interior(cur, e);
    len++;
    // The walk continues to the neighbour that is neither the previous vertex
    // nor a tree vertex.
    uint32_t next = kNone, next_edge = kNone;
    for (uint32_t b = g_graph.adj_first[cur]; b < g_graph.adj_first[cur + 1];
         b++) {
      uint32_t w = g_graph.adj[b];
      if (w == prev || IsTree(w)) {
        continue;
      }
      next = w;
      next_edge = g_graph.adj_edge[b];
      break;
    }
    if (next == kNone) {
      fprintf(stderr, "[contract] chain walk stuck at %u\n", cur);
      exit(1);
    }
    prev = cur;
    cur = next;
    e = next_edge;
  }
  return {cur, e, len};
}

// Returns all chains for the given core classification. Every chain is walked
// from both ends and kept from its canonical end: the smaller end vertex, or,
// for a loop (u == w), the end whose first edge is smaller than its last edge.
Chains WalkChains(const parlay::sequence<uint8_t>& core) {
  const uint32_t n = g_graph.num_vertices;
  auto is_chain_interior = [&](uint32_t x) { return !core[x] && !IsTree(x); };
  // A chain start is an adjacency slot that leads from a core vertex (its
  // owner) into a chain interior.
  auto [start_offset, num_starts] =
      parlay::scan(parlay::tabulate(n, [&](uint32_t u) {
        uint32_t c = 0;
        if (core[u]) {
          for (uint32_t a = g_graph.adj_first[u]; a < g_graph.adj_first[u + 1];
               a++) {
            c += is_chain_interior(g_graph.adj[a]);
          }
        }
        return c;
      }));
  parlay::sequence<uint32_t> starts(num_starts), owner(num_starts);
  parlay::parallel_for(0, n, [&](size_t u) {
    if (!core[u]) {
      return;
    }
    uint32_t k = start_offset[u];
    for (uint32_t a = g_graph.adj_first[u]; a < g_graph.adj_first[u + 1]; a++) {
      if (is_chain_interior(g_graph.adj[a])) {
        starts[k] = a;
        owner[k] = u;
        k++;
      }
    }
  });
  // First pass: the other end and the length of the chain of every start.
  parlay::sequence<uint32_t> other_end(num_starts), length(num_starts);
  parlay::sequence<uint8_t> keep(num_starts);
  parlay::parallel_for(0, num_starts, [&](size_t i) {
    uint32_t u = owner[i];
    auto [w, last_edge, len] =
        WalkChain(core, u, starts[i], [](uint32_t, uint32_t) {});
    other_end[i] = w;
    length[i] = len;
    keep[i] = (u < w) || (u == w && g_graph.adj_edge[starts[i]] < last_edge);
  });
  auto kept = parlay::pack_index<uint32_t>(keep);
  Chains chains;
  const uint32_t num_chains = chains.count = kept.size();
  chains.u =
      parlay::tabulate(num_chains, [&](uint32_t c) { return owner[kept[c]]; });
  chains.w = parlay::tabulate(num_chains,
                              [&](uint32_t c) { return other_end[kept[c]]; });
  auto [offsets, total] = parlay::scan(parlay::tabulate(
      num_chains, [&](uint32_t c) { return length[kept[c]]; }));
  chains.first = parlay::sequence<uint32_t>(num_chains + 1);
  parlay::parallel_for(0, num_chains,
                       [&](size_t c) { chains.first[c] = offsets[c]; });
  chains.first[num_chains] = total;
  chains.interior = parlay::sequence<uint32_t>(total);
  chains.edge = parlay::sequence<uint32_t>(total + num_chains);
  // Second pass: the interiors and edges of the kept chains.
  parlay::parallel_for(0, num_chains, [&](size_t c) {
    uint32_t k = chains.first[c], q = chains.first[c] + c;
    auto [w, last_edge, len] = WalkChain(core, chains.u[c], starts[kept[c]],
                                         [&](uint32_t x, uint32_t e) {
                                           chains.interior[k++] = x;
                                           chains.edge[q++] = e;
                                         });
    chains.edge[q] = last_edge;
  });
  return chains;
}

// Returns a flag per vertex: 1 for the chain interiors that have to become
// core vertices. The rules:
//   (0) Cycles without a core vertex (the interiors that no chain walk
//       reached): all their vertices. There is no core vertex to attach a
//       chain edge to.
//   (1) A chain with an interior point lexicographically before both its
//       ends: its leftmost interior point. Then the leftmost point of every
//       piece is a vertex, which finding the outer face of a piece relies on.
//   (2) A loop (u == w): its middle interior.
//   (3) Parallel chains, and chains parallel to a core-core edge: the middle
//       interior of every chain but the first. With (2) this keeps the
//       contracted graph simple.
//   (4) A chain that crosses itself: the interior after the earlier of the
//       two crossing segments. The planarization needs the two edges of a
//       crossing to be different.
parlay::sequence<uint8_t> PromoteInteriors(
    const Chains& chains, const parlay::sequence<uint8_t>& core) {
  const uint32_t n = g_graph.num_vertices, m = g_graph.num_edges,
                 num_chains = chains.count;
  parlay::sequence<uint8_t> promote(n, 0);
  auto lex_less = [&](uint32_t a, uint32_t b) {
    return g_graph.coords[a].x != g_graph.coords[b].x
               ? g_graph.coords[a].x < g_graph.coords[b].x
               : g_graph.coords[a].y < g_graph.coords[b].y;
  };
  auto middle = [&](uint32_t c) {
    return chains.interior[(chains.first[c] + chains.first[c + 1]) / 2];
  };
  {
    // Rule (0).
    parlay::sequence<uint8_t> reached(n, 0);
    parlay::parallel_for(0, chains.interior.size(),
                         [&](size_t i) { reached[chains.interior[i]] = 1; });
    parlay::parallel_for(0, n, [&](size_t v) {
      if (!core[v] && !IsTree(v) && !reached[v]) {
        promote[v] = 1;
      }
    });
  }
  // Rules (1) and (2).
  parlay::parallel_for(0, num_chains, [&](size_t c) {
    uint32_t begin = chains.first[c], end = chains.first[c + 1];
    uint32_t leftmost = chains.interior[begin];
    for (uint32_t i = begin + 1; i < end; i++) {
      if (lex_less(chains.interior[i], leftmost)) {
        leftmost = chains.interior[i];
      }
    }
    uint32_t u = chains.u[c], w = chains.w[c];
    if (lex_less(leftmost, lex_less(u, w) ? u : w)) {
      promote[leftmost] = 1;
    } else if (u == w) {
      promote[middle(c)] = 1;
    }
  });
  {
    // Rule (3): sort the end pairs of the core-core edges and of the chains,
    // each with its index as tie-break. The core-core edges come first, so
    // the first of equal pairs is a core-core edge if there is one.
    auto core_edges =
        parlay::filter(parlay::iota<uint32_t>(m), [&](uint32_t e) {
          return core[g_graph.edge_u[e]] && core[g_graph.edge_v[e]];
        });
    const size_t num_core_edges = core_edges.size();
    auto keys = parlay::tabulate(
        num_core_edges + num_chains,
        [&](size_t i) -> std::pair<uint64_t, uint32_t> {
          uint32_t a = i < num_core_edges ? g_graph.edge_u[core_edges[i]]
                                          : chains.u[i - num_core_edges],
                   b = i < num_core_edges ? g_graph.edge_v[core_edges[i]]
                                          : chains.w[i - num_core_edges];
          return {(static_cast<uint64_t>(a) << 32) | b,
                  static_cast<uint32_t>(i)};
        });
    auto sorted = parlay::sort(keys);
    parlay::parallel_for(1, sorted.size(), [&](size_t i) {
      uint32_t j = sorted[i].second;
      if (sorted[i].first == sorted[i - 1].first && j >= num_core_edges) {
        promote[middle(j - num_core_edges)] = 1;
      }
    });
  }
  {
    // Rule (4): per full-graph edge on a chain, the chain and the segment
    // index.
    parlay::sequence<uint32_t> chain_of(m, kNone), segment_of(m, kNone);
    parlay::parallel_for(0, num_chains, [&](size_t c) {
      for (uint32_t j = 0; j <= chains.Length(c); j++) {
        uint32_t e = chains.EdgeAt(c, j);
        chain_of[e] = c;
        segment_of[e] = j;
      }
    });
    parlay::parallel_for(0, g_graph.crossings.size(), [&](size_t i) {
      const Crossing& crossing = g_graph.crossings[i];
      uint32_t c = chain_of[crossing.e1];
      if (c == kNone || c != chain_of[crossing.e2]) {
        return;
      }
      promote[chains.interior[chains.first[c] +
                              std::min(segment_of[crossing.e1],
                                       segment_of[crossing.e2])]] = 1;
    });
  }
  return promote;
}

// Returns the chains of the final core classification: interiors are promoted
// (core is updated) until none has to be. Adds the number of promoted vertices
// to promoted and sets rounds to the number of rounds that promoted any.
Chains FindChains(parlay::sequence<uint8_t>& core, uint64_t& promoted,
                  int& rounds) {
  for (rounds = 0;; rounds++) {
    Chains chains = WalkChains(core);
    parlay::sequence<uint8_t> promote = PromoteInteriors(chains, core);
    uint64_t num_promoted = parlay::count(promote, static_cast<uint8_t>(1));
    if (num_promoted == 0) {
      return chains;
    }
    promoted += num_promoted;
    parlay::parallel_for(0, g_graph.num_vertices, [&](size_t v) {
      if (promote[v]) {
        core[v] = 1;
      }
    });
    if (rounds > kMaxPromotionRounds) {
      fprintf(stderr, "[contract] promotion did not converge\n");
      exit(1);
    }
  }
}

// Where the edges of the full graph go in the contracted graph.
struct EdgeMap {
  // Per full-graph edge: its contracted edge (kNone for tree edges), and its
  // segment index along that edge.
  parlay::sequence<uint32_t> contracted_edge, segment;
  // 1 if the segment runs against the direction of its contracted edge.
  parlay::sequence<uint8_t> reversed;
};

// Maps the core-core edges to the contracted edges [0, core_edges.size()) and
// the edges of chain c to contracted edge core_edges.size() + c.
EdgeMap BuildEdgeMap(const Chains& chains,
                     const parlay::sequence<uint32_t>& core_edges) {
  const uint32_t m = g_graph.num_edges, num_core_edges = core_edges.size();
  EdgeMap edge_map{parlay::sequence<uint32_t>(m, kNone),
                   parlay::sequence<uint32_t>(m, 0),
                   parlay::sequence<uint8_t>(m, 0)};
  parlay::parallel_for(0, num_core_edges, [&](size_t i) {
    edge_map.contracted_edge[core_edges[i]] = i;
  });
  parlay::parallel_for(0, chains.count, [&](size_t c) {
    for (uint32_t j = 0; j <= chains.Length(c); j++) {
      uint32_t e = chains.EdgeAt(c, j);
      edge_map.contracted_edge[e] = num_core_edges + c;
      edge_map.segment[e] = j;
      edge_map.reversed[e] = g_graph.edge_u[e] != chains.PointAt(c, j);
    }
  });
  return edge_map;
}

// Fills the rotation system of the contracted graph from the full graph's: at
// a core vertex, an edge into a chain stands for the chain edge, and tree
// edges are dropped.
void ContractRotation(const EdgeMap& edge_map,
                      const parlay::sequence<uint32_t>& core_to_full,
                      Embedding& contracted) {
  const uint32_t num_core = contracted.num_vertices;
  parlay::sequence<uint32_t> offsets = IncidenceOffsets(
      num_core, contracted.num_edges, contracted.edge_u, contracted.edge_v);
  ParallelCopy(contracted.rot_first, offsets);
  contracted.rot_edge.resize(offsets[num_core]);
  parlay::sequence<uint64_t> mismatch(num_core, 0);
  parlay::parallel_for(0, num_core, [&](size_t v) {
    uint32_t full_v = core_to_full[v], pos = contracted.rot_first[v];
    for (uint32_t r = g_graph.rot_first[full_v];
         r < g_graph.rot_first[full_v + 1]; r++) {
      uint32_t e = edge_map.contracted_edge[g_graph.rot_edge[r]];
      if (e == kNone) {
        continue;
      }
      if (pos < contracted.rot_first[v + 1]) {
        contracted.rot_edge[pos] = e;
      }
      pos++;
    }
    if (pos != contracted.rot_first[v + 1]) {
      mismatch[v] = 1;
    }
  });
  if (parlay::reduce(mismatch)) {
    fprintf(stderr, "[contract] rotation / degree mismatch\n");
    exit(1);
  }
}

// Fills the crossings of the contracted graph: the crossings of the original
// segments, with their parameters measured along the contracted edges. The
// orientation flips for every segment that runs against its contracted edge.
void ContractCrossings(const EdgeMap& edge_map, Embedding& contracted) {
  auto kept = parlay::filter(
      parlay::iota<uint32_t>(g_graph.crossings.size()), [&](uint32_t i) {
        return edge_map.contracted_edge[g_graph.crossings[i].e1] != kNone &&
               edge_map.contracted_edge[g_graph.crossings[i].e2] != kNone;
      });
  contracted.crossings.resize(kept.size());
  parlay::parallel_for(0, kept.size(), [&](size_t i) {
    const Crossing& crossing = g_graph.crossings[kept[i]];
    const bool rev1 = edge_map.reversed[crossing.e1],
               rev2 = edge_map.reversed[crossing.e2];
    uint32_t e1 = edge_map.contracted_edge[crossing.e1],
             e2 = edge_map.contracted_edge[crossing.e2];
    double t1 = edge_map.segment[crossing.e1] +
                (rev1 ? 1.0 - crossing.t1 : crossing.t1);
    double t2 = edge_map.segment[crossing.e2] +
                (rev2 ? 1.0 - crossing.t2 : crossing.t2);
    bool ccw = crossing.ccw ^ rev1 ^ rev2;
    if (e1 > e2) {
      std::swap(e1, e2);
      std::swap(t1, t2);
      ccw = !ccw;
    }
    contracted.crossings[i] = Crossing{e1, e2, t1, t2, ccw};
  });
  if (parlay::any_of(contracted.crossings, [](const Crossing& crossing) {
        return crossing.e1 == crossing.e2;
      })) {
    fprintf(stderr, "[contract] self-crossings left\n");
    exit(1);
  }
  CrossingListsByEdge(contracted.num_edges, contracted.crossings,
                      contracted.cross_first, contracted.cross_list);
}

// Fills g_polylines.ext_idx / ext: for every chain whose edge has crossings,
// the minimum and maximum projection of its interior points on each
// direction.
void ComputeChainExtents(const Chains& chains, const Embedding& contracted,
                         uint32_t num_core_edges) {
  const uint32_t num_chains = chains.count;
  auto has_crossings = parlay::tabulate(num_chains, [&](uint32_t c) {
    return static_cast<uint32_t>(
        contracted.cross_first[num_core_edges + c + 1] >
        contracted.cross_first[num_core_edges + c]);
  });
  auto [index, total] = parlay::scan(has_crossings);
  g_polylines.ext_idx.assign(num_chains, kNone);
  g_polylines.ext.assign(2 * kNumDirs * static_cast<size_t>(total), 0);
  parlay::parallel_for(0, num_chains, [&](size_t c) {
    if (!has_crossings[c]) {
      return;
    }
    const uint32_t j = index[c];
    g_polylines.ext_idx[c] = j;
    int64_t* lo = &g_polylines.ext[2 * kNumDirs * static_cast<size_t>(j)];
    int64_t* hi = lo + kNumDirs;
    for (int d = 0; d < kNumDirs; d++) {
      lo[d] = INT64_MAX;
      hi[d] = INT64_MIN;
    }
    for (uint32_t i = chains.first[c]; i < chains.first[c + 1]; i++) {
      const Point& p = g_graph.coords[chains.interior[i]];
      for (int d = 0; d < kNumDirs; d++) {
        const int64_t proj = kDirX[d] * p.x + kDirY[d] * p.y;
        lo[d] = std::min(lo[d], proj);
        hi[d] = std::max(hi[d], proj);
      }
    }
  });
}

// Returns the contracted graph and fills g_polylines. Its vertices are the
// core vertices (core_id: full -> contracted id, core_to_full back); its edges
// are the core-core edges followed by the chain edges, all with edge_u <=
// edge_v.
Embedding BuildContractedGraph(const Chains& chains,
                               const parlay::sequence<uint8_t>& core,
                               const parlay::sequence<uint32_t>& core_id,
                               const parlay::sequence<uint32_t>& core_to_full) {
  const uint32_t m = g_graph.num_edges, num_core = core_to_full.size(),
                 num_chains = chains.count;
  auto core_edges = parlay::filter(parlay::iota<uint32_t>(m), [&](uint32_t e) {
    return core[g_graph.edge_u[e]] && core[g_graph.edge_v[e]];
  });
  const uint32_t num_core_edges = core_edges.size(),
                 num_edges = num_core_edges + num_chains;
  EdgeMap edge_map = BuildEdgeMap(chains, core_edges);
  Embedding contracted;
  contracted.num_vertices = num_core;
  contracted.num_edges = num_edges;
  contracted.coords.resize(num_core);
  contracted.edge_u.resize(num_edges);
  contracted.edge_v.resize(num_edges);
  g_polylines.poly_u.resize(num_chains);
  g_polylines.poly_v.resize(num_chains);
  g_polylines.num_core_edges = num_core_edges;
  g_polylines.enabled = true;
  parlay::parallel_for(0, num_core, [&](size_t i) {
    contracted.coords[i] = g_graph.coords[core_to_full[i]];
  });
  parlay::parallel_for(0, num_core_edges, [&](size_t i) {
    uint32_t e = core_edges[i];
    contracted.edge_u[i] = core_id[g_graph.edge_u[e]];
    contracted.edge_v[i] = core_id[g_graph.edge_v[e]];
  });
  parlay::parallel_for(0, num_chains, [&](size_t c) {
    contracted.edge_u[num_core_edges + c] = core_id[chains.u[c]];
    contracted.edge_v[num_core_edges + c] = core_id[chains.w[c]];
    g_polylines.poly_u[c] = g_graph.coords[chains.interior[chains.first[c]]];
    g_polylines.poly_v[c] =
        g_graph.coords[chains.interior[chains.first[c + 1] - 1]];
  });
  ContractRotation(edge_map, core_to_full, contracted);
  ContractCrossings(edge_map, contracted);
  ComputeChainExtents(chains, contracted, num_core_edges);
  return contracted;
}

// Returns the parent of every pendant tree vertex (kNone for all other
// vertices): its neighbour that was peeled later or not at all. Two adjacent
// vertices peeled in the same round are the last two of a tree that is a
// whole connected component; the one with the larger id is the parent and the
// root (its own parent is kNone).
parlay::sequence<uint32_t> TreeParents() {
  parlay::sequence<uint32_t> tree_parent(g_graph.num_vertices, kNone);
  parlay::parallel_for(0, g_graph.num_vertices, [&](size_t v) {
    if (!IsTree(v)) {
      return;
    }
    uint32_t round = g_peel_round[v], parent = kNone;
    for (uint32_t a = g_graph.adj_first[v]; a < g_graph.adj_first[v + 1]; a++) {
      uint32_t w = g_graph.adj[a];
      if (!IsTree(w) || g_peel_round[w] > round) {
        parent = w;
        break;
      }
      if (g_peel_round[w] == round && w > v) {
        parent = w;
      }
    }
    tree_parent[v] = parent;
  });
  return tree_parent;
}

// Returns the vertex weights of the contracted graph: 1, plus the sizes of the
// pendant trees hanging from the vertex, plus half of the weight of every
// chain it ends. The weight of a chain is that of its interiors with their
// trees; if it is odd, w gets the larger half.
parlay::sequence<uint64_t> VertexWeights(
    const Chains& chains, const parlay::sequence<uint32_t>& tree_parent,
    const parlay::sequence<uint32_t>& core_id,
    const parlay::sequence<uint32_t>& core_to_full) {
  const uint32_t n = g_graph.num_vertices, num_core = core_to_full.size();
  // subtree_size of the tree vertices is accumulated round by round, since
  // children are peeled before their parents. hanging[v] is the total size of
  // the trees that hang from the non-tree vertex v.
  parlay::sequence<uint32_t> subtree_size(n, 0);
  parlay::sequence<uint64_t> hanging(n, 0);
  {
    auto by_round = parlay::stable_integer_sort(
        parlay::filter(parlay::iota<uint32_t>(n),
                       [&](uint32_t v) { return IsTree(v); }),
        [&](uint32_t v) { return g_peel_round[v]; });
    parlay::parallel_for(0, by_round.size(),
                         [&](size_t q) { subtree_size[by_round[q]] = 1; });
    auto round_start = parlay::pack_index<uint32_t>(
        parlay::tabulate(by_round.size(), [&](size_t q) {
          return q == 0 ||
                 g_peel_round[by_round[q]] != g_peel_round[by_round[q - 1]];
        }));
    for (size_t r = 0; r < round_start.size(); r++) {
      size_t begin = round_start[r], end = r + 1 < round_start.size()
                                               ? round_start[r + 1]
                                               : by_round.size();
      parlay::parallel_for(begin, end, [&](size_t q) {
        uint32_t v = by_round[q], parent = tree_parent[v];
        if (parent == kNone) {
          return;
        }
        if (IsTree(parent)) {
          __atomic_fetch_add(&subtree_size[parent], subtree_size[v],
                             __ATOMIC_RELAXED);
        } else {
          __atomic_fetch_add(&hanging[parent],
                             static_cast<uint64_t>(subtree_size[v]),
                             __ATOMIC_RELAXED);
        }
      });
    }
  }
  parlay::sequence<uint64_t> weight(num_core, 0);
  parlay::parallel_for(
      0, num_core, [&](size_t i) { weight[i] = 1 + hanging[core_to_full[i]]; });
  parlay::parallel_for(0, chains.count, [&](size_t c) {
    uint64_t chain_weight = 0;
    for (uint32_t i = chains.first[c]; i < chains.first[c + 1]; i++) {
      chain_weight += 1 + hanging[chains.interior[i]];
    }
    __atomic_fetch_add(&weight[core_id[chains.u[c]]], chain_weight / 2,
                       __ATOMIC_RELAXED);
    __atomic_fetch_add(&weight[core_id[chains.w[c]]],
                       chain_weight - chain_weight / 2, __ATOMIC_RELAXED);
  });
  // The weights are stored as 32-bit values (g_vertex_weight).
  if (parlay::reduce(weight, parlay::maxm<uint64_t>()) >= (1ull << 32)) {
    fprintf(stderr, "[contract] vertex weight overflow\n");
    exit(1);
  }
  return weight;
}

// Returns, for every pendant tree vertex, the root of its tree: the vertex of
// the tree that was peeled last. Uses pointer jumping on the tree parents, so
// the number of rounds is logarithmic in the tree height.
parlay::sequence<uint32_t> TreeRoots(
    const parlay::sequence<uint32_t>& tree_vertices,
    const parlay::sequence<uint32_t>& tree_parent) {
  const size_t n = tree_parent.size();
  parlay::sequence<uint32_t> jump(n), next(n);
  parlay::parallel_for(0, tree_vertices.size(), [&](size_t q) {
    uint32_t v = tree_vertices[q], parent = tree_parent[v];
    jump[v] = (parent == kNone || !IsTree(parent)) ? v : parent;
  });
  for (bool changed = true; changed;) {
    parlay::parallel_for(0, tree_vertices.size(), [&](size_t q) {
      uint32_t v = tree_vertices[q];
      next[v] = jump[jump[v]];
    });
    changed = parlay::reduce(
                  parlay::delayed_tabulate(tree_vertices.size(), [&](size_t q) {
                    uint32_t v = tree_vertices[q];
                    return static_cast<uint32_t>(next[v] != jump[v]);
                  })) > 0;
    std::swap(jump, next);
  }
  parlay::sequence<uint32_t> tree_root(n, kNone);
  parlay::parallel_for(0, tree_vertices.size(), [&](size_t q) {
    uint32_t v = tree_vertices[q];
    tree_root[v] = jump[v];
  });
  return tree_root;
}

// Writes the centroid order of one tall pendant tree to out. The tree is given
// as its k vertices in peel order, so verts[k - 1] is the root; its edges are
// the tree_parent links. local_id (global -> local id) is scratch space shared
// by all trees; only the entries of this tree's vertices are written.
void CentroidOrderOfTree(const uint32_t* verts, uint32_t k,
                         const parlay::sequence<uint32_t>& tree_parent,
                         parlay::sequence<uint32_t>& local_id, unsigned* out) {
  for (uint32_t q = 0; q < k; q++) {
    local_id[verts[q]] = q;
  }
  // Local adjacency lists in CSR form, each sorted by global neighbour id.
  std::vector<std::pair<uint32_t, uint32_t>> arcs;  // (local tail, global head)
  arcs.reserve(2 * k);
  for (uint32_t q = 0; q < k; q++) {
    uint32_t v = verts[q], parent = tree_parent[v];
    if (parent != kNone && IsTree(parent)) {
      arcs.push_back({q, parent});
      arcs.push_back({local_id[parent], v});
    }
  }
  std::sort(arcs.begin(), arcs.end());
  std::vector<uint32_t> adj_first(k + 1, 0);
  for (auto& arc : arcs) {
    adj_first[arc.first + 1]++;
  }
  for (uint32_t q = 0; q < k; q++) {
    adj_first[q + 1] += adj_first[q];
  }
  std::vector<uint32_t> adj(adj_first[k]);
  for (size_t i = 0; i < arcs.size(); i++) {
    adj[i] = local_id[arcs[i].second];
  }
  std::vector<uint8_t> removed(k, 0);
  std::vector<uint32_t> order;
  order.reserve(k);
  CentroidOrder(adj_first, adj, removed, order).Compute(k - 1);
  const uint32_t num_ordered = order.size();
  for (uint32_t q = 0; q < num_ordered; q++) {
    out[q] = verts[order[q]];
  }
  if (num_ordered != k) {
    fprintf(stderr, "[contract] tree order size %u vs %u\n", num_ordered, k);
    exit(1);
  }
}

// Returns the order of all n vertices: the pendant trees, then the chain
// interiors, then the core vertices in the order core_order of the contracted
// graph. Adds the number of trees put in centroid order to num_tall.
PodVector<unsigned> ExpandOrder(uint32_t n, const Chains& chains,
                                const parlay::sequence<uint32_t>& tree_parent,
                                const parlay::sequence<uint32_t>& core_to_full,
                                const PodVector<unsigned>& core_order,
                                uint64_t& num_tall) {
  PodVector<unsigned> order(n);
  size_t pos = 0;
  {
    // Pendant trees, one after the other. Inside a tree the vertices are in
    // peel order, which puts children before parents and creates no fill
    // (two vertices peeled in the same round: the child, with the smaller id,
    // first). A tree peeled in more than tree_height rounds is put in centroid
    // order instead, to bound the height of its elimination tree.
    auto tree_vertices = parlay::filter(parlay::iota<uint32_t>(n),
                                        [&](uint32_t v) { return IsTree(v); });
    parlay::sequence<uint32_t> tree_root =
        TreeRoots(tree_vertices, tree_parent);
    auto by_tree = parlay::sort(tree_vertices, [&](uint32_t a, uint32_t b) {
      if (tree_root[a] != tree_root[b]) {
        return tree_root[a] < tree_root[b];
      }
      return g_peel_round[a] != g_peel_round[b]
                 ? g_peel_round[a] < g_peel_round[b]
                 : a < b;
    });
    auto tree_start = parlay::pack_index<uint32_t>(
        parlay::tabulate(by_tree.size(), [&](size_t q) {
          return static_cast<bool>(q == 0 || tree_root[by_tree[q]] !=
                                                 tree_root[by_tree[q - 1]]);
        }));
    parlay::sequence<uint32_t> local_id(n, kNone);
    parlay::parallel_for(
        0, tree_start.size(),
        [&](size_t t) {
          uint32_t begin = tree_start[t],
                   end = t + 1 < tree_start.size()
                             ? tree_start[t + 1]
                             : static_cast<uint32_t>(by_tree.size()),
                   root = tree_root[by_tree[begin]];
          if (g_peel_round[root] <= g_params.tree_height) {
            for (uint32_t q = begin; q < end; q++) {
              order[q] = by_tree[q];
            }
          } else {
            __atomic_fetch_add(&num_tall, 1, __ATOMIC_RELAXED);
            CentroidOrderOfTree(by_tree.begin() + begin, end - begin,
                                tree_parent, local_id, order.data() + begin);
          }
        },
        1);
    pos = by_tree.size();
  }
  {
    // Chain interiors in balanced path order: positions 1, 3, 5, ... of the
    // chain first, then 2, 6, 10, ..., then 4, 12, ..., so the elimination
    // tree of a chain has logarithmic height.
    const size_t base = pos;
    parlay::parallel_for(0, chains.count, [&](size_t c) {
      uint32_t first = chains.first[c], k = chains.Length(c);
      size_t out = base + first;
      uint32_t q = 0;
      for (uint32_t step = 1; step <= k; step *= 2) {
        for (uint32_t j = step - 1; j < k; j += 2 * step) {
          order[out + q++] = chains.interior[first + j];
        }
      }
    });
    pos += chains.interior.size();
  }
  {
    const size_t base = pos, num_core = core_to_full.size();
    parlay::parallel_for(0, num_core, [&](size_t i) {
      order[base + i] = core_to_full[core_order[i]];
    });
    pos += num_core;
  }
  if (pos != n) {
    fprintf(stderr, "[contract] order size mismatch %zu vs %u\n", pos, n);
    exit(1);
  }
  return order;
}

}  // namespace

void ReleaseInput(InputGraph& input, bool keep_coords) {
  PodVector<uint32_t>().swap(input.edge_u);
  PodVector<uint32_t>().swap(input.edge_v);
  PodVector<uint32_t>().swap(input.edge_weight);
  PodVector<uint32_t>().swap(input.edge_weight_back);
  if (!keep_coords) {
    PodVector<float>().swap(input.lat);
    PodVector<float>().swap(input.lon);
  }
  PodVector<int64_t>().swap(input.x);
  PodVector<int64_t>().swap(input.y);
}

PodVector<unsigned> ContractedND(InputGraph& input,
                                 PodVector<unsigned> (*nd)(const InputGraph&)) {
  const double t_start = Now();
  const uint32_t n = g_graph.num_vertices;
  parlay::sequence<uint8_t> core = parlay::tabulate(
      n, [&](uint32_t v) { return static_cast<uint8_t>(g_non_core[v] == 0); });
  uint64_t promoted = 0;
  int rounds = 0;
  Chains chains = FindChains(core, promoted, rounds);
  // The contracted graph numbers the core vertices in the order of their ids,
  // which keeps the locality of the input numbering.
  auto [core_rank, num_core] = parlay::scan(
      parlay::map(core, [](uint8_t x) { return static_cast<uint32_t>(x); }));
  parlay::sequence<uint32_t> core_id = parlay::tabulate(
      n, [&](uint32_t v) { return core[v] ? core_rank[v] : kNone; });
  parlay::sequence<uint32_t> core_to_full = parlay::pack_index<uint32_t>(core);
  Embedding contracted =
      BuildContractedGraph(chains, core, core_id, core_to_full);
  parlay::sequence<uint32_t> tree_parent = TreeParents();
  parlay::sequence<uint64_t> weight =
      VertexWeights(chains, tree_parent, core_id, core_to_full);
  const double t_prep = Now() - t_start;
  PoolClear();
  fprintf(stderr,
          "[contract] core %u of %u (%.1f%%), edges %u (%u chains, %u "
          "core-core), crossings %zu (full %zu), promoted "
          "%llu in %d rounds, prep %.2fs\n",
          num_core, n, 100.0 * num_core / n, contracted.num_edges, chains.count,
          g_polylines.num_core_edges, contracted.crossings.size(),
          g_graph.crossings.size(), static_cast<unsigned long long>(promoted),
          rounds, t_prep);

  // The nested dissection runs on the contracted graph, which replaces the
  // full graph in the globals. Its input holds only the coordinates, and only
  // if the inertial-flow fallback is on.
  InputGraph core_input;
  core_input.num_vertices = num_core;
  if (g_params.if_fallback) {
    core_input.lat.resize(num_core);
    core_input.lon.resize(num_core);
    parlay::parallel_for(0, num_core, [&](size_t i) {
      uint32_t v = core_to_full[i];
      core_input.lat[i] = input.lat[v];
      core_input.lon[i] = input.lon[v];
    });
  }
  parlay::sequence<uint8_t> non_core_full = std::move(g_non_core);
  g_non_core = parlay::sequence<uint8_t>(num_core, 0);
  g_vertex_weight =
      parlay::map(weight, [](uint64_t w) { return static_cast<uint32_t>(w); });
  g_graph = std::move(contracted);  // frees the embedding of the full graph
  ReleaseInput(input, false);
  // Free what neither the nested dissection nor the expansion needs. The
  // expansion reads chains.first, chains.interior, tree_parent and
  // core_to_full.
  core = parlay::sequence<uint8_t>();
  core_rank = parlay::sequence<uint32_t>();
  core_id = parlay::sequence<uint32_t>();
  weight = parlay::sequence<uint64_t>();
  chains.u = parlay::sequence<uint32_t>();
  chains.w = parlay::sequence<uint32_t>();
  chains.edge = parlay::sequence<uint32_t>();
  PodVector<unsigned> core_order = nd(core_input);

  // Expansion. The contracted graph is freed and g_non_core of the full graph
  // restored, which the expansion reads; g_graph stays empty.
  g_graph = Embedding();
  g_non_core = std::move(non_core_full);
  g_vertex_weight = parlay::sequence<uint32_t>();
  g_polylines = Polylines();
  const double t_expand = Now();
  uint64_t num_tall = 0;
  PodVector<unsigned> order =
      ExpandOrder(n, chains, tree_parent, core_to_full, core_order, num_tall);
  fprintf(stderr,
          "[contract] expansion: %zu tree vertices (%llu trees in centroid "
          "order), %u chain interiors; total %.2fs "
          "(prep %.2fs, expand %.2fs)\n",
          static_cast<size_t>(n - num_core - chains.interior.size()),
          static_cast<unsigned long long>(num_tall),
          static_cast<uint32_t>(chains.interior.size()), Now() - t_start,
          t_prep, Now() - t_expand);
  return order;
}

}  // namespace planarcutter
