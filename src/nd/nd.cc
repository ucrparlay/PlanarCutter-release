// Nested dissection over the pieces of the graph.
//
// A piece (Task) is a connected subgraph together with its range of the output
// order. Splitting a piece means choosing a separator, writing the separator
// vertices at the end of the piece's range (they are eliminated last), and
// handing the rest of the range to the children: the connected components of
// the piece minus the separator. The recursion runs level by level. A level is
// one parallel loop over its pieces, and their children form the next level.
//
// A piece of n vertices and weight W (the original vertices it stands for)
// takes one of three paths:
//   SplitPiecePar    n >= g_parallel_min_size, or n > subtree_max and
//                    W >= g_parallel_min_size: one split using all threads.
//   SplitPieceSeq    n > subtree_max otherwise: one split by one thread; the
//                    children go to the next level.
//   OrderSubtreeSeq  n <= subtree_max: the whole subtree by one thread.
// The single-thread paths order small trees and cliques directly.
//
// The separator of a piece is normally a wall (see separator.h). If no wall is
// valid, it is a single vertex, or, with -if-fallback 1, the cut of
// RoutingKit's inertial flow.
#include "src/nd/nd.h"

#include <routingkit/nested_dissection.h>

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <iterator>
#include <unordered_map>
#include <utility>
#include <vector>

#include "src/graph/embedding.h"
#include "src/graph/graph.h"
#include "src/nd/tree_order.h"
#include "src/separator/candidates.h"
#include "src/separator/piece.h"
#include "src/separator/separator.h"
#include "src/util/common.h"
#include "src/util/params.h"
#include "src/util/profile.h"

namespace planarcutter {

uint32_t g_parallel_min_size = 0;
NdStats g_nd_stats;
StatCounter g_split_reused;
StatCounter g_split_recomputed;

namespace {

// Bounds of g_parallel_min_size, and the fraction of the input (1 / 52, about
// 2%) it is set to in between.
constexpr uint32_t kParallelMinSizeLow = 10000;
constexpr uint32_t kParallelMinSizeHigh = 500000;
constexpr uint32_t kParallelMinSizeDivisor = 52;

// From this many vertices on, the weight of a task is summed in parallel.
constexpr uint32_t kParallelWeightSumMin = 1u << 16;

// Pieces of at least this many vertices run the flows of the inertial-flow
// fallback in parallel.
constexpr uint32_t kInertialFlowParallelMin = 20000;

// Deeper levels share the last counter of g_nd_stats.sep_by_depth.
constexpr int kMaxStatDepth =
    static_cast<int>(std::size(g_nd_stats.sep_by_depth)) - 1;

void CountSeparator(const Task& task, uint32_t size) {
  g_nd_stats.sep_by_depth[std::min(task.depth, kMaxStatDepth)] += size;
}

}  // namespace

void SetParallelThreshold(uint32_t n) {
  g_parallel_min_size = std::min<uint32_t>(
      kParallelMinSizeHigh,
      std::max<uint32_t>(kParallelMinSizeLow, n / kParallelMinSizeDivisor));
}

bool IsParallelTask(Task& task) {
  const uint32_t n = task.gid.size();
  if (n >= g_parallel_min_size) {
    return true;
  }
  if (n <= g_params.subtree_max) {
    return false;
  }
  return TaskWeight(task, n >= kParallelWeightSumMin) >= g_parallel_min_size;
}

namespace {

// Inertial-flow fallback.
//
// RoutingKit's inertial_flow (nested_dissection.cpp) tries 3 balances (25, 33
// and 40%) one after the other. For each balance it runs 4 flows, one per
// direction (latitude, longitude, lat + lon, lat - lon), always advancing the
// one with the smallest flow so far; the first flow that is finished when it
// is picked gives the cut. That is the direction with the smallest maximum
// flow, ties going to the earlier direction. A fallback piece can be huge, so
// InertialFlowPar below computes the same cut with the 12 flows in parallel.

// Copy of RoutingKit's select_source_and_target, which is internal to its
// nested_dissection.cpp: of the node_count nodes, the n with the smallest key
// become sources and the n with the largest key targets.
template <class GetKey>
void SelectSourceAndTarget(unsigned n, unsigned node_count,
                           RoutingKit::BitVector& is_source,
                           RoutingKit::BitVector& is_target,
                           const GetKey& key) {
  std::vector<unsigned> v(node_count);
  for (unsigned i = 0; i < node_count; i++) {
    v[i] = i;
  }
  auto begin = v.begin(), source_end = v.begin() + n,
       target_begin = v.begin() + node_count - n, end = v.end();
  std::nth_element(begin, source_end, end,
                   [&](unsigned l, unsigned r) { return key(l) < key(r); });
  std::nth_element(source_end, target_begin, end,
                   [&](unsigned l, unsigned r) { return key(l) < key(r); });
  is_source.resize(node_count);
  is_source.reset_all();
  while (begin != source_end) {
    is_source.set(*begin);
    ++begin;
  }
  is_target.resize(node_count);
  is_target.reset_all();
  while (target_begin != end) {
    is_target.set(*target_begin);
    ++target_begin;
  }
}

// One balance of RoutingKit's inertial flow with its 4 directions in parallel.
// Returns the balanced cut of the direction with the smallest maximum flow
// (ties: the earlier direction), as RoutingKit does.
RoutingKit::CutSide InertialFlowBalancePar(
    const RoutingKit::GraphFragment& fragment, unsigned min_balance,
    const std::vector<float>& lat, const std::vector<float>& lon) {
  const unsigned node_count = fragment.node_count();
  unsigned side = (node_count * min_balance) / 100;
  if (side == 0) {
    side = 1;
  }
  RoutingKit::BlockingFlow flows[4];
  // Key of the best finished flow: (maximum flow << 8) | direction.
  std::atomic<uint64_t> best{~0ull};
  parlay::parallel_for(
      0, 4,
      [&](size_t d) {
        RoutingKit::BitVector sources, targets;
        const auto& id = fragment.global_node_id;
        if (d == 0) {
          SelectSourceAndTarget(side, node_count, sources, targets,
                                [&](unsigned x) { return lat[id[x]]; });
        } else if (d == 1) {
          SelectSourceAndTarget(side, node_count, sources, targets,
                                [&](unsigned x) { return lon[id[x]]; });
        } else if (d == 2) {
          SelectSourceAndTarget(
              side, node_count, sources, targets,
              [&](unsigned x) { return lat[id[x]] + lon[id[x]]; });
        } else {
          SelectSourceAndTarget(
              side, node_count, sources, targets,
              [&](unsigned x) { return lat[id[x]] - lon[id[x]]; });
        }
        flows[d] = RoutingKit::BlockingFlow(fragment, std::move(sources),
                                            std::move(targets));
        // The key of the flow so far is a lower bound of its final key, so
        // the flow can stop once that exceeds the best finished key.
        auto key = [&]() {
          return (static_cast<uint64_t>(flows[d].get_current_flow_intensity())
                  << 8) |
                 d;
        };
        for (;;) {
          if (key() > best.load()) {
            return;
          }
          if (flows[d].is_finished()) {
            break;
          }
          flows[d].advance();
        }
        uint64_t mine = key(), current = best.load();
        while (mine < current && !best.compare_exchange_weak(current, mine)) {
        }
      },
      1);
  return flows[best.load() & 0xff].get_balanced_cut();
}

// RoutingKit's inertial flow with its 3 balances in parallel, followed by
// RoutingKit's choice between the three cuts (smallest cut size per node on
// the smaller side, the lower balance winning only if strictly better).
RoutingKit::CutSide InertialFlowPar(const RoutingKit::GraphFragment& fragment,
                                    const std::vector<float>& lat,
                                    const std::vector<float>& lon) {
  RoutingKit::CutSide cuts[3];
  const unsigned balances[3] = {25, 33, 40};
  parlay::parallel_for(
      0, 3,
      [&](size_t i) {
        cuts[i] = InertialFlowBalancePar(fragment, balances[i], lat, lon);
      },
      1);
  // True if cut a has a smaller ratio cut_size / node_on_side_count than b.
  auto better = [](const RoutingKit::CutSide& a, const RoutingKit::CutSide& b) {
    return static_cast<uint64_t>(a.cut_size) * b.node_on_side_count <
           static_cast<uint64_t>(b.cut_size) * a.node_on_side_count;
  };
  if (better(cuts[0], cuts[1]) && better(cuts[0], cuts[2])) {
    return std::move(cuts[0]);
  }
  if (better(cuts[1], cuts[2])) {
    return std::move(cuts[1]);
  }
  return std::move(cuts[2]);
}

// Marks the inertial-flow separator of the piece in in_sep. The coordinates
// come from input.
void FallbackSeparator(const PlanarPiece& piece, const InputGraph& input,
                       parlay::sequence<uint8_t>& in_sep) {
  std::vector<unsigned> tails(piece.edge_u.begin(), piece.edge_u.end()),
      heads(piece.edge_v.begin(), piece.edge_v.end());
  auto fragment = RoutingKit::make_graph_fragment(piece.num_real, tails, heads);
  std::vector<float> lat(piece.num_real), lon(piece.num_real);
  for (uint32_t v = 0; v < piece.num_real; v++) {
    lat[v] = input.lat[piece.gid[v]];
    lon[v] = input.lon[piece.gid[v]];
  }
  auto cut = piece.num_real >= kInertialFlowParallelMin
                 ? InertialFlowPar(fragment, lat, lon)
                 : RoutingKit::inertial_flow(fragment, lat, lon);
  RoutingKit::pick_smaller_side(cut);
  auto separator =
      RoutingKit::derive_separator_from_cut(fragment, cut.is_node_on_side);
  for (uint32_t v = 0; v < piece.num_real; v++) {
    in_sep[v] = separator.is_set(v);
  }
}

// Steps shared by the splits.

// Returns true if the piece has no core vertex. Separators avoid non-core
// vertices, except in such a piece, where every vertex may be cut.
bool NoCoreVertex(const parlay::sequence<uint32_t>& gid, bool parallel) {
  auto is_core = [](uint32_t g) { return g_non_core[g] == 0; };
  return parallel ? parlay::none_of(gid, is_core)
                  : std::none_of(gid.begin(), gid.end(), is_core);
}

// Returns the vertex of largest degree (ties: the smaller id).
uint32_t MaxDegreeVertex(const PlanarPiece& piece) {
  uint32_t best = 0;
  for (uint32_t v = 1; v < piece.num_real; v++) {
    if (piece.rot_first[v + 1] - piece.rot_first[v] >
        piece.rot_first[best + 1] - piece.rot_first[best]) {
      best = v;
    }
  }
  return best;
}

// Returns the vertex with the most votes (ties: the smaller id).
uint32_t MostVotedVertex(const std::unordered_map<uint32_t, uint32_t>& votes) {
  uint32_t best = kNone, best_count = 0;
  for (auto& [v, count] : votes) {
    if (count > best_count || (count == best_count && v < best)) {
      best = v;
      best_count = count;
    }
  }
  return best;
}

// Marks the separator of the piece in in_sep: the wall cands[best], or, if no
// wall is valid (best < 0), a substitute. With -if-fallback 1 that is
// RoutingKit's inertial-flow cut. Otherwise it is a single vertex: the one
// that blocked the most failed walls if the search recorded any
// (contact_votes; single-thread path only), else the vertex of largest degree.
void MarkSeparator(const PlanarPiece& piece, const InputGraph& input,
                   const std::vector<Candidate>& cands, int best,
                   const std::unordered_map<uint32_t, uint32_t>* contact_votes,
                   parlay::sequence<uint8_t>& in_sep) {
  if (best >= 0) {
    for (uint32_t v : cands[best].sep) {
      in_sep[v] = 1;
    }
  } else if (g_params.if_fallback) {
    g_nd_stats.fallbacks++;
    g_nd_stats.fallback_vertices += piece.num_real;
    FallbackSeparator(piece, input, in_sep);
  } else if (contact_votes && !contact_votes->empty()) {
    in_sep[MostVotedVertex(*contact_votes)] = 1;
    g_no_fallback_stats.contact++;
  } else {
    in_sep[MaxDegreeVertex(piece)] = 1;
    g_no_fallback_stats.generic++;
    g_no_fallback_stats.generic_vertices += piece.num_real;
  }
}

// Building the piece moved the task's vertex and edge arrays into it. The
// children are built from the task, so the arrays move back.
void GiveBackArrays(PlanarPiece& piece, Task& task) {
  task.gid = std::move(piece.gid);
  task.edge_u = std::move(piece.edge_u);
  task.edge_v = std::move(piece.edge_v);
  task.edge_gid = std::move(piece.edge_gid);
}

// Split with all threads.

// Returns the attachment flags after the split: the task's flags, plus every
// vertex next to a separator vertex.
parlay::sequence<uint8_t> AttachmentsPar(
    const PlanarPiece& piece, const Task& task,
    const parlay::sequence<uint8_t>& in_sep) {
  parlay::sequence<uint8_t> attached = task.attached;
  parlay::parallel_for(0, piece.num_edges, [&](size_t e) {
    const uint32_t a = piece.edge_u[e], b = piece.edge_v[e];
    if (in_sep[a] != in_sep[b]) {
      // Concurrent writers all store 1.
      __atomic_store_n(&attached[in_sep[a] ? b : a], static_cast<uint8_t>(1),
                       __ATOMIC_RELAXED);
    }
  });
  return attached;
}

// Splits a big piece with all threads and returns its children. Only pieces of
// more than subtree_max vertices come here.
std::vector<Task> SplitPiecePar(const InputGraph& input, Task&& task) {
  const uint32_t n = task.gid.size();
  uint32_t* out = task.order_out;
  g_nd_stats.calls++;
  const double t_start = Now();
  const bool no_core = NoCoreVertex(task.gid, true);
  PlanarPiece piece;
  BuildPlanarPiece(piece, task);
  ProfilePhase(n, kPhaseBuild, Now() - t_start);
  std::vector<Candidate> cands;
  const int best = ChooseSeparator(piece, cands, no_core, task.proj_order);
  parlay::sequence<uint8_t> in_sep(n, 0);
  MarkSeparator(piece, input, cands, best, nullptr, in_sep);
  const double t_split = Now();
  // Components of the piece minus the separator, numbered by their smallest
  // vertex.
  parlay::sequence<uint32_t> comp, comp_size;
  uint32_t num_comps;
  {
    UnionFind uf(n);
    parlay::parallel_for(0, piece.num_edges, [&](size_t e) {
      const uint32_t a = piece.edge_u[e], b = piece.edge_v[e];
      if (!in_sep[a] && !in_sep[b]) {
        uf.Unite(a, b);
      }
    });
    auto active = parlay::tabulate(
        n, [&](uint32_t v) { return static_cast<uint8_t>(!in_sep[v]); });
    num_comps = LabelComponents(uf, n, active.begin(), comp, comp_size);
  }
  const uint32_t k = parlay::count(in_sep, static_cast<uint8_t>(1));
  CountSeparator(task, k);
  // New positions of the vertices in the piece's range: block c < num_comps
  // holds component c, the last block the separator.
  auto block_of = parlay::tabulate(
      n, [&](uint32_t v) { return in_sep[v] ? num_comps : comp[v]; });
  auto by_block =
      parlay::integer_sort(parlay::tabulate(n, [](uint32_t i) { return i; }),
                           [&](uint32_t v) { return block_of[v]; });
  parlay::sequence<uint32_t> block_start(num_comps + 2, 0);
  for (uint32_t c = 0; c < num_comps; c++) {
    block_start[c + 1] = block_start[c] + comp_size[c];
  }
  block_start[num_comps + 1] = n;
  parlay::sequence<uint32_t> new_id(n);
  parlay::parallel_for(0, n, [&](size_t i) { new_id[by_block[i]] = i; });
  // The separator goes to the output; the children write the rest of the
  // range.
  parlay::parallel_for(block_start[num_comps], n,
                       [&](size_t i) { out[i] = piece.gid[by_block[i]]; });
  const parlay::sequence<uint8_t> attached =
      AttachmentsPar(piece, task, in_sep);
  GiveBackArrays(piece, task);
  std::vector<Task> children =
      MakeChildrenPar(task, comp, num_comps, comp_size, block_start, new_id,
                      by_block, attached, out, piece);
  ProfilePhase(n, kPhaseSplit, Now() - t_split);
  ProfilePhase(n, kPhaseTotal, Now() - t_start);
  ProfilePieceDone(n);
  return children;
}

// Direct orders of trees and cliques.

// Builds the CSR adjacency lists of a task that has n - 1 edges.
void TreeAdjacency(const Task& task, std::vector<uint32_t>& adj_first,
                   std::vector<uint32_t>& adj) {
  const uint32_t n = task.gid.size();
  adj_first.assign(n + 1, 0);
  adj.resize(2 * (n - 1));
  for (size_t e = 0; e < task.edge_u.size(); e++) {
    adj_first[task.edge_u[e] + 1]++;
    adj_first[task.edge_v[e] + 1]++;
  }
  for (uint32_t v = 0; v < n; v++) {
    adj_first[v + 1] += adj_first[v];
  }
  std::vector<uint32_t> next(adj_first.begin(), adj_first.end() - 1);
  for (size_t e = 0; e < task.edge_u.size(); e++) {
    adj[next[task.edge_u[e]]++] = task.edge_v[e];
    adj[next[task.edge_v[e]]++] = task.edge_u[e];
  }
}

// Orders a tree of at most tree_max vertices that has exactly one attached
// vertex (a pendant tree of the rest of the graph), and returns false if the
// task is not one. With the attached vertex as root, children are ordered
// before parents (reverse pre-order), which creates no fill. A tree taller
// than tree_height is ordered by centroid decomposition below the root
// instead, with the root last.
bool OrderAttachedTree(Task& task) {
  const uint32_t n = task.gid.size();
  if (task.edge_gid.size() + 1 != n || n < 2 || n > g_params.tree_max) {
    return false;
  }
  uint32_t root = kNone, num_attached = 0;
  for (uint32_t v = 0; v < n; v++) {
    if (task.attached[v]) {
      num_attached++;
      root = v;
    }
  }
  if (num_attached != 1) {
    return false;
  }
  std::vector<uint32_t> adj_first, adj;
  TreeAdjacency(task, adj_first, adj);
  std::vector<uint32_t> parent(n, kNone), preorder;
  preorder.reserve(n);
  std::vector<uint32_t> stack{root};
  parent[root] = root;
  while (!stack.empty()) {
    const uint32_t v = stack.back();
    stack.pop_back();
    preorder.push_back(v);
    for (uint32_t a = adj_first[v]; a < adj_first[v + 1]; a++) {
      const uint32_t w = adj[a];
      if (parent[w] == kNone) {
        parent[w] = v;
        stack.push_back(w);
      }
    }
  }
  if (preorder.size() != n) {
    return false;  // n - 1 edges but not connected, so not a tree
  }
  uint32_t height = 0;
  {
    std::vector<uint32_t> depth(n, 0);
    for (uint32_t v : preorder) {
      if (v != root) {
        depth[v] = depth[parent[v]] + 1;
        height = std::max(height, depth[v]);
      }
    }
  }
  uint32_t* out = task.order_out;
  if (height > g_params.tree_height) {
    std::vector<uint8_t> removed(n, 0);
    removed[root] = 1;
    std::vector<uint32_t> order;
    order.reserve(n);
    CentroidOrder centroid_order(adj_first, adj, removed, order);
    for (uint32_t a = adj_first[root]; a < adj_first[root + 1]; a++) {
      if (!removed[adj[a]]) {
        centroid_order.Compute(adj[a]);
      }
    }
    order.push_back(root);
    assert(order.size() == n);
    for (uint32_t i = 0; i < n; i++) {
      out[i] = task.gid[order[i]];
    }
    return true;
  }
  for (uint32_t i = 0; i < n; i++) {
    out[i] = task.gid[preorder[n - 1 - i]];
  }
  return true;
}

// Orders a clique (any order is optimal) or a tree (centroid order), and
// returns false if the task is neither.
bool OrderCliqueOrTree(Task& task) {
  const uint32_t n = task.gid.size();
  const uint64_t m = task.edge_gid.size();
  uint32_t* out = task.order_out;
  if (2 * m == static_cast<uint64_t>(n) * (n - 1)) {
    for (uint32_t i = 0; i < n; i++) {
      out[i] = task.gid[i];
    }
    return true;
  }
  if (m + 1 != n) {
    return false;
  }
  std::vector<uint32_t> adj_first, adj;
  TreeAdjacency(task, adj_first, adj);
  std::vector<uint8_t> removed(n, 0);
  std::vector<uint32_t> order;
  order.reserve(n);
  CentroidOrder(adj_first, adj, removed, order).Compute(0);
  if (order.size() != n) {
    return false;  // n - 1 edges but not connected, so not a tree
  }
  for (uint32_t i = 0; i < n; i++) {
    out[i] = task.gid[order[i]];
  }
  return true;
}

// Orders the task without a separator search if it is a tree with one
// attached vertex, has at most two vertices, or is a clique or a tree (checked
// in this order). Returns true if the task was ordered.
bool OrderDirectly(Task& task) {
  if (OrderAttachedTree(task)) {
    return true;
  }
  const uint32_t n = task.gid.size();
  if (n <= 2) {
    for (uint32_t i = 0; i < n; i++) {
      task.order_out[i] = task.gid[i];
    }
    if (n == 2) {
      CountSeparator(task, 1);  // one end of the edge separates the other
    }
    return true;
  }
  return OrderCliqueOrTree(task);
}

// Split by one thread.

// The validation of the separator search keeps the components of the best
// wall it validated. Returns true if that wall is sep.
bool KeptComponentsMatch(const SeqScratch& scratch,
                         const parlay::sequence<uint32_t>& sep) {
  return !scratch.best_sep.empty() &&
         std::equal(scratch.best_sep.begin(), scratch.best_sep.end(),
                    sep.begin(), sep.end());
}

// Computes the components of the piece minus the separator by DFS and returns
// their number. Components are numbered by their smallest vertex, as the
// validation numbers them; comp[v] = kNone on the separator.
uint32_t ComponentsSeq(const PlanarPiece& piece,
                       const parlay::sequence<uint8_t>& in_sep,
                       std::vector<uint32_t>& comp,
                       std::vector<uint32_t>& comp_size) {
  const uint32_t n = piece.num_real;
  comp.assign(n, kNone);
  std::vector<uint32_t> stack;
  uint32_t num_comps = 0;
  for (uint32_t s = 0; s < n; s++) {
    if (in_sep[s] || comp[s] != kNone) {
      continue;
    }
    const uint32_t c = num_comps++;
    uint32_t size = 0;
    stack.push_back(s);
    comp[s] = c;
    while (!stack.empty()) {
      const uint32_t v = stack.back();
      stack.pop_back();
      size++;
      for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
        const uint32_t w = piece.adj[a];
        if (!in_sep[w] && comp[w] == kNone) {
          comp[w] = c;
          stack.push_back(w);
        }
      }
    }
    comp_size.push_back(size);
  }
  return num_comps;
}

// Single-thread version of AttachmentsPar.
std::vector<uint8_t> AttachmentsSeq(const PlanarPiece& piece, const Task& task,
                                    const parlay::sequence<uint8_t>& in_sep) {
  std::vector<uint8_t> attached(task.attached.begin(), task.attached.end());
  for (uint32_t e = 0; e < piece.num_edges; e++) {
    const uint32_t a = piece.edge_u[e], b = piece.edge_v[e];
    if (in_sep[a] != in_sep[b]) {
      attached[in_sep[a] ? b : a] = 1;
    }
  }
  return attached;
}

// Frees x and charges the time to the given profile phase, so that an object
// is freed in the phase that built it.
template <class T>
void FreeTimed(T& x, int phase) {
  const double t_start = ProfileNow();
  x = T();
  ProfileSeq(phase, ProfileNow() - t_start);
}

// Orders the task directly, or splits it on the calling thread and returns its
// children.
std::vector<Task> SplitPieceSeq(const InputGraph& input, Task&& task,
                                SeqScratch& scratch) {
  g_nd_stats.calls++;
  const double t_trivial = ProfileNow();
  const bool ordered = OrderDirectly(task);
  ProfileSeq(kSeqTrivial, ProfileNow() - t_trivial);
  if (ordered) {
    return {};
  }
  const uint32_t n = task.gid.size();
  uint32_t* out = task.order_out;
  const bool no_core = NoCoreVertex(task.gid, false);
  const double t_build = ProfileNow();
  PlanarPiece piece;
  BuildPlanarPieceSeq(piece, task);
  ProfileSeq(kSeqBuild, ProfileNow() - t_build);
  std::vector<Candidate> cands;
  // kSeqSelect gets the time of ChooseSeparatorSeq minus the phases that it
  // times itself.
  const double t_select = ProfileNow(),
               timed_before = g_params.profile ? ProfileSeqSum() : 0;
  scratch.contact_votes.clear();
  const int best =
      ChooseSeparatorSeq(piece, cands, no_core, task.proj_order, scratch);
  if (g_params.profile) {
    ProfileSeq(kSeqSelect,
               (Now() - t_select) - (ProfileSeqSum() - timed_before));
  }
  const double t_split = ProfileNow();
  parlay::sequence<uint8_t> in_sep(n, 0);
  MarkSeparator(piece, input, cands, best, &scratch.contact_votes, in_sep);
  const uint32_t k =
      std::count(in_sep.begin(), in_sep.end(), static_cast<uint8_t>(1));
  std::vector<uint32_t> comp, comp_size;
  uint32_t num_comps;
  if (best >= 0 && KeptComponentsMatch(scratch, cands[best].sep)) {
    std::swap(comp, scratch.best_comp);
    std::swap(comp_size, scratch.best_comp_size);
    num_comps = scratch.best_num_comps;
    g_split_reused++;
  } else {
    num_comps = ComponentsSeq(piece, in_sep, comp, comp_size);
    g_split_recomputed++;
  }
  CountSeparator(task, k);
  // New positions of the vertices in the piece's range: block c < num_comps
  // holds component c, the last block the separator.
  std::vector<uint32_t> block_start(num_comps + 1, 0);
  for (uint32_t c = 0; c < num_comps; c++) {
    block_start[c + 1] = block_start[c] + comp_size[c];
  }
  std::vector<uint32_t> new_id(n), next(block_start);
  for (uint32_t v = 0; v < n; v++) {
    new_id[v] = next[in_sep[v] ? num_comps : comp[v]]++;
  }
  // The separator goes to the output; the children write the rest of the
  // range.
  for (uint32_t v = 0; v < n; v++) {
    if (in_sep[v]) {
      out[new_id[v]] = piece.gid[v];
    }
  }
  const std::vector<uint8_t> attached = AttachmentsSeq(piece, task, in_sep);
  GiveBackArrays(piece, task);
  std::vector<Task> children = MakeChildrenSeq(
      task, comp, num_comps, comp_size, block_start, new_id, attached, out);
  ProfileSeq(kSeqSplit, ProfileNow() - t_split);
  FreeTimed(piece, kSeqBuild);
  FreeTimed(cands, kSeqSelect);
  return children;
}

// Orders the whole subtree of a small piece on the calling thread.
void OrderSubtreeSeq(const InputGraph& input, Task&& task,
                     SeqScratch& scratch) {
  const double t_start = ProfileNow();
  std::vector<Task> children = SplitPieceSeq(input, std::move(task), scratch);
  ProfileSeq(kSeqCall, ProfileNow() - t_start);
  for (auto& child : children) {
    OrderSubtreeSeq(input, std::move(child), scratch);
  }
}

// Runs the recursion level by level, starting from the given tasks.
void RunLevels(const InputGraph& input, std::vector<Task> level) {
  for (int depth = 0; !level.empty(); depth++) {
    const double t_start = Now();
    // Largest first, so that the big pieces start before the many small ones.
    std::sort(level.begin(), level.end(), [](const Task& a, const Task& b) {
      return a.gid.size() > b.gid.size();
    });
    const size_t num_tasks = level.size(), max_n = level[0].gid.size();
    std::vector<std::vector<Task>> children(num_tasks);
    // This is the only loop that is not conservative (the last argument; the
    // bundled ParlayLib defaults to conservative joins, see
    // third_party/README.md): a worker waiting at a join of this loop runs
    // other pieces of the level meanwhile.
    parlay::parallel_for(
        0, num_tasks,
        [&](size_t i) {
          const size_t n = level[i].gid.size();
          if (IsParallelTask(level[i])) {
            children[i] = SplitPiecePar(input, std::move(level[i]));
            return;
          }
          const double t_task = ProfileNow();
          SeqScratch scratch;
          if (n <= g_params.subtree_max) {
            OrderSubtreeSeq(input, std::move(level[i]), scratch);
          } else {
            children[i] = SplitPieceSeq(input, std::move(level[i]), scratch);
            ProfileSeq(kSeqCall, ProfileNow() - t_task);
          }
          ProfileSeq(kSeqTotal, ProfileNow() - t_task);
        },
        1, false);
    size_t total = 0;
    for (auto& tasks : children) {
      total += tasks.size();
    }
    std::vector<Task> next;
    next.reserve(total);
    for (auto& tasks : children) {
      for (auto& task : tasks) {
        next.push_back(std::move(task));
      }
    }
    if (g_params.profile) {
      fprintf(stderr, "[lvl] %2d: %zu tasks, largest %zu, %.3fs\n", depth,
              num_tasks, max_n, Now() - t_start);
    }
    // Return the pool memory that the smaller pieces of the next level cannot
    // reuse.
    size_t next_max_n = 1;
    for (auto& task : next) {
      next_max_n = std::max(next_max_n, task.gid.size());
    }
    PoolClear(next_max_n);
    level.swap(next);
  }
}

}  // namespace

PodVector<unsigned> NestedDissection(const InputGraph& input) {
  PodVector<unsigned> order(g_graph.num_vertices);
  std::vector<Task> top = TopLevelTasks(order);
  // The tasks carry their own topology. From here on only the coordinates and
  // the vertex count of g_graph are read, so the rest is released.
  for (PodVector<uint32_t>* a :
       {&g_graph.edge_u, &g_graph.edge_v, &g_graph.adj_first, &g_graph.adj,
        &g_graph.adj_edge, &g_graph.rot_first, &g_graph.rot_edge,
        &g_graph.cross_first, &g_graph.cross_list}) {
    PodVector<uint32_t>().swap(*a);
  }
  PodVector<Crossing>().swap(g_graph.crossings);
  RunLevels(input, std::move(top));
  return order;
}

}  // namespace planarcutter
