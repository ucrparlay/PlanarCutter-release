// Tunneling walls: the lifted graph of a piece, the tunneling BFS of each job,
// the trace-back of the wall with its parity repair, and the validation of the
// walls.
//
// Terms used in this file:
//   job          One candidate (direction, slab fraction) of the piece, with
//                its terminals S and T and its W and E runs on the outer face.
//                The wall is a shortest path from the W run to the E run.
//   lifted edge  An edge that takes part in a crossing. Its segments no longer
//                separate faces: the BFS, which alternates between vertices
//                and faces, may also step from a face to the face on the other
//                side of a lifted segment.
//   passage      Such a step under a lifted segment. It costs one level, like
//                a vertex, so one frontier per level suffices.
//   merged face  The faces across the same lifted edge from a common face are
//                merged into one (transitively, never with the outer face):
//                moving between them passes the edge twice, which is free. The
//                BFS claims, enters and opens a merged face as a whole.
//   same-terminal barrier
//                A lifted edge with both ends in the same terminal cannot be
//                passed, since an odd passage would leave a terminal vertex on
//                the wrong side. The exception is a chain whose interior
//                leaves the terminal's slab.
//   parity repair
//                A lifted edge that the wall passes an odd number of times has
//                its ends on opposite sides of the wall, so one end must join
//                the separator. A minimum vertex cover picks the fewest ends.
//                Edges passed an even number of times need nothing.
#include "src/separator/tunneling.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "src/graph/embedding.h"
#include "src/separator/candidates.h"
#include "src/separator/piece.h"
#include "src/util/common.h"
#include "src/util/params.h"
#include "src/util/profile.h"

namespace planarcutter {

StatCounter g_tunnel_pieces, g_tunnel_pieces_solved, g_tunnel_graph_us,
    g_tunnel_terminal_us, g_repair_walls, g_repair_non_bipartite;

namespace {

// Marks a frontier item as a passage into a merged face (kPassageFlag | face)
// rather than a vertex.
constexpr uint32_t kPassageFlag = 1u << 31;

// The lifted graph of a piece, shared read-only by all its jobs.
struct LiftGraph {
  // Per edge: whether it takes part in a crossing.
  parlay::sequence<uint8_t> lifted;
  // Per face: its index among the faces next to a lifted segment, or kNone.
  // Only these faces can be the target of a passage, so the per-job passage
  // state is indexed by it.
  parlay::sequence<uint32_t> lifted_face_index;
  uint32_t num_lifted_faces = 1;  // at least 1, so that arrays are not empty
  // Per face: its merged face, named by the smallest member.
  parlay::sequence<uint32_t> rep;
  // The members of merged face r, by increasing id, are
  // members[member_first[r] .. member_first[r + 1]).
  parlay::sequence<uint32_t> member_first, members;
};

void MarkLiftedEdges(const PlanarPiece& piece, LiftGraph& lift) {
  lift.lifted = parlay::sequence<uint8_t>(piece.num_edges, 0);
  // The virtual vertices are the crossings. Several crossings may mark the
  // same edge, hence the atomic stores.
  parlay::parallel_for(piece.num_real, piece.num_vertices, [&](size_t x) {
    uint32_t ea, eb;
    CrossingEdges(piece, x, ea, eb);
    if (eb != kNone) {
      __atomic_store_n(&lift.lifted[ea], uint8_t{1}, __ATOMIC_RELAXED);
      __atomic_store_n(&lift.lifted[eb], uint8_t{1}, __ATOMIC_RELAXED);
    }
  });
}

// Numbers the faces next to a lifted segment.
void IndexLiftedFaces(const PlanarPiece& piece, LiftGraph& lift) {
  parlay::sequence<uint8_t> next_to_lifted(piece.num_faces, 0);
  parlay::parallel_for(0, piece.num_segments, [&](size_t seg) {
    if (lift.lifted[piece.seg_edge[seg]]) {
      next_to_lifted[piece.face[2 * seg]] = 1;
      next_to_lifted[piece.face[2 * seg + 1]] = 1;
    }
  });
  auto [offset, total] = parlay::scan(parlay::map(
      next_to_lifted, [](uint8_t x) { return static_cast<uint32_t>(x); }));
  lift.num_lifted_faces = std::max<uint32_t>(1, total);
  lift.lifted_face_index = parlay::tabulate(piece.num_faces, [&](uint32_t f) {
    return next_to_lifted[f] ? offset[f] : kNone;
  });
}

// Builds the merged faces. For every lifted edge e and face f on one side of
// it, the faces across e from f form a group, and the faces of a group are
// united. Segments on the outer face take no part.
void MergeFaces(const PlanarPiece& piece, LiftGraph& lift) {
  auto segs = parlay::filter(
      parlay::iota<uint32_t>(piece.num_segments), [&](uint32_t seg) {
        uint32_t a = piece.face[2 * seg], b = piece.face[2 * seg + 1];
        return lift.lifted[piece.seg_edge[seg]] && a != b &&
               a != piece.outer_face && b != piece.outer_face;
      });
  // ((edge, face), face across the edge), for both sides of every segment.
  // After sorting, the faces of a group are consecutive.
  parlay::sequence<std::pair<uint64_t, uint32_t>> across(2 * segs.size());
  parlay::parallel_for(0, segs.size(), [&](size_t i) {
    const uint32_t seg = segs[i];
    const uint64_t edge = piece.seg_edge[seg];
    const uint32_t a = piece.face[2 * seg], b = piece.face[2 * seg + 1];
    across[2 * i] = {(edge << 32) | a, b};
    across[2 * i + 1] = {(edge << 32) | b, a};
  });
  across = parlay::sort(across);
  UnionFind uf(piece.num_faces);  // the root of a set is its smallest id
  parlay::parallel_for(1, across.size(), [&](size_t i) {
    if (across[i].first == across[i - 1].first) {
      uf.Unite(across[i].second, across[i - 1].second);
    }
  });
  lift.rep =
      parlay::tabulate(piece.num_faces, [&](uint32_t f) { return uf.Find(f); });
  auto count = parlay::histogram_by_index(lift.rep, piece.num_faces);
  auto [offset, total] = parlay::scan(
      parlay::map(count, [](size_t c) { return static_cast<uint32_t>(c); }));
  lift.member_first = parlay::sequence<uint32_t>(piece.num_faces + 1);
  parlay::parallel_for(0, piece.num_faces,
                       [&](size_t f) { lift.member_first[f] = offset[f]; });
  lift.member_first[piece.num_faces] = total;
  // The sort is stable, so the members of a merged face stay in id order.
  lift.members = parlay::integer_sort(parlay::iota<uint32_t>(piece.num_faces),
                                      [&](uint32_t f) { return lift.rep[f]; });
}

LiftGraph BuildLiftGraph(const PlanarPiece& piece) {
  LiftGraph lift;
  MarkLiftedEdges(piece, lift);
  IndexLiftedFaces(piece, lift);
  MergeFaces(piece, lift);
  return lift;
}

// The BFS levels of one job. The BFS keeps no parents: TraceWall reads the
// wall off the levels.
struct LiftLevels {
  // Per vertex: its level.
  parlay::sequence<uint32_t> vertex_dist;
  // Per merged face, stored at its representative: the level at which it was
  // entered.
  parlay::sequence<uint32_t> face_level;
  // Per merged face, at the lifted_face_index of its representative: the level
  // of its passage item. A merged face gets at most one.
  parlay::sequence<uint32_t> passage_level;
};

struct LiftJob {
  int dir = 0;
  // The largest key of the S-slab and the smallest key of the T-slab along
  // dir, for the same-terminal chain rule (LeavesSlab).
  int64_t threshold_s = 0, threshold_t = 0;
  parlay::sequence<uint8_t> labels;  // per vertex, see Label
  // The W run (the initial frontier) and the E run, sorted and without repeats.
  parlay::sequence<uint32_t> w_run;
  std::vector<uint32_t> e_run;
  // The tie order of dir, used by TraceWall.
  const TieOrder* tie_order = nullptr;
  bool active = false;  // set up successfully, so its BFS runs
  Candidate cand;       // the wall, or the reason it failed
  LiftLevels levels;
};

// The exception to the same-terminal barrier: lifted edge e, with both ends in
// `terminal`, may be passed if it is a chain whose interior leaves the
// terminal's slab along the job's direction. An example is a ferry line
// between two ports in T that calls at a port elsewhere.
bool LeavesSlab(const PlanarPiece& piece, const LiftJob& job, uint32_t e,
                uint8_t terminal) {
  if (g_polylines.ext_idx.empty()) {
    return false;
  }
  const uint32_t gid = piece.edge_gid[e];
  if (gid < g_polylines.num_core_edges) {
    return false;  // an edge of the input graph, not a chain
  }
  const uint32_t chain = g_polylines.ext_idx[gid - g_polylines.num_core_edges];
  if (chain == kNone) {
    return false;  // a chain without crossings
  }
  // Per chain: the smallest key of its interior for each direction, then the
  // largest.
  const int64_t* extent =
      &g_polylines.ext[2 * kNumDirs * static_cast<size_t>(chain)];
  return terminal == kTerminalS ? extent[kNumDirs + job.dir] > job.threshold_s
                                : extent[job.dir] < job.threshold_t;
}

// Whether the BFS of `job` may pass under edge e: e is lifted and not a
// same-terminal barrier.
bool Passable(const PlanarPiece& piece, const LiftGraph& lift,
              const LiftJob& job, uint32_t e) {
  if (!lift.lifted[e]) {
    return false;
  }
  const uint8_t a = job.labels[piece.edge_u[e]],
                b = job.labels[piece.edge_v[e]];
  return !(a == b && (a == kTerminalS || a == kTerminalT)) ||
         LeavesSlab(piece, job, e, a);
}

// The terminals of one job, as computed for all jobs by FindSharedTerminals:
// for each position of the S-slab and of the T-slab whether the vertex there
// belongs to the terminal, and the terminal sizes.
struct SharedTerminals {
  parlay::sequence<uint8_t> keep_s, keep_t;
  uint32_t term_size_s = 0, term_size_t = 0;
};

// Sets up `job`: its labels (the base labels, with the slab vertices marked as
// terminal or free), the slab boundary keys, and its W and E runs.
// slab_sizes[0] and slab_sizes[1] are the sizes of the S-slab and the T-slab.
// Sets job.active on success and job.cand.fail otherwise.
void PrepareJob(const PlanarPiece& piece, ProjectionOrder proj,
                const uint32_t* slab_sizes,
                const parlay::sequence<uint8_t>& base_labels,
                const SharedTerminals& terminals, LiftJob& job) {
  Candidate& cand = job.cand;
  if (terminals.term_size_s == 0 || terminals.term_size_t == 0) {
    cand.fail = kFailTerminal;
    return;
  }
  const uint32_t num_real = piece.num_real;
  const uint32_t slab_s = slab_sizes[0], slab_t = slab_sizes[1];
  job.labels = base_labels;
  // Slab position i counts through the S-slab from the start of the order,
  // then through the T-slab from its end.
  auto label_slab_vertex = [&](size_t i) {
    if (i < slab_s) {
      job.labels[proj[i]] = terminals.keep_s[i] ? kTerminalS : kFree;
    } else {
      i -= slab_s;
      job.labels[proj[num_real - 1 - i]] =
          terminals.keep_t[i] ? kTerminalT : kFree;
    }
  };
  if (slab_s + slab_t >= kBigSlab) {
    parlay::parallel_for(0, slab_s + slab_t, label_slab_vertex);
  } else {
    for (uint32_t i = 0; i < slab_s + slab_t; i++) {
      label_slab_vertex(i);
    }
  }
  auto key = [&](uint32_t v) {
    return kDirX[job.dir] * piece.x(v) + kDirY[job.dir] * piece.y(v);
  };
  job.threshold_s = key(proj[slab_s - 1]);
  job.threshold_t = key(proj[num_real - slab_t]);
  std::vector<uint32_t> w_run;
  job.e_run.clear();
  if (!ForEachOuterRunVertex(piece, job.labels.begin(),
                             [&](int kind, uint32_t v) {
                               (kind == kWRun ? w_run : job.e_run).push_back(v);
                             })) {
    cand.fail = kFailNoLabel;
    return;
  }
  for (std::vector<uint32_t>* run : {&w_run, &job.e_run}) {
    std::sort(run->begin(), run->end());
    run->erase(std::unique(run->begin(), run->end()), run->end());
  }
  if (w_run.empty() || job.e_run.empty()) {
    cand.fail = kFailNoRuns;
    return;
  }
  job.w_run = parlay::sequence<uint32_t>(w_run.begin(), w_run.end());
  job.active = true;
}

// Processes one frontier item of level `level` and appends the items it
// discovers to `out`. A vertex enters the merged faces around it; a passage
// item kPassageFlag | r enters merged face r. The item that claims a face
// opens it: the free vertices on its boundary get level + 1, and so do
// passages into the merged faces behind its passable lifted segments.
//
// Every level slot is claimed by compare-and-swap, and the claimer does the
// follow-up work. Which of several items of a level wins the claim does not
// affect the levels, and only the levels are kept.
void ExpandItem(const PlanarPiece& piece, const LiftGraph& lift, LiftJob& job,
                uint32_t level, uint32_t item,
                parlay::sequence<uint32_t>& out) {
  LiftLevels& levels = job.levels;
  auto open_face = [&](uint32_t r) {
    for (uint32_t i = lift.member_first[r]; i < lift.member_first[r + 1]; i++) {
      const uint32_t f = lift.members[i];
      for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1]; j++) {
        const uint32_t h = piece.face_half_edges[j], v = piece.Tail(h);
        if (v < piece.num_real && job.labels[v] == kFree &&
            ClaimLevel(&levels.vertex_dist[v], kNone, level + 1)) {
          out.push_back(v);
        }
        if (!Passable(piece, lift, job, piece.seg_edge[h >> 1])) {
          continue;
        }
        const uint32_t across = piece.face[h ^ 1];
        if (across == piece.outer_face) {
          continue;
        }
        const uint32_t r2 = lift.rep[across];
        if (r2 == r || levels.face_level[r2] != kNone) {
          continue;
        }
        if (ClaimLevel(&levels.passage_level[lift.lifted_face_index[r2]], kNone,
                       level + 1)) {
          out.push_back(kPassageFlag | r2);
        }
      }
    }
  };
  if (item & kPassageFlag) {
    const uint32_t r = item & ~kPassageFlag;
    if (ClaimLevel(&levels.face_level[r], kNone, level)) {
      open_face(r);
    }
    return;
  }
  for (uint32_t j = piece.rot_first[item]; j < piece.rot_first[item + 1]; j++) {
    const uint32_t f = piece.face[piece.rot[j]];
    if (f == piece.outer_face) {
      continue;
    }
    const uint32_t r = lift.rep[f];
    if (ClaimLevel(&levels.face_level[r], kNone, level)) {
      open_face(r);
    }
  }
}

// The tunneling BFS of one job. The W run is level 1, and the BFS stops at the
// level that reaches the first E vertex.
void TunnelBfs(const PlanarPiece& piece, const LiftGraph& lift, LiftJob& job) {
  LiftLevels& levels = job.levels;
  levels.vertex_dist = parlay::sequence<uint32_t>(piece.num_vertices, kNone);
  levels.face_level = parlay::sequence<uint32_t>(piece.num_faces, kNone);
  levels.passage_level =
      parlay::sequence<uint32_t>(lift.num_lifted_faces, kNone);
  for (uint32_t v : job.w_run) {
    levels.vertex_dist[v] = 1;
  }
  parlay::sequence<uint32_t> frontier(job.w_run.begin(), job.w_run.end());
  auto reaches_e = [&](const parlay::sequence<uint32_t>& items) {
    std::atomic<bool> hit{false};
    parlay::parallel_for(0, items.size(), [&](size_t i) {
      const uint32_t item = items[i];
      if (!(item & kPassageFlag) &&
          std::binary_search(job.e_run.begin(), job.e_run.end(), item)) {
        hit.store(true, std::memory_order_relaxed);
      }
    });
    return hit.load();
  };
  // The test comes first because a W vertex may also be an E vertex, which
  // gives a wall of one vertex.
  for (uint32_t level = 1; !frontier.empty() && !reaches_e(frontier); level++) {
    frontier = ExpandFrontier<uint32_t>(
        frontier, [&](uint32_t item, parlay::sequence<uint32_t>& out) {
          ExpandItem(piece, lift, job, level, item, out);
        });
  }
}

using VertexPair = std::pair<uint32_t, uint32_t>;

// The graph formed by a set of odd edges, with its vertices renumbered.
struct ConflictGraph {
  std::vector<uint32_t> vertex;  // per node: its vertex in the piece
  std::vector<std::vector<uint32_t>> adj;
  std::vector<uint32_t> comp;           // per node: its connected component
  std::vector<uint8_t> side;            // per node: its colour in a 2-colouring
  std::vector<uint8_t> comp_bipartite;  // per component: colouring is proper

  uint32_t size() const { return vertex.size(); }
  bool InBipartiteComp(uint32_t u) const {
    return comp_bipartite[comp[u]] != 0;
  }
};

ConflictGraph BuildConflictGraph(const std::vector<VertexPair>& edges) {
  ConflictGraph graph;
  std::vector<uint32_t>& vertex = graph.vertex;
  for (auto [a, b] : edges) {
    vertex.push_back(a);
    vertex.push_back(b);
  }
  std::sort(vertex.begin(), vertex.end());
  vertex.erase(std::unique(vertex.begin(), vertex.end()), vertex.end());
  const uint32_t n = vertex.size();
  auto node_of = [&](uint32_t v) {
    return static_cast<uint32_t>(
        std::lower_bound(vertex.begin(), vertex.end(), v) - vertex.begin());
  };
  graph.adj.resize(n);
  for (auto [a, b] : edges) {
    graph.adj[node_of(a)].push_back(node_of(b));
    graph.adj[node_of(b)].push_back(node_of(a));
  }
  // Connected components, each 2-coloured by a BFS.
  graph.comp.assign(n, kNone);
  graph.side.assign(n, 0);
  for (uint32_t start = 0; start < n; start++) {
    if (graph.comp[start] != kNone) {
      continue;
    }
    const uint32_t c = graph.comp_bipartite.size();
    graph.comp_bipartite.push_back(1);
    graph.comp[start] = c;
    std::vector<uint32_t> queue{start};
    for (size_t i = 0; i < queue.size(); i++) {
      const uint32_t u = queue[i];
      for (uint32_t w : graph.adj[u]) {
        if (graph.comp[w] == kNone) {
          graph.comp[w] = c;
          graph.side[w] = 1 - graph.side[u];
          queue.push_back(w);
        } else if (graph.side[w] == graph.side[u]) {
          graph.comp_bipartite[c] = 0;
        }
      }
    }
  }
  return graph;
}

// Appends a minimum vertex cover of the bipartite components of `graph` to
// `cover`. A maximum matching is grown from side 0 by augmenting paths. By
// König's theorem the cover then consists of the side-0 nodes that no
// alternating path from an unmatched side-0 node reaches, and the side-1 nodes
// that one does reach.
void AppendMinimumCover(const ConflictGraph& graph,
                        std::vector<uint32_t>& cover) {
  const uint32_t n = graph.size();
  std::vector<uint32_t> mate(n, kNone), seen(n, kNone);
  auto augment = [&](auto&& self, uint32_t u, uint32_t stamp) -> bool {
    for (uint32_t w : graph.adj[u]) {
      if (seen[w] == stamp) {
        continue;
      }
      seen[w] = stamp;
      if (mate[w] == kNone || self(self, mate[w], stamp)) {
        mate[w] = u;
        mate[u] = w;
        return true;
      }
    }
    return false;
  };
  for (uint32_t u = 0; u < n; u++) {
    if (graph.InBipartiteComp(u) && graph.side[u] == 0) {
      augment(augment, u, u);
    }
  }
  std::vector<uint8_t> reached(n, 0);
  std::vector<uint32_t> queue;
  for (uint32_t u = 0; u < n; u++) {
    if (graph.InBipartiteComp(u) && graph.side[u] == 0 && mate[u] == kNone) {
      reached[u] = 1;
      queue.push_back(u);
    }
  }
  // Alternating paths leave side 0 by unmatched edges and side 1 by matched
  // ones.
  for (size_t i = 0; i < queue.size(); i++) {
    const uint32_t u = queue[i];
    for (uint32_t w : graph.adj[u]) {
      if (!reached[w] && (graph.side[u] == 0 ? mate[u] != w : mate[u] == w)) {
        reached[w] = 1;
        queue.push_back(w);
      }
    }
  }
  for (uint32_t u = 0; u < n; u++) {
    if (graph.InBipartiteComp(u) &&
        (graph.side[u] == 0) != static_cast<bool>(reached[u])) {
      cover.push_back(graph.vertex[u]);
    }
  }
}

// Appends a greedy vertex cover of the components of `graph` that are not
// bipartite: repeatedly the node with the most uncovered edges, ties to the
// smaller id.
void AppendGreedyCover(const ConflictGraph& graph,
                       std::vector<uint32_t>& cover) {
  const uint32_t n = graph.size();
  std::vector<uint8_t> taken(n, 0);
  for (uint32_t c = 0; c < graph.comp_bipartite.size(); c++) {
    if (graph.comp_bipartite[c]) {
      continue;
    }
    g_repair_non_bipartite++;
    for (;;) {
      uint32_t best = kNone, best_degree = 0;
      for (uint32_t u = 0; u < n; u++) {
        if (graph.comp[u] != c || taken[u]) {
          continue;
        }
        uint32_t degree = 0;
        for (uint32_t w : graph.adj[u]) {
          degree += !taken[w];
        }
        if (degree > best_degree) {
          best_degree = degree;
          best = u;
        }
      }
      if (best == kNone) {
        break;
      }
      taken[best] = 1;
      cover.push_back(graph.vertex[best]);
    }
  }
}

// The parity repair of `wall`: every lifted edge that the wall passes an odd
// number of times (`passes` maps an edge to its count) gets an end added to
// the wall. Returns false if some odd edge has no end that may be cut.
//
// Which ends may be cut: a free end always. A terminal end only if both ends
// of one of its odd edges are terminal vertices and, unless allow_all, it is a
// core vertex. Such a vertex leaves its terminal, and the wall is marked
// cuts_terminal because the terminal may then fall apart.
//
// An edge with a single allowed end forces that end. The remaining edges have
// their ends on opposite sides of the wall and so form a bipartite graph, of
// which a minimum vertex cover is taken. A component can fail to be bipartite
// only when an edge is drawn partly outside the piece; it is covered greedily.
bool ParityRepair(const PlanarPiece& piece, LiftJob& job, bool allow_all,
                  const std::unordered_map<uint32_t, uint32_t>& passes,
                  std::vector<uint32_t>& wall) {
  const parlay::sequence<uint8_t>& labels = job.labels;
  auto is_terminal = [&](uint32_t v) {
    return labels[v] == kTerminalS || labels[v] == kTerminalT;
  };
  // The odd edges that the wall does not cut already, as sorted vertex pairs.
  const std::unordered_set<uint32_t> in_wall(wall.begin(), wall.end());
  std::vector<VertexPair> odd_edges;
  for (auto& [e, count] : passes) {
    const uint32_t a = piece.edge_u[e], b = piece.edge_v[e];
    if ((count & 1) && !in_wall.count(a) && !in_wall.count(b)) {
      odd_edges.push_back({std::min(a, b), std::max(a, b)});
    }
  }
  if (odd_edges.empty()) {
    job.cand.cuts_terminal = false;
    return true;
  }
  g_repair_walls++;
  std::sort(odd_edges.begin(), odd_edges.end());
  odd_edges.erase(std::unique(odd_edges.begin(), odd_edges.end()),
                  odd_edges.end());

  std::unordered_set<uint32_t> cuttable_terminals;
  for (auto [a, b] : odd_edges) {
    if (is_terminal(a) && is_terminal(b)) {
      for (uint32_t v : {a, b}) {
        if (allow_all || !piece.NonCoreClass(v)) {
          cuttable_terminals.insert(v);
        }
      }
    }
  }
  auto allowed = [&](uint32_t v) {
    return !is_terminal(v) || cuttable_terminals.count(v);
  };

  // The forced ends first, then a cover of the edges they leave uncovered.
  std::vector<uint32_t> cover;
  for (auto [a, b] : odd_edges) {
    const bool ok_a = allowed(a), ok_b = allowed(b);
    if (!ok_a && !ok_b) {
      return false;
    }
    if (ok_a != ok_b) {
      cover.push_back(ok_a ? a : b);
    }
  }
  std::sort(cover.begin(), cover.end());
  cover.erase(std::unique(cover.begin(), cover.end()), cover.end());
  std::vector<VertexPair> uncovered;
  for (auto [a, b] : odd_edges) {
    if (!std::binary_search(cover.begin(), cover.end(), a) &&
        !std::binary_search(cover.begin(), cover.end(), b)) {
      uncovered.push_back({a, b});
    }
  }
  if (!uncovered.empty()) {
    const ConflictGraph graph = BuildConflictGraph(uncovered);
    AppendMinimumCover(graph, cover);
    AppendGreedyCover(graph, cover);
    std::sort(cover.begin(), cover.end());
  }

  bool cuts_terminal = false;
  for (uint32_t v : cover) {
    wall.push_back(v);
    if (is_terminal(v)) {
      job.labels[v] = kFree;
      cuts_terminal = true;
    }
  }
  job.cand.cuts_terminal = cuts_terminal;
  return true;
}

// Finds the passage by which the BFS entered merged face r: the first passable
// lifted segment, taking the members of r in id order and their half-edges in
// face order, whose other face lies in a merged face entered one level before
// r. Returns kPassageFlag | that face and stores the segment in *seg if seg is
// not null; returns kNone if there is no such segment.
uint32_t PassageInto(const PlanarPiece& piece, const LiftGraph& lift,
                     const LiftJob& job, uint32_t r, uint32_t* seg) {
  const LiftLevels& levels = job.levels;
  const uint32_t level = levels.face_level[r];
  for (uint32_t i = lift.member_first[r]; i < lift.member_first[r + 1]; i++) {
    const uint32_t f = lift.members[i];
    for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1]; j++) {
      const uint32_t h = piece.face_half_edges[j];
      if (!Passable(piece, lift, job, piece.seg_edge[h >> 1])) {
        continue;
      }
      const uint32_t across = piece.face[h ^ 1];
      if (across != piece.outer_face && lift.rep[across] != r &&
          levels.face_level[lift.rep[across]] == level - 1) {
        if (seg) {
          *seg = h >> 1;
        }
        return kPassageFlag | across;
      }
    }
  }
  return kNone;
}

// Returns the BFS parent of merged face r: of the boundary vertices that
// entered it (those at the level of r), the first in the tie order. If no
// vertex entered it, the passage into it (see PassageInto).
uint32_t FaceParent(const PlanarPiece& piece, const LiftGraph& lift,
                    const LiftJob& job, uint32_t r) {
  const LiftLevels& levels = job.levels;
  const uint32_t level = levels.face_level[r];
  TieOrder::RunningMin first(*job.tie_order);
  for (uint32_t i = lift.member_first[r]; i < lift.member_first[r + 1]; i++) {
    const uint32_t f = lift.members[i];
    for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1]; j++) {
      const uint32_t v = piece.Tail(piece.face_half_edges[j]);
      if (levels.vertex_dist[v] == level && v != first.vertex) {
        first.Offer(v);
      }
    }
  }
  return first.vertex != kNone ? first.vertex
                               : PassageInto(piece, lift, job, r, nullptr);
}

// Returns the E vertex where the wall ends: of those the BFS reached at the
// smallest level, the first in the tie order. kNone if it reached none.
uint32_t WallEnd(const LiftJob& job) {
  const LiftLevels& levels = job.levels;
  uint32_t min_dist = kNone;
  for (uint32_t v : job.e_run) {
    min_dist = std::min(min_dist, levels.vertex_dist[v]);
  }
  TieOrder::RunningMin first(*job.tie_order);
  if (min_dist != kNone) {
    for (uint32_t v : job.e_run) {
      if (levels.vertex_dist[v] == min_dist) {
        first.Offer(v);
      }
    }
  }
  return first.vertex;
}

// Reads the wall of `job` off its BFS levels, repairs its parity, and returns
// the candidate (not validated; its labels are those after the repair).
//
// The BFS records no parents, so the trace-back chooses among all the parents
// the BFS could have used, always the first in the tie order of the job's
// direction (the vertex closest to the weighted median of the projection
// order). This keeps walls near the middle of the piece and makes the wall
// independent of how the parallel BFS was scheduled.
Candidate TraceWall(const PlanarPiece& piece, const LiftGraph& lift,
                    LiftJob& job, bool allow_all) {
  Candidate& cand = job.cand;
  if (!job.active) {
    return std::move(cand);
  }
  const LiftLevels& levels = job.levels;
  const uint32_t end = WallEnd(job);
  if (end == kNone) {
    cand.fail = kFailNoWall;
    return std::move(cand);
  }
  std::vector<uint32_t> wall{end};
  // Lifted edge -> how often the wall passes under it.
  std::unordered_map<uint32_t, uint32_t> passes;
  for (uint32_t v = end; levels.vertex_dist[v] > 1;) {
    // Among the faces around v that were entered one level before v, pick the
    // one with the best parent: a vertex parent beats a passage, vertices
    // compare by the tie order, passages by face id.
    TieOrder::RunningMin best_vertex(*job.tie_order);
    uint32_t best_passage = kNone;
    uint32_t face_of_vertex = kNone, face_of_passage = kNone;
    for (uint32_t j = piece.rot_first[v]; j < piece.rot_first[v + 1]; j++) {
      const uint32_t f = piece.face[piece.rot[j]];
      if (f == piece.outer_face ||
          levels.face_level[lift.rep[f]] + 1 != levels.vertex_dist[v]) {
        continue;
      }
      const uint32_t parent = FaceParent(piece, lift, job, lift.rep[f]);
      if (parent == kNone) {
        continue;
      }
      if (!(parent & kPassageFlag)) {
        if (parent != best_vertex.vertex) {
          const uint32_t old = best_vertex.vertex;
          best_vertex.Offer(parent);
          if (best_vertex.vertex != old) {
            face_of_vertex = f;
          }
        }
      } else if (parent < best_passage) {
        best_passage = parent;
        face_of_passage = f;
      }
    }
    const bool via_vertex = best_vertex.vertex != kNone;
    uint32_t f = via_vertex ? face_of_vertex : face_of_passage;
    uint32_t parent = via_vertex ? best_vertex.vertex : best_passage;
    if (f == kNone) {
      break;
    }
    // Follow passages back, face to face, until a vertex entered the face.
    while (parent != kNone && (parent & kPassageFlag)) {
      uint32_t seg = kNone;
      PassageInto(piece, lift, job, lift.rep[f], &seg);
      passes[piece.seg_edge[seg]]++;
      f = parent & ~kPassageFlag;
      parent = FaceParent(piece, lift, job, lift.rep[f]);
    }
    if (parent == kNone) {
      break;
    }
    wall.push_back(parent);
    v = parent;
  }
  if (!ParityRepair(piece, job, allow_all, passes, wall)) {
    cand.fail = kFailRepair;
    return std::move(cand);
  }
  cand.sep = parlay::sequence<uint32_t>(wall.begin(), wall.end());
  cand.k = wall.size();
  cand.labels = std::move(job.labels);
  return std::move(cand);
}

// Shared state for validating all walls of a piece with one connectivity pass:
// the connected components of the piece without the union of the walls.
// ValidateWall then adds the vertices of the other walls back for each wall.
struct WallBase {
  // Per vertex: its component, or kNone if it is on some wall.
  parlay::sequence<uint32_t> comp_id;
  parlay::sequence<uint64_t> comp_weight;  // per component
  uint64_t weight_total = 0;               // the sum of comp_weight
  std::vector<uint32_t> wall_union;        // the vertices on some wall
};

void BuildWallBase(const PlanarPiece& piece,
                   const std::vector<const Candidate*>& walls, WallBase& base) {
  const uint32_t num_real = piece.num_real;
  parlay::sequence<uint8_t> on_wall(num_real, 0);
  for (const Candidate* wall : walls) {
    for (uint32_t v : wall->sep) {
      if (!on_wall[v]) {
        on_wall[v] = 1;
        base.wall_union.push_back(v);
      }
    }
  }
  UnionFind uf(num_real);
  parlay::parallel_for(0, piece.num_edges, [&](size_t e) {
    uint32_t a = piece.edge_u[e], b = piece.edge_v[e];
    if (!on_wall[a] && !on_wall[b]) {
      uf.Unite(a, b);
    }
  });
  parlay::sequence<uint32_t> comp_size;
  auto active = parlay::tabulate(
      num_real, [&](uint32_t v) { return static_cast<uint8_t>(!on_wall[v]); });
  uint32_t num_comps =
      LabelComponents(uf, num_real, active.begin(), base.comp_id, comp_size);
  if (g_vertex_weight.empty()) {
    base.comp_weight = parlay::map(
        comp_size, [](uint32_t x) { return static_cast<uint64_t>(x); });
  } else if (num_comps == 0) {
    // The walls cover every vertex, which happens in a piece of a few heavy
    // contracted vertices. reduce_by_index needs at least one bucket.
    base.comp_weight = parlay::sequence<uint64_t>();
  } else {
    base.comp_weight = parlay::reduce_by_index(
        parlay::map(parlay::filter(parlay::iota<uint32_t>(num_real),
                                   [&](uint32_t v) { return !on_wall[v]; }),
                    [&](uint32_t v) {
                      return std::pair<uint32_t, uint64_t>(
                          base.comp_id[v], WeightOf(piece.gid[v]));
                    }),
        num_comps);
  }
  base.weight_total = parlay::reduce(base.comp_weight);
}

// Validates one wall whose terminals are intact (no cuts_terminal). The
// vertices of the other walls are joined to the components of `base` by a
// small union-find whose nodes are base components and single vertices. Each
// terminal is connected, so S and T each lie in one component. If it is the
// same one the wall is not a separator; otherwise their weights are the side
// weights, and AcceptSides assigns the remaining components.
void ValidateWall(const PlanarPiece& piece, const WallBase& base,
                  Candidate& cand) {
  const parlay::sequence<uint8_t>& labels = cand.labels;
  const uint32_t num_real = piece.num_real;
  const size_t s = parlay::find_if(labels.cut(0, num_real),
                                   [](uint8_t x) { return x == kTerminalS; }) -
                   labels.begin();
  const size_t t = parlay::find_if(labels.cut(0, num_real),
                                   [](uint8_t x) { return x == kTerminalT; }) -
                   labels.begin();
  if (s >= num_real || t >= num_real) {
    ValidateCandidate(piece, cand);
    return;
  }
  std::unordered_set<uint32_t> wall(cand.sep.begin(), cand.sep.end());
  // Node key (a base component, or 1 << 32 | vertex) -> node.
  std::unordered_map<uint64_t, uint32_t> node_id;
  std::vector<uint32_t> parent;
  std::vector<uint64_t> weight;
  auto node = [&](uint64_t key, uint64_t node_weight) {
    auto [it, inserted] =
        node_id.emplace(key, static_cast<uint32_t>(parent.size()));
    if (inserted) {
      parent.push_back(it->second);
      weight.push_back(node_weight);
    }
    return it->second;
  };
  auto node_of = [&](uint32_t v) {
    uint32_t c = base.comp_id[v];
    return c != kNone ? node(c, base.comp_weight[c])
                      : node((1ull << 32) | v, WeightOf(piece.gid[v]));
  };
  auto find = [&](uint32_t x) {
    while (parent[x] != x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  };
  auto unite = [&](uint32_t a, uint32_t b) {
    a = find(a);
    b = find(b);
    if (a == b) {
      return;
    }
    if (a < b) {
      std::swap(a, b);
    }
    parent[a] = b;
    weight[b] += weight[a];
  };
  uint64_t readded_weight = 0;
  for (uint32_t v : base.wall_union) {
    if (wall.count(v)) {
      continue;
    }
    readded_weight += WeightOf(piece.gid[v]);
    uint32_t a = node_of(v);
    for (uint32_t j = piece.rot_first[v]; j < piece.rot_first[v + 1]; j++) {
      uint32_t w = piece.adj[j];
      if (!wall.count(w)) {
        unite(a, node_of(w));
      }
    }
  }
  const uint32_t comp_s = find(node_of(s)), comp_t = find(node_of(t));
  if (comp_s == comp_t) {
    cand.fail = kFailInvalid;
    cand.ok = false;
    return;
  }
  const uint64_t weight_a = weight[comp_s], weight_b = weight[comp_t];
  AcceptSides(cand, weight_a, weight_b,
              base.weight_total + readded_weight - weight_a - weight_b);
}

// Returns the slab sizes of all jobs: entry 2 * i is the size of the S-slab of
// job i and entry 2 * i + 1 that of its T-slab. Also initializes the tie order
// tie_order[d] of every direction d that has jobs. With vertex weights, the
// weight prefix sums of a direction are computed once and serve all its jobs.
std::vector<uint32_t> JobSlabSizes(
    const PlanarPiece& piece, const std::vector<double>& job_alpha,
    const std::vector<ProjectionOrder>& orders,
    const std::vector<std::vector<size_t>>& jobs_of_dir,
    std::vector<TieOrder>& tie_order) {
  const uint32_t num_real = piece.num_real;
  const size_t num_jobs = job_alpha.size();
  std::vector<uint32_t> slab_sizes(2 * num_jobs);
  for (size_t i = 0; i < num_jobs; i++) {
    slab_sizes[2 * i] = slab_sizes[2 * i + 1] =
        SlabSizeByCount(num_real, job_alpha[i]);
  }
  tie_order.assign(orders.size(), TieOrder());
  if (g_vertex_weight.empty() || num_real < kWeightedSlabMinVertices) {
    for (size_t d = 0; d < jobs_of_dir.size(); d++) {
      if (!jobs_of_dir[d].empty()) {
        tie_order[d].Init(piece, orders[d], d, nullptr,
                          OrderWeight(piece, orders[d]));
      }
    }
    return slab_sizes;
  }
  for (size_t d = 0; d < jobs_of_dir.size(); d++) {
    if (jobs_of_dir[d].empty()) {
      continue;
    }
    const ProjectionOrder proj = orders[d];
    auto [prefix, total] =
        parlay::scan(parlay::tabulate(num_real, [&](uint32_t i) {
          return g_vertex_weight[piece.gid[proj[i]]];
        }));
    for (size_t i : jobs_of_dir[d]) {
      WeightedSlabSizes(num_real, prefix, total, job_alpha[i],
                        slab_sizes[2 * i], slab_sizes[2 * i + 1]);
    }
    tie_order[d].Init(piece, proj, d, &prefix, total);
  }
  return slab_sizes;
}

// Computes the terminals of all jobs. The S-slabs of the jobs of one direction
// are nested prefixes of its order, and the T-slabs nested suffixes, so one
// pass per direction and end finds the terminals of all of them.
std::vector<SharedTerminals> FindSharedTerminals(
    const PlanarPiece& piece, const std::vector<ProjectionOrder>& orders,
    const std::vector<std::vector<size_t>>& jobs_of_dir,
    const std::vector<uint32_t>& slab_sizes, bool seq_path) {
  const size_t num_dirs = jobs_of_dir.size();
  // Indexed by 2 * direction + end (0: the S-slabs, 1: the T-slabs), then by
  // the position of the job in jobs_of_dir.
  std::vector<std::vector<parlay::sequence<uint8_t>>> keep_flags(2 * num_dirs);
  std::vector<std::vector<uint32_t>> term_sizes(2 * num_dirs);
  parlay::parallel_for(
      0, 2 * num_dirs,
      [&](size_t t) {
        const size_t d = t / 2;
        const bool t_end = t & 1;
        if (jobs_of_dir[d].empty()) {
          return;
        }
        std::vector<uint32_t> sizes;
        uint32_t largest = 0;  // the largest slab of the direction, either end
        for (size_t i : jobs_of_dir[d]) {
          sizes.push_back(slab_sizes[2 * i + t_end]);
          largest =
              std::max({largest, slab_sizes[2 * i], slab_sizes[2 * i + 1]});
        }
        if (parlay::num_workers() == 1 || (seq_path && largest < kBigSlab)) {
          NestedTerminals(piece, orders[d], t_end, sizes, keep_flags[t],
                          term_sizes[t]);
        } else {
          NestedTerminalsPar(piece, orders[d], t_end, sizes, keep_flags[t],
                             term_sizes[t]);
        }
      },
      1);
  std::vector<SharedTerminals> terminals(slab_sizes.size() / 2);
  for (size_t d = 0; d < num_dirs; d++) {
    for (size_t a = 0; a < jobs_of_dir[d].size(); a++) {
      SharedTerminals& term = terminals[jobs_of_dir[d][a]];
      term.keep_s = std::move(keep_flags[2 * d][a]);
      term.keep_t = std::move(keep_flags[2 * d + 1][a]);
      term.term_size_s = term_sizes[2 * d][a];
      term.term_size_t = term_sizes[2 * d + 1][a];
    }
  }
  return terminals;
}

// Seconds spent in the steps of TunnelCandidates.
struct TunnelTimes {
  double prep = 0, bfs = 0, post = 0;
};

// Returns the walls of all jobs, not validated: job setup, the BFSs of the
// jobs side by side, trace-back. Consumes `terminals`.
std::vector<Candidate> RunJobs(const PlanarPiece& piece, const LiftGraph& lift,
                               const std::vector<int>& job_dir,
                               const std::vector<ProjectionOrder>& orders,
                               const std::vector<uint32_t>& slab_sizes,
                               const parlay::sequence<uint8_t>& base_labels,
                               std::vector<SharedTerminals>& terminals,
                               bool allow_all,
                               const std::vector<TieOrder>& tie_order,
                               TunnelTimes& times) {
  const size_t num_jobs = job_dir.size();
  std::vector<LiftJob> jobs(num_jobs);
  std::vector<Candidate> walls(num_jobs);
  const double prep_start = Now();
  parlay::parallel_for(
      0, num_jobs,
      [&](size_t i) {
        jobs[i].dir = job_dir[i];
        jobs[i].tie_order = &tie_order[job_dir[i]];
        PrepareJob(piece, orders[job_dir[i]], &slab_sizes[2 * i], base_labels,
                   terminals[i], jobs[i]);
        terminals[i] = SharedTerminals();
      },
      1);
  const double bfs_start = Now();
  std::vector<LiftJob*> active;
  for (LiftJob& job : jobs) {
    if (job.active) {
      active.push_back(&job);
    }
  }
  parlay::parallel_for(
      0, active.size(), [&](size_t i) { TunnelBfs(piece, lift, *active[i]); },
      1);
  const double post_start = Now();
  times.prep += bfs_start - prep_start;
  times.bfs += post_start - bfs_start;
  if (g_params.profile) {
    g_tunnel_terminal_us +=
        static_cast<uint64_t>((bfs_start - prep_start) * 1e6);
  }
  parlay::parallel_for(
      0, num_jobs,
      [&](size_t i) {
        walls[i] = TraceWall(piece, lift, jobs[i], allow_all);
        jobs[i].w_run = parlay::sequence<uint32_t>();
      },
      1);
  times.post += Now() - post_start;
  // The level arrays are large; free them in parallel.
  parlay::parallel_for(
      0, num_jobs, [&](size_t i) { jobs[i].levels = LiftLevels(); }, 1);
  return walls;
}

// Estimates the ratio of a wall before validation. The balance is guessed from
// where the median projection key of the wall's vertices falls in the
// projection order of its direction.
double EstimatedRatio(const PlanarPiece& piece, int dir, ProjectionOrder proj,
                      const Candidate& wall) {
  auto key = [&](uint32_t v) {
    return kDirX[dir] * piece.x(v) + kDirY[dir] * piece.y(v);
  };
  std::vector<int64_t> keys;
  for (uint32_t v : wall.sep) {
    keys.push_back(key(v));
  }
  std::nth_element(keys.begin(), keys.begin() + keys.size() / 2, keys.end());
  const int64_t median = keys[keys.size() / 2];
  const size_t pos =
      std::lower_bound(proj.begin(), proj.end(), median,
                       [&](uint32_t v, int64_t x) { return key(v) < x; }) -
      proj.begin();
  return SeparatorRatio(
      wall.k, static_cast<double>(
                  std::min(pos, static_cast<size_t>(piece.num_real) - pos)));
}

// Lazy validation. The walls are visited by increasing estimated ratio. At
// most tunnel_validate_top are validated, and never one that could not beat
// the best ratio so far even if perfectly balanced; the others fail as
// kFailSkipped. A valid wall whose smaller side is below tunnel_min_balance of
// the piece fails as kFailBalance and does not count towards the limit.
void ValidateWalls(const PlanarPiece& piece, const std::vector<int>& job_dir,
                   const std::vector<ProjectionOrder>& orders,
                   std::vector<Candidate>& walls) {
  const size_t num_jobs = walls.size();
  std::vector<size_t> ranked;
  std::vector<double> estimate(num_jobs, kNoRatio);
  for (size_t i = 0; i < num_jobs; i++) {
    if (walls[i].fail != kFailNone) {
      continue;
    }
    ranked.push_back(i);
    estimate[i] =
        EstimatedRatio(piece, job_dir[i], orders[job_dir[i]], walls[i]);
  }
  std::sort(ranked.begin(), ranked.end(),
            [&](size_t a, size_t b) { return estimate[a] < estimate[b]; });
  WallBase base;
  if (!ranked.empty()) {
    std::vector<const Candidate*> to_validate;
    for (size_t i : ranked) {
      to_validate.push_back(&walls[i]);
    }
    BuildWallBase(piece, to_validate, base);
  }
  double best_ratio = kNoRatio;
  int num_validated = 0;
  for (size_t i : ranked) {
    Candidate& cand = walls[i];
    if (SeparatorRatio(cand.k, piece.weight / 2.0) >= best_ratio ||
        num_validated >= g_params.tunnel_validate_top) {
      cand.fail = kFailSkipped;
      continue;
    }
    num_validated++;
    if (cand.cuts_terminal) {
      // A cut terminal vertex may split its terminal, so one representative
      // per terminal is not enough: run the full check.
      ValidateCandidate(piece, cand);
    } else {
      ValidateWall(piece, base, cand);
    }
    if (cand.ok &&
        std::min(cand.side_a, cand.side_b) <
            g_params.tunnel_min_balance *
                (static_cast<double>(cand.side_a) + cand.side_b + cand.k)) {
      cand.ok = false;
      cand.fail = kFailBalance;
      num_validated--;
    }
    if (cand.ok) {
      best_ratio = std::min(best_ratio, cand.ratio);
    }
  }
}

// If no wall is valid and balanced, accepts the unbalanced wall with the best
// ratio (ties: the first) despite the balance floor.
void AcceptUnbalanced(std::vector<Candidate>& walls) {
  for (const Candidate& wall : walls) {
    if (wall.ok) {
      return;
    }
  }
  Candidate* best = nullptr;
  for (Candidate& wall : walls) {
    if (wall.fail == kFailBalance && (!best || wall.ratio < best->ratio)) {
      best = &wall;
    }
  }
  if (!best) {
    return;
  }
  best->ok = true;
  best->fail = kFailNone;
  g_no_fallback_stats.unbalanced++;
}

}  // namespace

std::vector<Candidate> TunnelCandidates(
    const PlanarPiece& piece, const std::vector<int>& job_dir,
    const std::vector<double>& job_alpha,
    const std::vector<ProjectionOrder>& orders, bool allow_all, bool seq_path) {
  const double graph_start = Now();
  g_tunnel_pieces++;
  const size_t num_jobs = job_dir.size();
  const LiftGraph lift = BuildLiftGraph(piece);
  std::vector<std::vector<size_t>> jobs_of_dir(orders.size());
  for (size_t i = 0; i < num_jobs; i++) {
    jobs_of_dir[job_dir[i]].push_back(i);
  }
  const parlay::sequence<uint8_t> base_labels = BaseLabels(piece, allow_all);
  std::vector<TieOrder> tie_order;  // per direction
  const std::vector<uint32_t> slab_sizes =
      JobSlabSizes(piece, job_alpha, orders, jobs_of_dir, tie_order);
  TunnelTimes times;
  times.prep = Now() - graph_start;
  if (g_params.profile) {
    g_tunnel_graph_us += static_cast<uint64_t>(times.prep * 1e6);
  }

  const double terminal_start = Now();
  std::vector<SharedTerminals> terminals =
      FindSharedTerminals(piece, orders, jobs_of_dir, slab_sizes, seq_path);
  const double terminal_time = Now() - terminal_start;
  times.prep += terminal_time;
  if (g_params.profile) {
    g_tunnel_terminal_us += static_cast<uint64_t>(terminal_time * 1e6);
  }

  std::vector<Candidate> walls =
      RunJobs(piece, lift, job_dir, orders, slab_sizes, base_labels, terminals,
              allow_all, tie_order, times);

  const double validate_start = Now();
  ValidateWalls(piece, job_dir, orders, walls);
  if (!g_params.if_fallback) {
    AcceptUnbalanced(walls);
  }
  std::vector<Candidate> valid;
  for (Candidate& wall : walls) {
    if (wall.ok) {
      valid.push_back(std::move(wall));
    }
  }
  if (!seq_path) {
    ProfilePhase(piece.num_real, kPhaseTunnelPrep, times.prep);
    ProfilePhase(piece.num_real, kPhaseTunnelBfs, times.bfs);
    ProfilePhase(piece.num_real, kPhaseTunnelPost, times.post);
    ProfilePhase(piece.num_real, kPhaseTunnelValidate, Now() - validate_start);
  } else {
    ProfileSeq(kSeqTunnelPrep, times.prep);
    ProfileSeq(kSeqTunnelBfs, times.bfs + times.post);
    ProfileSeq(kSeqTunnelValidate, Now() - validate_start);
  }
  return valid;
}

}  // namespace planarcutter
