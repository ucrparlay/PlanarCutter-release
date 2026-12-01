// Creates the tasks of the recursion and planarizes them.
//
// BuildPlanarPiece / BuildPlanarPieceSeq turn a task into a plane graph: the
// segments and half-edges, the rotation of every real and crossing vertex, the
// next-half-edge map, the faces, the outer face and the adjacency lists.
//
// MakeChildrenPar / MakeChildrenSeq split a task along a separator into one
// child per component. Edges, rotations and crossings are restricted to the
// child and renumbered, and the projection orders are inherited. All
// renumberings are monotone: the elements of a child keep the relative order
// they had in the parent, which is what lets sorted lists and, on the parallel
// path, whole unchanged faces be handed down without recomputing them.
//
// TopLevelTasks creates the root tasks from the global graph.
#include "src/separator/piece.h"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>

#include "src/graph/embedding.h"
#include "src/nd/nd.h"
#include "src/util/params.h"
#include "src/util/profile.h"

namespace planarcutter {

uint64_t TaskWeight(Task& task, bool parallel) {
  if (task.weight) {
    return task.weight;
  }
  const parlay::sequence<uint32_t>& gid = task.gid;
  if (g_vertex_weight.empty()) {
    task.weight = gid.size();
  } else if (parallel) {
    task.weight =
        parlay::reduce(parlay::delayed_seq<uint64_t>(gid.size(), [&](size_t i) {
          return static_cast<uint64_t>(g_vertex_weight[gid[i]]);
        }));
  } else {
    for (uint32_t g : gid) {
      task.weight += g_vertex_weight[g];
    }
  }
  return task.weight;
}

namespace {

// Offsets of consecutive blocks of the sizes size(0), ..., size(n - 1): n + 1
// entries, starting with 0.
template <class F>
parlay::sequence<uint32_t> BlockOffsets(uint32_t n, F&& size) {
  auto [prefix, total] = parlay::scan(parlay::tabulate(n, size));
  parlay::sequence<uint32_t> offsets(n + 1);
  parlay::parallel_for(0, n, [&](size_t i) { offsets[i] = prefix[i]; });
  offsets[n] = total;
  return offsets;
}

// The local vertices sorted by their projection on direction dir, ties by local
// id.
parlay::sequence<uint32_t> SortByProjection(
    const Point* coords, const parlay::sequence<uint32_t>& gid, int dir) {
  auto key = parlay::tabulate(gid.size(), [&](uint32_t v) {
    return kDirX[dir] * coords[gid[v]].x + kDirY[dir] * coords[gid[v]].y;
  });
  int64_t min_key = parlay::reduce(key, parlay::minm<int64_t>());
  auto keyed = parlay::tabulate(gid.size(), [&](uint32_t v) {
    return std::pair<uint64_t, uint32_t>(
        static_cast<uint64_t>(key[v] - min_key), v);
  });
  auto sorted = parlay::stable_integer_sort(
      keyed, [](const std::pair<uint64_t, uint32_t>& p) { return p.first; });
  return parlay::map(
      sorted, [](const std::pair<uint64_t, uint32_t>& p) { return p.second; });
}

// Outer face.

// The direction in which half-edge h leaves the real vertex v: towards the
// other endpoint of its edge or, for a chain edge of the contracted graph,
// towards the first point of its polyline.
Point OutgoingDirection(const PlanarPiece& piece, uint32_t v, uint32_t h) {
  const uint32_t e = piece.seg_edge[h >> 1];
  const bool at_u = piece.edge_u[e] == v;
  if (g_polylines.enabled && piece.edge_gid[e] >= g_polylines.num_core_edges) {
    const uint32_t chain = piece.edge_gid[e] - g_polylines.num_core_edges;
    const Point q =
        at_u ? g_polylines.poly_u[chain] : g_polylines.poly_v[chain];
    return Point{q.x - piece.x(v), q.y - piece.y(v)};
  }
  const uint32_t other = at_u ? piece.edge_v[e] : piece.edge_u[e];
  return Point{piece.x(other) - piece.x(v), piece.y(other) - piece.y(v)};
}

// Returns the outer half-edge: of the half-edges leaving the leftmost vertex
// (smallest (x, y)), the one with the most counter-clockwise direction. The
// outer face lies left of it.
//
// This works because the leftmost vertex is the leftmost point of the whole
// drawing of the piece: crossing points lie inside segments, and the
// contraction never lets a polyline point of a chain edge lie left of both its
// ends. All half-edges therefore leave it into the same half-plane, where the
// cross product orders their directions.
uint32_t OuterHalfEdge(const PlanarPiece& piece, uint32_t leftmost) {
  uint32_t best = piece.rot[piece.rot_first[leftmost]];
  Point best_dir = OutgoingDirection(piece, leftmost, best);
  for (uint32_t i = piece.rot_first[leftmost] + 1;
       i < piece.rot_first[leftmost + 1]; i++) {
    uint32_t h = piece.rot[i];
    Point dir = OutgoingDirection(piece, leftmost, h);
    if (Cross(best_dir.x, best_dir.y, dir.x, dir.y) > 0) {
      best = h;
      best_dir = dir;
    }
  }
  return best;
}

// Planarization: the per-element steps shared by BuildPlanarPiece (parallel
// loops) and BuildPlanarPieceSeq (sequential loops).

// Fills the segments of edge e, which run from edge_u[e] through its crossings
// to edge_v[e]: seg_edge and the heads of both half-edges. Also records for
// every crossing c on e its index along e, in cross_rank[2c] if e is the first
// edge of c and in cross_rank[2c + 1] otherwise.
inline void FillEdgeSegments(PlanarPiece& piece, const Task& task, uint32_t e,
                             uint32_t* cross_rank) {
  uint32_t s = piece.seg_first[e], from = piece.edge_u[e];
  for (uint32_t i = task.cross_first[e], k = 0; i < task.cross_first[e + 1];
       i++, k++, s++) {
    const uint32_t c = task.cross_list[i], to = piece.num_real + c;
    piece.seg_edge[s] = e;
    piece.head[2 * s] = to;
    piece.head[2 * s + 1] = from;
    cross_rank[2 * c + (task.cross_e1[c] == e ? 0 : 1)] = k;
    from = to;
  }
  piece.seg_edge[s] = e;
  piece.head[2 * s] = piece.edge_v[e];
  piece.head[2 * s + 1] = from;
}

// Writes the rotation of vertex v at rot[rot_first[v] ..] and sets rot_pos[h]
// to the position of every half-edge h in rot. A real vertex gets the
// half-edges leaving it along its edges, in the task's counter-clockwise order.
// A crossing gets the four half-edges leaving the crossing point,
// counter-clockwise starting with the direction of its first edge.
inline void FillRotation(PlanarPiece& piece, const Task& task, uint32_t v,
                         const uint32_t* cross_rank, uint32_t* rot_pos) {
  uint32_t p = piece.rot_first[v];
  if (v < piece.num_real) {
    for (uint32_t i = task.rot_first[v]; i < task.rot_first[v + 1]; i++, p++) {
      const uint32_t e = task.rot[i];
      // Forward along the first segment, or backward along the last one.
      const uint32_t h = (piece.edge_u[e] == v)
                             ? 2 * piece.seg_first[e]
                             : 2 * (piece.seg_first[e + 1] - 1) + 1;
      piece.rot[p] = h;
      rot_pos[h] = p;
    }
    return;
  }
  // Segment s of an edge ends at the crossing and segment s + 1 starts there,
  // so the half-edges leaving the crossing along that edge are 2 (s + 1)
  // (forward) and 2 s + 1 (backward).
  const uint32_t c = v - piece.num_real,
                 s1 = piece.seg_first[task.cross_e1[c]] + cross_rank[2 * c],
                 s2 = piece.seg_first[task.cross_e2[c]] + cross_rank[2 * c + 1];
  const uint32_t forward1 = 2 * (s1 + 1), backward1 = 2 * s1 + 1,
                 forward2 = 2 * (s2 + 1), backward2 = 2 * s2 + 1;
  const bool ccw = task.cross_ccw[c];
  const uint32_t around[4] = {forward1, ccw ? forward2 : backward2, backward1,
                              ccw ? backward2 : forward2};
  for (int i = 0; i < 4; i++) {
    piece.rot[p + i] = around[i];
    rot_pos[around[i]] = p + i;
  }
}

// Returns next[h]: the half-edge leaving head[h] just before the twin of h in
// the counter-clockwise rotation, that is, the next one clockwise.
inline uint32_t NextHalfEdge(const PlanarPiece& piece, const uint32_t* rot_pos,
                             uint32_t h) {
  const uint32_t first = piece.rot_first[piece.head[h]],
                 degree = piece.rot_first[piece.head[h] + 1] - first,
                 i = rot_pos[h ^ 1] - first;
  return piece.rot[first + (i + degree - 1) % degree];
}

// Moves the vertices and edges out of the task and sets the vertex and edge
// counts.
void TakeTask(PlanarPiece& piece, Task& task) {
  piece.gid = std::move(task.gid);
  piece.edge_u = std::move(task.edge_u);
  piece.edge_v = std::move(task.edge_v);
  piece.edge_gid = std::move(task.edge_gid);
  piece.coords = g_graph.coords.data();
  piece.non_core = g_non_core.begin();
  piece.num_real = piece.gid.size();
  piece.num_edges = piece.edge_gid.size();
  piece.num_crossings = task.cross_e1.size();
  piece.num_vertices = piece.num_real + piece.num_crossings;
}

// Computes the faces as the cycles of next with a parallel union-find. The root
// of a set is its smallest half-edge, so the faces come out numbered in order
// of their smallest half-edge, each list increasing.
void FacesFull(PlanarPiece& piece) {
  UnionFind uf(piece.num_half_edges);
  parlay::parallel_for(0, piece.num_half_edges,
                       [&](size_t h) { uf.Unite(h, piece.next[h]); });
  parlay::sequence<uint32_t> face_size;
  piece.num_faces =
      LabelComponents(uf, piece.num_half_edges, nullptr, piece.face, face_size);
  piece.face_half_edges = parlay::stable_integer_sort(
      parlay::tabulate(piece.num_half_edges, [](uint32_t h) { return h; }),
      [&](uint32_t h) { return piece.face[h]; });
  piece.face_first =
      BlockOffsets(piece.num_faces, [&](uint32_t f) { return face_size[f]; });
}

// Computes the faces from the ones the task inherited (see Task): only the
// half-edges of the changed faces go through a union-find. The result is the
// same as that of FacesFull.
void FacesInherited(PlanarPiece& piece, const Task& task) {
  const uint32_t num_half_edges = piece.num_half_edges;
  const uint32_t* inherited_root = task.inherited_face_root.begin();
  const uint32_t* inherited_rank = task.inherited_face_rank.begin();
  // The half-edges of the changed faces, in increasing order, and the index of
  // each of them in that list.
  auto changed =
      parlay::filter(parlay::iota<uint32_t>(num_half_edges),
                     [&](uint32_t h) { return inherited_root[h] == kNone; });
  const uint32_t num_changed = changed.size();
  parlay::sequence<uint32_t> changed_idx =
      parlay::sequence<uint32_t>::uninitialized(num_half_edges);
  parlay::parallel_for(0, num_changed,
                       [&](size_t i) { changed_idx[changed[i]] = i; });
  UnionFind uf(num_changed);
  parlay::parallel_for(0, num_changed, [&](size_t i) {
    uf.Unite(i, changed_idx[piece.next[changed[i]]]);
  });
  auto changed_root = parlay::tabulate(
      num_changed, [&](uint32_t i) { return changed[uf.Find(i)]; });
  auto root_of = [&](uint32_t h) {
    return inherited_root[h] != kNone ? inherited_root[h]
                                      : changed_root[changed_idx[h]];
  };
  // Number the faces by their roots.
  auto is_root = parlay::tabulate(num_half_edges, [&](uint32_t h) {
    return static_cast<uint32_t>(root_of(h) == h);
  });
  auto [face_id, num_faces] = parlay::scan(is_root);
  piece.num_faces = num_faces;
  piece.face = parlay::tabulate(
      num_half_edges, [&](uint32_t h) { return face_id[root_of(h)]; });
  // Group the half-edges of the changed faces by root; within a group they stay
  // in increasing order. group_size is set only at the roots.
  auto by_root =
      parlay::stable_integer_sort(parlay::iota<uint32_t>(num_changed),
                                  [&](uint32_t i) { return changed_root[i]; });
  auto group_start =
      parlay::filter(parlay::iota<uint32_t>(num_changed), [&](uint32_t j) {
        return j == 0 ||
               changed_root[by_root[j]] != changed_root[by_root[j - 1]];
      });
  auto group_end = [&](size_t k) {
    return k + 1 < group_start.size() ? group_start[k + 1] : num_changed;
  };
  parlay::sequence<uint32_t> group_size =
      parlay::sequence<uint32_t>::uninitialized(num_changed);
  parlay::parallel_for(0, group_start.size(), [&](size_t k) {
    uint32_t begin = group_start[k], end = group_end(k);
    group_size[changed_idx[changed_root[by_root[begin]]]] = end - begin;
  });
  parlay::sequence<uint32_t> face_size(num_faces);
  parlay::parallel_for(0, num_half_edges, [&](size_t h) {
    if (is_root[h]) {
      face_size[face_id[h]] = inherited_root[h] != kNone
                                  ? inherited_rank[h]
                                  : group_size[changed_idx[h]];
    }
  });
  piece.face_first =
      BlockOffsets(num_faces, [&](uint32_t f) { return face_size[f]; });
  // Face lists: an inherited half-edge goes to its rank (the root to position
  // 0), a changed face gets its group.
  piece.face_half_edges = parlay::sequence<uint32_t>(num_half_edges);
  parlay::parallel_for(0, num_half_edges, [&](size_t h) {
    if (inherited_root[h] != kNone) {
      piece.face_half_edges[piece.face_first[piece.face[h]] +
                            (inherited_root[h] == h ? 0 : inherited_rank[h])] =
          h;
    }
  });
  parlay::parallel_for(0, group_start.size(), [&](size_t k) {
    uint32_t begin = group_start[k], end = group_end(k),
             base = piece.face_first[piece.face[changed[by_root[begin]]]];
    for (uint32_t j = begin; j < end; j++) {
      piece.face_half_edges[base + (j - begin)] = changed[by_root[j]];
    }
  });
}

// Finds the outer face, rewrites its face list in walk order from the outer
// half-edge, and marks the real vertices on it.
void FindOuterFacePar(PlanarPiece& piece) {
  uint32_t leftmost = parlay::reduce(
      parlay::tabulate(piece.num_real, [](uint32_t i) { return i; }),
      parlay::binary_op(
          [&](uint32_t a, uint32_t b) {
            return (piece.x(a) != piece.x(b) ? piece.x(a) < piece.x(b)
                                             : piece.y(a) < piece.y(b))
                       ? a
                       : b;
          },
          uint32_t{0}));
  const uint32_t outer = OuterHalfEdge(piece, leftmost);
  piece.outer_face = piece.face[outer];
  uint32_t pos = piece.face_first[piece.outer_face], h = outer;
  do {
    piece.face_half_edges[pos++] = h;
    h = piece.next[h];
  } while (h != outer);
  if (pos != piece.face_first[piece.outer_face + 1]) {
    fprintf(stderr, "outer walk length mismatch\n");
    exit(1);
  }
  piece.on_outer = parlay::sequence<uint8_t>(piece.num_real, 0);
  parlay::parallel_for(piece.face_first[piece.outer_face],
                       piece.face_first[piece.outer_face + 1], [&](size_t i) {
                         uint32_t v = piece.Tail(piece.face_half_edges[i]);
                         if (v < piece.num_real) {
                           piece.on_outer[v] = 1;
                         }
                       });
}

}  // namespace

void BuildPlanarPiece(PlanarPiece& piece, Task& task) {
  // With -profile, the time of every phase is recorded.
  const uint32_t num_task_vertices = task.gid.size();
  double phase_start = ProfileNow();
  auto end_phase = [&](int phase) {
    if (g_params.profile) {
      double now = Now();
      ProfileBuild(num_task_vertices, phase, now - phase_start);
      phase_start = now;
    }
  };
  // The weight is computed from gid, so before TakeTask moves gid away.
  const uint64_t weight = TaskWeight(task, true);
  TakeTask(piece, task);
  piece.weight = weight;
  // Segments: an edge with k crossings is cut into k + 1 segments.
  piece.seg_first = BlockOffsets(piece.num_edges, [&](uint32_t e) {
    return task.cross_first[e + 1] - task.cross_first[e] + 1;
  });
  piece.num_segments = piece.seg_first[piece.num_edges];
  piece.num_half_edges = 2 * piece.num_segments;
  piece.seg_edge = parlay::sequence<uint32_t>(piece.num_segments);
  piece.head = parlay::sequence<uint32_t>(piece.num_half_edges);
  parlay::sequence<uint32_t> cross_rank(2 * piece.num_crossings);
  parlay::parallel_for(0, piece.num_edges, [&](size_t e) {
    FillEdgeSegments(piece, task, e, cross_rank.begin());
  });
  end_phase(kBuildSegments);
  // Rotations: a real vertex keeps its degree, a crossing has degree 4.
  piece.rot_first = BlockOffsets(piece.num_vertices, [&](uint32_t v) {
    return v < piece.num_real ? task.rot_first[v + 1] - task.rot_first[v] : 4u;
  });
  piece.rot = parlay::sequence<uint32_t>(piece.rot_first[piece.num_vertices]);
  parlay::sequence<uint32_t> rot_pos(piece.num_half_edges);
  parlay::parallel_for(0, piece.num_vertices, [&](size_t v) {
    FillRotation(piece, task, v, cross_rank.begin(), rot_pos.begin());
  });
  end_phase(kBuildRotation);
  piece.next = parlay::sequence<uint32_t>(piece.num_half_edges);
  parlay::parallel_for(0, piece.num_half_edges, [&](size_t h) {
    piece.next[h] = NextHalfEdge(piece, rot_pos.begin(), h);
  });
  end_phase(kBuildNext);
  if (task.inherited_face_root.size() == piece.num_half_edges) {
    FacesInherited(piece, task);
  } else {
    FacesFull(piece);
  }
  task.inherited_face_root = parlay::sequence<uint32_t>();
  task.inherited_face_rank = parlay::sequence<uint32_t>();
  end_phase(kBuildFaces);
  FindOuterFacePar(piece);
  end_phase(kBuildOuter);
  // Adjacency of the real vertices: the other endpoints of their edges in
  // rotation order. A real vertex has the same rot_first in the piece as in the
  // task.
  piece.adj = parlay::sequence<uint32_t>(piece.rot_first[piece.num_real]);
  parlay::parallel_for(0, piece.num_real, [&](size_t v) {
    for (uint32_t i = task.rot_first[v]; i < task.rot_first[v + 1]; i++) {
      uint32_t e = task.rot[i];
      piece.adj[i] = piece.edge_u[e] == v ? piece.edge_v[e] : piece.edge_u[e];
    }
  });
  end_phase(kBuildAdjacency);
}

// The same steps as BuildPlanarPiece with sequential loops; the faces are found
// by walking them one after the other.
void BuildPlanarPieceSeq(PlanarPiece& piece, Task& task) {
  const uint64_t weight = TaskWeight(task, false);  // before gid is moved
  TakeTask(piece, task);
  piece.weight = weight;
  piece.seg_first = parlay::sequence<uint32_t>(piece.num_edges + 1);
  piece.seg_first[0] = 0;
  for (uint32_t e = 0; e < piece.num_edges; e++) {
    piece.seg_first[e + 1] = piece.seg_first[e] +
                             (task.cross_first[e + 1] - task.cross_first[e]) +
                             1;
  }
  piece.num_segments = piece.seg_first[piece.num_edges];
  piece.num_half_edges = 2 * piece.num_segments;
  piece.seg_edge = parlay::sequence<uint32_t>(piece.num_segments);
  piece.head = parlay::sequence<uint32_t>(piece.num_half_edges);
  parlay::sequence<uint32_t> cross_rank(2 * piece.num_crossings);
  for (uint32_t e = 0; e < piece.num_edges; e++) {
    FillEdgeSegments(piece, task, e, cross_rank.begin());
  }
  piece.rot_first = parlay::sequence<uint32_t>(piece.num_vertices + 1);
  piece.rot_first[0] = 0;
  for (uint32_t v = 0; v < piece.num_vertices; v++) {
    piece.rot_first[v + 1] =
        piece.rot_first[v] +
        (v < piece.num_real ? task.rot_first[v + 1] - task.rot_first[v] : 4u);
  }
  piece.rot = parlay::sequence<uint32_t>(piece.rot_first[piece.num_vertices]);
  parlay::sequence<uint32_t> rot_pos(piece.num_half_edges);
  for (uint32_t v = 0; v < piece.num_vertices; v++) {
    FillRotation(piece, task, v, cross_rank.begin(), rot_pos.begin());
  }
  piece.next = parlay::sequence<uint32_t>(piece.num_half_edges);
  for (uint32_t h = 0; h < piece.num_half_edges; h++) {
    piece.next[h] = NextHalfEdge(piece, rot_pos.begin(), h);
  }
  // Faces in order of their smallest half-edge, each walked from it.
  piece.face = parlay::sequence<uint32_t>(piece.num_half_edges, kNone);
  piece.face_half_edges = parlay::sequence<uint32_t>(piece.num_half_edges);
  piece.face_first = parlay::sequence<uint32_t>();
  uint32_t pos = 0;
  piece.num_faces = 0;
  for (uint32_t start = 0; start < piece.num_half_edges; start++) {
    if (piece.face[start] != kNone) {
      continue;
    }
    piece.face_first.push_back(pos);
    uint32_t h = start;
    do {
      piece.face[h] = piece.num_faces;
      piece.face_half_edges[pos++] = h;
      h = piece.next[h];
    } while (h != start);
    piece.num_faces++;
  }
  piece.face_first.push_back(pos);
  uint32_t leftmost = 0;
  for (uint32_t v = 1; v < piece.num_real; v++) {
    if (piece.x(v) != piece.x(leftmost) ? piece.x(v) < piece.x(leftmost)
                                        : piece.y(v) < piece.y(leftmost)) {
      leftmost = v;
    }
  }
  piece.outer_face = piece.face[OuterHalfEdge(piece, leftmost)];
  piece.on_outer = parlay::sequence<uint8_t>(piece.num_real, 0);
  for (uint32_t i = piece.face_first[piece.outer_face];
       i < piece.face_first[piece.outer_face + 1]; i++) {
    uint32_t v = piece.Tail(piece.face_half_edges[i]);
    if (v < piece.num_real) {
      piece.on_outer[v] = 1;
    }
  }
  // Adjacency of the real vertices in edge order. A real vertex has as many
  // neighbours as rotation entries, so rot_first gives the offsets.
  piece.adj = parlay::sequence<uint32_t>(piece.rot_first[piece.num_real]);
  parlay::sequence<uint32_t> cursor(piece.rot_first.begin(),
                                    piece.rot_first.begin() + piece.num_real);
  for (uint32_t e = 0; e < piece.num_edges; e++) {
    piece.adj[cursor[piece.edge_u[e]]++] = piece.edge_v[e];
    piece.adj[cursor[piece.edge_v[e]]++] = piece.edge_u[e];
  }
}

// Children, parallel version.

namespace {

// How the parent's edges and crossings go to the children. An edge is kept if
// both its ends lie in the same component, a crossing if both its edges are
// kept in the same component. The kept edges (crossings) of a component get
// consecutive child ids in increasing order of their parent ids.
struct ChildEdges {
  // The parent's edges grouped by component, the dropped ones last, in
  // increasing order within a group.
  parlay::sequence<uint32_t> edge_order;
  // Offsets of the groups in edge_order (num_comps + 2 entries).
  parlay::sequence<uint32_t> edge_start;
  // Per parent edge: its id in the child, kNone if it is dropped.
  parlay::sequence<uint32_t> new_edge;
  // The same for the crossings.
  parlay::sequence<uint32_t> cross_order, cross_start, new_cross;
};

// Distributes the edges and crossings of the task to its children. comp[v] is
// the component of vertex v, kNone for a separator vertex.
ChildEdges DistributeEdges(const Task& task,
                           const parlay::sequence<uint32_t>& comp,
                           uint32_t num_comps) {
  const size_t m = task.edge_u.size(), num_crossings = task.cross_e1.size();
  ChildEdges result;
  // Edges, keyed by their component; the dropped ones get the key num_comps.
  auto edge_kept = parlay::tabulate(m, [&](size_t e) {
    uint32_t u = task.edge_u[e], v = task.edge_v[e];
    return static_cast<uint32_t>(comp[u] != kNone && comp[u] == comp[v]);
  });
  auto edge_key = parlay::tabulate(m, [&](size_t e) {
    return edge_kept[e] ? comp[task.edge_u[e]] : num_comps;
  });
  result.edge_order = parlay::stable_integer_sort(
      parlay::tabulate(m, [](uint32_t e) { return e; }),
      [&](uint32_t e) { return edge_key[e]; });
  parlay::sequence<uint32_t> edge_hist =
      m ? parlay::histogram_by_index(edge_key, num_comps + 1)
        : parlay::sequence<uint32_t>(num_comps + 1, 0);
  result.edge_start = parlay::sequence<uint32_t>(num_comps + 2, 0);
  for (uint32_t c = 0; c <= num_comps; c++) {
    result.edge_start[c + 1] = result.edge_start[c] + edge_hist[c];
  }
  result.new_edge = parlay::sequence<uint32_t>(m, kNone);
  parlay::parallel_for(0, m, [&](size_t i) {
    uint32_t e = result.edge_order[i];
    if (edge_kept[e]) {
      result.new_edge[e] = i - result.edge_start[comp[task.edge_u[e]]];
    }
  });
  // Crossings, the same way.
  auto cross_kept = parlay::tabulate(num_crossings, [&](size_t x) {
    uint32_t e1 = task.cross_e1[x], e2 = task.cross_e2[x];
    return static_cast<uint32_t>(
        result.new_edge[e1] != kNone && result.new_edge[e2] != kNone &&
        comp[task.edge_u[e1]] == comp[task.edge_u[e2]]);
  });
  auto cross_key = parlay::tabulate(num_crossings, [&](size_t x) {
    return cross_kept[x] ? comp[task.edge_u[task.cross_e1[x]]] : num_comps;
  });
  result.new_cross = parlay::sequence<uint32_t>(num_crossings, kNone);
  result.cross_start = parlay::sequence<uint32_t>(num_comps + 2, 0);
  if (num_crossings) {
    result.cross_order = parlay::stable_integer_sort(
        parlay::tabulate(num_crossings, [](uint32_t x) { return x; }),
        [&](uint32_t x) { return cross_key[x]; });
    auto cross_hist = parlay::histogram_by_index(cross_key, num_comps + 1);
    for (uint32_t c = 0; c <= num_comps; c++) {
      result.cross_start[c + 1] = result.cross_start[c] + cross_hist[c];
    }
    parlay::parallel_for(0, num_crossings, [&](size_t i) {
      uint32_t x = result.cross_order[i];
      if (cross_kept[x]) {
        result.new_cross[x] =
            i - result.cross_start[comp[task.edge_u[task.cross_e1[x]]]];
      }
    });
  }
  return result;
}

// Fills the vertices, edges, rotations and crossings of every child, one
// parallel task per child.
void FillChildren(const Task& task, const parlay::sequence<uint32_t>& comp,
                  uint32_t num_comps,
                  const parlay::sequence<uint32_t>& comp_size,
                  const parlay::sequence<uint32_t>& vstart,
                  const parlay::sequence<uint32_t>& new_id,
                  const parlay::sequence<uint32_t>& by_pos,
                  const parlay::sequence<uint8_t>& attached, uint32_t* out,
                  const ChildEdges& child_edges, std::vector<Task>& children) {
  const uint32_t n = task.num_vertices();
  const size_t m = task.edge_u.size();
  const parlay::sequence<uint32_t>& new_edge = child_edges.new_edge;
  const parlay::sequence<uint32_t>& new_cross = child_edges.new_cross;
  // Per parent vertex: the number of its kept edges. Per parent edge: the
  // number of its kept crossings.
  auto kept_degree = parlay::tabulate(n, [&](uint32_t v) {
    uint32_t count = 0;
    if (comp[v] != kNone) {
      for (uint32_t r = task.rot_first[v]; r < task.rot_first[v + 1]; r++) {
        if (new_edge[task.rot[r]] != kNone) {
          count++;
        }
      }
    }
    return count;
  });
  auto kept_crossings = parlay::tabulate(m, [&](size_t e) {
    uint32_t count = 0;
    if (new_edge[e] != kNone) {
      for (uint32_t i = task.cross_first[e]; i < task.cross_first[e + 1]; i++) {
        if (new_cross[task.cross_list[i]] != kNone) {
          count++;
        }
      }
    }
    return count;
  });
  parlay::parallel_for(
      0, num_comps,
      [&](size_t c) {
        Task& child = children[c];
        const uint32_t child_n = comp_size[c],
                       child_m = child_edges.edge_start[c + 1] -
                                 child_edges.edge_start[c],
                       child_x = child_edges.cross_start[c + 1] -
                                 child_edges.cross_start[c],
                       first = vstart[c];
        // The parent ids of the child's edges and crossings, in child id order.
        const uint32_t* edges =
            child_edges.edge_order.begin() + child_edges.edge_start[c];
        const uint32_t* crossings =
            child_edges.cross_order.begin() + child_edges.cross_start[c];
        child.depth = task.depth + 1;
        child.order_out = out + vstart[c];
        child.gid = parlay::sequence<uint32_t>(child_n);
        child.attached = parlay::sequence<uint8_t>(child_n);
        parlay::parallel_for(0, child_n, [&](size_t i) {
          uint32_t v = by_pos[first + i];
          child.gid[i] = task.gid[v];
          child.attached[i] = attached[v];
        });
        child.rot_first = BlockOffsets(child_n, [&](uint32_t i) {
          return kept_degree[by_pos[first + i]];
        });
        child.rot = parlay::sequence<uint32_t>(child.rot_first[child_n]);
        parlay::parallel_for(0, child_n, [&](size_t i) {
          uint32_t v = by_pos[first + i], p = child.rot_first[i];
          for (uint32_t r = task.rot_first[v]; r < task.rot_first[v + 1]; r++) {
            uint32_t e = new_edge[task.rot[r]];
            if (e != kNone) {
              child.rot[p++] = e;
            }
          }
        });
        child.edge_u = parlay::sequence<uint32_t>(child_m);
        child.edge_v = parlay::sequence<uint32_t>(child_m);
        child.edge_gid = parlay::sequence<uint32_t>(child_m);
        parlay::parallel_for(0, child_m, [&](size_t i) {
          uint32_t e = edges[i];
          child.edge_u[i] = new_id[task.edge_u[e]] - first;
          child.edge_v[i] = new_id[task.edge_v[e]] - first;
          child.edge_gid[i] = task.edge_gid[e];
        });
        child.cross_first = BlockOffsets(
            child_m, [&](uint32_t i) { return kept_crossings[edges[i]]; });
        child.cross_list =
            parlay::sequence<uint32_t>(child.cross_first[child_m]);
        parlay::parallel_for(0, child_m, [&](size_t i) {
          uint32_t e = edges[i], p = child.cross_first[i];
          for (uint32_t j = task.cross_first[e]; j < task.cross_first[e + 1];
               j++) {
            uint32_t x = new_cross[task.cross_list[j]];
            if (x != kNone) {
              child.cross_list[p++] = x;
            }
          }
        });
        child.cross_e1 = parlay::sequence<uint32_t>(child_x);
        child.cross_e2 = parlay::sequence<uint32_t>(child_x);
        child.cross_ccw = parlay::sequence<uint8_t>(child_x);
        parlay::parallel_for(0, child_x, [&](size_t i) {
          uint32_t x = crossings[i];
          child.cross_e1[i] = new_edge[task.cross_e1[x]];
          child.cross_e2[i] = new_edge[task.cross_e2[x]];
          child.cross_ccw[i] = task.cross_ccw[x];
        });
      },
      1);
}

// Hands the faces that the split leaves unchanged down to the children that
// will be planarized in parallel (Task::inherited_face_root / _rank).
//
// A face of the parent is unchanged if none of its vertices is touched, where a
// vertex is touched if it is a separator vertex, a vertex that loses an edge,
// or a dropped crossing. Testing the heads of the face's half-edges covers all
// its vertices, and every segment of a dropped edge has a touched end. An
// unchanged face keeps its segments and next pointers and lies in one child.
// Because the parent's face lists are increasing (the outer face, which is not,
// is skipped) and the renumbering is monotone, the child's face list is the
// parent's list mapped element by element.
void InheritFaces(const Task& task, const parlay::sequence<uint32_t>& comp,
                  uint32_t num_comps, const ChildEdges& child_edges,
                  const PlanarPiece& piece, std::vector<Task>& children) {
  const parlay::sequence<uint32_t>& new_edge = child_edges.new_edge;
  const parlay::sequence<uint32_t>& new_cross = child_edges.new_cross;
  // Only the children that take the parallel path use inherited faces.
  std::vector<uint8_t> inherits(num_comps, 0);
  parlay::parallel_for(
      0, num_comps,
      [&](size_t c) { inherits[c] = IsParallelTask(children[c]); }, 1);
  if (std::find(inherits.begin(), inherits.end(), 1) == inherits.end()) {
    return;
  }
  const uint32_t n = task.num_vertices(), num_real = piece.num_real;
  const size_t m = task.edge_u.size(), num_crossings = task.cross_e1.size();
  parlay::sequence<uint8_t> touched(piece.num_vertices);
  parlay::parallel_for(0, n, [&](size_t v) {
    uint8_t is_touched = comp[v] == kNone;
    for (uint32_t r = task.rot_first[v];
         r < task.rot_first[v + 1] && !is_touched; r++) {
      is_touched = new_edge[task.rot[r]] == kNone;
    }
    touched[v] = is_touched;
  });
  parlay::parallel_for(0, num_crossings, [&](size_t x) {
    touched[num_real + x] = new_cross[x] == kNone;
  });
  // Per segment of a kept edge: the number of kept crossings before it on the
  // edge.
  parlay::sequence<uint32_t> kept_before(piece.num_segments);
  parlay::parallel_for(0, m, [&](size_t e) {
    if (new_edge[e] == kNone) {
      return;
    }
    uint32_t count = 0, first_seg = piece.seg_first[e],
             edge_crossings = task.cross_first[e + 1] - task.cross_first[e];
    for (uint32_t k = 0; k <= edge_crossings; k++) {
      kept_before[first_seg + k] = count;
      if (k < edge_crossings &&
          new_cross[task.cross_list[task.cross_first[e] + k]] != kNone) {
        count++;
      }
    }
  });
  parlay::parallel_for(
      0, num_comps,
      [&](size_t c) {
        if (!inherits[c]) {
          return;
        }
        Task& child = children[c];
        // Half-edges of the planarized child: two per segment, and an edge
        // has one segment more than it has crossings.
        uint32_t child_m = child.edge_u.size(),
                 num_half_edges = 2 * (child.cross_first[child_m] + child_m);
        child.inherited_face_root =
            parlay::sequence<uint32_t>(num_half_edges, kNone);
        child.inherited_face_rank = parlay::sequence<uint32_t>(num_half_edges);
      },
      1);
  parlay::parallel_for(0, piece.num_faces, [&](size_t f) {
    if (f == piece.outer_face) {
      return;
    }
    const uint32_t begin = piece.face_first[f], end = piece.face_first[f + 1];
    for (uint32_t i = begin; i < end; i++) {
      if (touched[piece.head[piece.face_half_edges[i]]]) {
        return;
      }
    }
    const uint32_t c =
        comp[task.edge_u[piece.seg_edge[piece.face_half_edges[begin] >> 1]]];
    if (!inherits[c]) {
      return;
    }
    Task& child = children[c];
    // A segment of the child is the first segment of its edge plus the kept
    // crossings before it.
    auto child_half_edge = [&](uint32_t h) {
      uint32_t seg = h >> 1, e = new_edge[piece.seg_edge[seg]];
      return 2 * (child.cross_first[e] + e + kept_before[seg]) + (h & 1);
    };
    const uint32_t root = child_half_edge(piece.face_half_edges[begin]);
    for (uint32_t i = begin; i < end; i++) {
      uint32_t h = child_half_edge(piece.face_half_edges[i]);
      child.inherited_face_root[h] = root;
      child.inherited_face_rank[h] = i == begin ? end - begin : i - begin;
    }
  });
}

// Projection orders: the parent's order restricted to each child. Ties stay
// ordered by id because the renumbering is monotone.
void InheritProjectionOrders(const Task& task,
                             const parlay::sequence<uint32_t>& comp,
                             uint32_t num_comps,
                             const parlay::sequence<uint32_t>& comp_size,
                             const parlay::sequence<uint32_t>& vstart,
                             const parlay::sequence<uint32_t>& new_id,
                             std::vector<Task>& children) {
  for (int d = 0; d < kNumDirs; d++) {
    if (task.proj_order[d].empty()) {
      continue;
    }
    auto sorted = parlay::stable_integer_sort(
        task.proj_order[d],
        [&](uint32_t v) { return comp[v] == kNone ? num_comps : comp[v]; });
    parlay::parallel_for(
        0, num_comps,
        [&](size_t c) {
          uint32_t child_n = comp_size[c], first = vstart[c];
          children[c].proj_order[d] = parlay::tabulate(
              child_n,
              [&](uint32_t i) { return new_id[sorted[first + i]] - first; });
        },
        1);
  }
}

}  // namespace

std::vector<Task> MakeChildrenPar(const Task& task,
                                  const parlay::sequence<uint32_t>& comp,
                                  uint32_t num_comps,
                                  const parlay::sequence<uint32_t>& comp_size,
                                  const parlay::sequence<uint32_t>& vstart,
                                  const parlay::sequence<uint32_t>& new_id,
                                  const parlay::sequence<uint32_t>& by_pos,
                                  const parlay::sequence<uint8_t>& attached,
                                  uint32_t* out, const PlanarPiece& piece) {
  std::vector<Task> children(num_comps);
  const ChildEdges child_edges = DistributeEdges(task, comp, num_comps);
  FillChildren(task, comp, num_comps, comp_size, vstart, new_id, by_pos,
               attached, out, child_edges, children);
  InheritFaces(task, comp, num_comps, child_edges, piece, children);
  InheritProjectionOrders(task, comp, num_comps, comp_size, vstart, new_id,
                          children);
  return children;
}

// Children, sequential version. The helpers below produce exactly what the
// parallel ones do, except that no faces are inherited.

namespace {

// Fills the rotations of the children: per vertex its kept edges, in the
// parent's order.
void FillChildRotationsSeq(const Task& task, const std::vector<uint32_t>& comp,
                           const std::vector<uint32_t>& comp_size,
                           const std::vector<uint32_t>& vstart,
                           const std::vector<uint32_t>& new_id,
                           const std::vector<uint32_t>& new_edge,
                           std::vector<Task>& children) {
  const uint32_t n = task.num_vertices();
  const uint32_t num_comps = children.size();
  for (uint32_t v = 0; v < n; v++) {
    uint32_t c = comp[v];
    if (c == kNone) {
      continue;
    }
    uint32_t i = new_id[v] - vstart[c], count = 0;
    for (uint32_t r = task.rot_first[v]; r < task.rot_first[v + 1]; r++) {
      if (new_edge[task.rot[r]] != kNone) {
        count++;
      }
    }
    children[c].rot_first[i + 1] = count;
  }
  for (uint32_t c = 0; c < num_comps; c++) {
    Task& child = children[c];
    for (uint32_t i = 0; i < comp_size[c]; i++) {
      child.rot_first[i + 1] += child.rot_first[i];
    }
    child.rot = parlay::sequence<uint32_t>(child.rot_first[comp_size[c]]);
  }
  for (uint32_t v = 0; v < n; v++) {
    uint32_t c = comp[v];
    if (c == kNone) {
      continue;
    }
    uint32_t i = new_id[v] - vstart[c];
    Task& child = children[c];
    uint32_t p = child.rot_first[i];
    for (uint32_t r = task.rot_first[v]; r < task.rot_first[v + 1]; r++) {
      uint32_t e = new_edge[task.rot[r]];
      if (e != kNone) {
        child.rot[p++] = e;
      }
    }
  }
}

// Fills the crossing lists of the children's edges: per edge its kept
// crossings, in order along the edge.
void FillChildCrossingListsSeq(const Task& task,
                               const std::vector<uint32_t>& comp,
                               const std::vector<uint32_t>& new_edge,
                               const std::vector<uint32_t>& new_cross,
                               std::vector<Task>& children) {
  const size_t m = task.edge_u.size();
  for (size_t e = 0; e < m; e++) {
    uint32_t child_e = new_edge[e];
    if (child_e == kNone) {
      continue;
    }
    Task& child = children[comp[task.edge_u[e]]];
    uint32_t count = 0;
    for (uint32_t i = task.cross_first[e]; i < task.cross_first[e + 1]; i++) {
      if (new_cross[task.cross_list[i]] != kNone) {
        count++;
      }
    }
    child.cross_first[child_e + 1] = count;
  }
  for (Task& child : children) {
    uint32_t child_m = child.edge_u.size();
    for (uint32_t i = 0; i < child_m; i++) {
      child.cross_first[i + 1] += child.cross_first[i];
    }
    child.cross_list = parlay::sequence<uint32_t>(child.cross_first[child_m]);
  }
  for (size_t e = 0; e < m; e++) {
    uint32_t child_e = new_edge[e];
    if (child_e == kNone) {
      continue;
    }
    Task& child = children[comp[task.edge_u[e]]];
    uint32_t p = child.cross_first[child_e];
    for (uint32_t i = task.cross_first[e]; i < task.cross_first[e + 1]; i++) {
      uint32_t x = new_cross[task.cross_list[i]];
      if (x != kNone) {
        child.cross_list[p++] = x;
      }
    }
  }
}

// Projection orders: the parent's order restricted to each child. The orders of
// directions 4..7 go only to the children that use them, those of weight >=
// large_weight when -wide-dirs > 4.
void InheritProjectionOrdersSeq(const Task& task,
                                const std::vector<uint32_t>& comp,
                                const std::vector<uint32_t>& comp_size,
                                const std::vector<uint32_t>& vstart,
                                const std::vector<uint32_t>& new_id,
                                std::vector<Task>& children) {
  const uint32_t n = task.num_vertices();
  const uint32_t num_comps = children.size();
  std::vector<uint8_t> is_wide(num_comps, 0);
  if (g_params.wide_dirs > 4 && !task.proj_order[4].empty()) {
    // The children's weights are computed here only for this test and are
    // deliberately not stored in Task::weight: on the sequential path it is
    // faster to let the builders make their own pass over gid.
    std::vector<uint64_t> child_weight(num_comps, 0);
    for (uint32_t v = 0; v < n; v++) {
      uint32_t c = comp[v];
      if (c != kNone) {
        child_weight[c] += WeightOf(task.gid[v]);
      }
    }
    for (uint32_t c = 0; c < num_comps; c++) {
      is_wide[c] = child_weight[c] >= g_params.large_weight;
    }
  }
  for (int d = 0; d < kNumDirs; d++) {
    if (task.proj_order[d].empty()) {
      continue;
    }
    bool any = d < 4;
    for (uint32_t c = 0; c < num_comps && !any; c++) {
      any = is_wide[c];
    }
    if (!any) {
      continue;
    }
    for (uint32_t c = 0; c < num_comps; c++) {
      if (d < 4 || is_wide[c]) {
        children[c].proj_order[d] =
            parlay::sequence<uint32_t>::uninitialized(comp_size[c]);
      }
    }
    std::vector<uint32_t> filled(num_comps, 0);
    for (uint32_t i = 0; i < n; i++) {
      uint32_t v = task.proj_order[d][i];
      uint32_t c = comp[v];
      if (c == kNone || (d >= 4 && !is_wide[c])) {
        continue;
      }
      children[c].proj_order[d][filled[c]++] = new_id[v] - vstart[c];
    }
  }
}

}  // namespace

std::vector<Task> MakeChildrenSeq(
    const Task& task, const std::vector<uint32_t>& comp, uint32_t num_comps,
    const std::vector<uint32_t>& comp_size, const std::vector<uint32_t>& vstart,
    const std::vector<uint32_t>& new_id, const std::vector<uint8_t>& attached,
    uint32_t* out) {
  const uint32_t n = task.num_vertices();
  const size_t m = task.edge_u.size(), num_crossings = task.cross_e1.size();
  std::vector<Task> children(num_comps);
  // Child edge ids: the kept edges of a component, numbered in increasing order
  // of their parent ids. edge_start holds the offsets of the components.
  auto edge_kept = [&](size_t e) {
    uint32_t u = task.edge_u[e], v = task.edge_v[e];
    return comp[u] != kNone && comp[u] == comp[v];
  };
  std::vector<uint32_t> new_edge(m, kNone), edge_start(num_comps + 1, 0);
  for (size_t e = 0; e < m; e++) {
    if (edge_kept(e)) {
      edge_start[comp[task.edge_u[e]] + 1]++;
    }
  }
  for (uint32_t c = 0; c < num_comps; c++) {
    edge_start[c + 1] += edge_start[c];
  }
  {
    std::vector<uint32_t> next(edge_start.begin(), edge_start.end() - 1);
    for (size_t e = 0; e < m; e++) {
      if (edge_kept(e)) {
        uint32_t c = comp[task.edge_u[e]];
        new_edge[e] = next[c]++ - edge_start[c];
      }
    }
  }
  // Child crossing ids, the same way.
  auto cross_kept = [&](size_t x) {
    uint32_t e1 = task.cross_e1[x], e2 = task.cross_e2[x];
    return new_edge[e1] != kNone && new_edge[e2] != kNone &&
           comp[task.edge_u[e1]] == comp[task.edge_u[e2]];
  };
  std::vector<uint32_t> new_cross(num_crossings, kNone),
      cross_start(num_comps + 1, 0);
  for (size_t x = 0; x < num_crossings; x++) {
    if (cross_kept(x)) {
      cross_start[comp[task.edge_u[task.cross_e1[x]]] + 1]++;
    }
  }
  for (uint32_t c = 0; c < num_comps; c++) {
    cross_start[c + 1] += cross_start[c];
  }
  {
    std::vector<uint32_t> next(cross_start.begin(), cross_start.end() - 1);
    for (size_t x = 0; x < num_crossings; x++) {
      if (cross_kept(x)) {
        uint32_t c = comp[task.edge_u[task.cross_e1[x]]];
        new_cross[x] = next[c]++ - cross_start[c];
      }
    }
  }
  for (uint32_t c = 0; c < num_comps; c++) {
    Task& child = children[c];
    uint32_t child_n = comp_size[c],
             child_m = edge_start[c + 1] - edge_start[c],
             child_x = cross_start[c + 1] - cross_start[c];
    child.gid = parlay::sequence<uint32_t>(child_n);
    child.attached = parlay::sequence<uint8_t>(child_n);
    child.edge_u = parlay::sequence<uint32_t>(child_m);
    child.edge_v = parlay::sequence<uint32_t>(child_m);
    child.edge_gid = parlay::sequence<uint32_t>(child_m);
    child.cross_first = parlay::sequence<uint32_t>(child_m + 1, 0);
    child.cross_e1 = parlay::sequence<uint32_t>(child_x);
    child.cross_e2 = parlay::sequence<uint32_t>(child_x);
    child.cross_ccw = parlay::sequence<uint8_t>(child_x);
    child.rot_first = parlay::sequence<uint32_t>(child_n + 1, 0);
    child.depth = task.depth + 1;
    child.order_out = out + vstart[c];
  }
  // Vertices, edges and crossings.
  for (uint32_t v = 0; v < n; v++) {
    uint32_t c = comp[v];
    if (c == kNone) {
      continue;
    }
    uint32_t i = new_id[v] - vstart[c];
    Task& child = children[c];
    child.gid[i] = task.gid[v];
    child.attached[i] = attached[v];
  }
  for (size_t e = 0; e < m; e++) {
    uint32_t child_e = new_edge[e];
    if (child_e == kNone) {
      continue;
    }
    uint32_t c = comp[task.edge_u[e]];
    Task& child = children[c];
    child.edge_u[child_e] = new_id[task.edge_u[e]] - vstart[c];
    child.edge_v[child_e] = new_id[task.edge_v[e]] - vstart[c];
    child.edge_gid[child_e] = task.edge_gid[e];
  }
  for (size_t x = 0; x < num_crossings; x++) {
    uint32_t child_x = new_cross[x];
    if (child_x == kNone) {
      continue;
    }
    Task& child = children[comp[task.edge_u[task.cross_e1[x]]]];
    child.cross_e1[child_x] = new_edge[task.cross_e1[x]];
    child.cross_e2[child_x] = new_edge[task.cross_e2[x]];
    child.cross_ccw[child_x] = task.cross_ccw[x];
  }
  FillChildRotationsSeq(task, comp, comp_size, vstart, new_id, new_edge,
                        children);
  FillChildCrossingListsSeq(task, comp, new_edge, new_cross, children);
  InheritProjectionOrdersSeq(task, comp, comp_size, vstart, new_id, children);
  return children;
}

// Root tasks.

namespace {

// Fills the crossings of a root task. `edges` are the global ids of the task's
// edges in local order, comp the component of every global vertex and
// local_edge the local id of every global edge. A crossing belongs to the task
// if both its edges lie in the task's component; it is numbered at its first
// edge, and its local id is recorded in local_crossing.
void FillRootCrossings(Task& root, const uint32_t* edges,
                       const parlay::sequence<uint32_t>& comp,
                       const parlay::sequence<uint32_t>& local_edge,
                       parlay::sequence<uint32_t>& local_crossing) {
  const uint32_t m = root.edge_u.size();
  auto edge_comp = [&](uint32_t e) { return comp[g_graph.edge_u[e]]; };
  auto inside = [&](uint32_t x) {
    return edge_comp(g_graph.crossings[x].e1) ==
           edge_comp(g_graph.crossings[x].e2);
  };
  auto owned_by = [&](uint32_t g, uint32_t x) {
    return g_graph.crossings[x].e1 == g && inside(x);
  };
  // The crossings, numbered in the order of their first edge.
  parlay::sequence<uint32_t> first_owned = BlockOffsets(m, [&](uint32_t i) {
    uint32_t g = edges[i], count = 0;
    for (uint32_t j = g_graph.cross_first[g]; j < g_graph.cross_first[g + 1];
         j++) {
      count += owned_by(g, g_graph.cross_list[j]);
    }
    return count;
  });
  root.cross_e1 = parlay::sequence<uint32_t>(first_owned[m]);
  root.cross_e2 = parlay::sequence<uint32_t>(first_owned[m]);
  root.cross_ccw = parlay::sequence<uint8_t>(first_owned[m]);
  parlay::parallel_for(0, m, [&](size_t i) {
    uint32_t g = edges[i], k = first_owned[i];
    for (uint32_t j = g_graph.cross_first[g]; j < g_graph.cross_first[g + 1];
         j++) {
      uint32_t x = g_graph.cross_list[j];
      if (!owned_by(g, x)) {
        continue;
      }
      root.cross_e1[k] = i;
      root.cross_e2[k] = local_edge[g_graph.crossings[x].e2];
      root.cross_ccw[k] = g_graph.crossings[x].ccw;
      local_crossing[x] = k;
      k++;
    }
  });
  // Per edge: its crossings inside the component, in order along the edge.
  root.cross_first = BlockOffsets(m, [&](uint32_t i) {
    uint32_t g = edges[i], count = 0;
    for (uint32_t j = g_graph.cross_first[g]; j < g_graph.cross_first[g + 1];
         j++) {
      count += inside(g_graph.cross_list[j]);
    }
    return count;
  });
  root.cross_list = parlay::sequence<uint32_t>(root.cross_first[m]);
  parlay::parallel_for(0, m, [&](size_t i) {
    uint32_t g = edges[i], p = root.cross_first[i];
    for (uint32_t j = g_graph.cross_first[g]; j < g_graph.cross_first[g + 1];
         j++) {
      if (inside(g_graph.cross_list[j])) {
        root.cross_list[p++] = local_crossing[g_graph.cross_list[j]];
      }
    }
  });
}

}  // namespace

// The vertices and edges of a root task are numbered in increasing order of
// their global ids, so the local numbering is monotone, as in the children.
// Every edge, and so every rotation entry, lies in the component of its
// endpoints.
std::vector<Task> TopLevelTasks(PodVector<unsigned>& order) {
  const uint32_t n = g_graph.num_vertices, m = g_graph.num_edges,
                 num_crossings = g_graph.crossings.size();
  parlay::sequence<uint32_t> comp, comp_size;
  uint32_t num_comps;
  {
    UnionFind uf(n);
    parlay::parallel_for(0, m, [&](size_t e) {
      uf.Unite(g_graph.edge_u[e], g_graph.edge_v[e]);
    });
    num_comps = LabelComponents(uf, n, nullptr, comp, comp_size);
  }
  fprintf(stderr, "[nd ] top-level components: %u (largest %u)\n", num_comps,
          *std::max_element(comp_size.begin(), comp_size.end()));
  auto edge_comp = [&](uint32_t e) { return comp[g_graph.edge_u[e]]; };
  // Group the vertices and the edges by component; the local ids are the
  // positions within the group.
  auto vertex_order = parlay::stable_integer_sort(
      parlay::tabulate(n, [](uint32_t i) { return i; }),
      [&](uint32_t v) { return comp[v]; });
  parlay::sequence<uint32_t> vstart(num_comps + 1, 0);
  for (uint32_t c = 0; c < num_comps; c++) {
    vstart[c + 1] = vstart[c] + comp_size[c];
  }
  parlay::sequence<uint32_t> new_id(n);
  parlay::parallel_for(0, n, [&](size_t i) { new_id[vertex_order[i]] = i; });
  auto edge_order = parlay::stable_integer_sort(
      parlay::tabulate(m, [](uint32_t e) { return e; }), edge_comp);
  auto edge_hist =
      parlay::histogram_by_index(parlay::map(edge_order, edge_comp), num_comps);
  parlay::sequence<uint32_t> edge_start(num_comps + 1, 0);
  for (uint32_t c = 0; c < num_comps; c++) {
    edge_start[c + 1] = edge_start[c] + edge_hist[c];
  }
  parlay::sequence<uint32_t> local_edge(m);
  parlay::parallel_for(0, m, [&](size_t i) {
    local_edge[edge_order[i]] = i - edge_start[edge_comp(edge_order[i])];
  });
  // Every entry is written by the task of the crossing's component.
  parlay::sequence<uint32_t> local_crossing(num_crossings);
  std::vector<Task> roots(num_comps);
  parlay::parallel_for(
      0, num_comps,
      [&](size_t c) {
        const uint32_t first = vstart[c], root_n = comp_size[c],
                       root_m = edge_start[c + 1] - edge_start[c];
        // The global ids of the root's edges, in local order.
        const uint32_t* edges = edge_order.begin() + edge_start[c];
        Task& root = roots[c];
        root.depth = 1;
        root.order_out = order.data() + vstart[c];
        root.gid = parlay::sequence<uint32_t>(root_n);
        root.attached = parlay::sequence<uint8_t>(root_n, 0);
        parlay::parallel_for(0, root_n, [&](size_t i) {
          root.gid[i] = vertex_order[first + i];
        });
        root.edge_u = parlay::sequence<uint32_t>(root_m);
        root.edge_v = parlay::sequence<uint32_t>(root_m);
        root.edge_gid = parlay::sequence<uint32_t>(root_m);
        parlay::parallel_for(0, root_m, [&](size_t i) {
          uint32_t e = edges[i];
          root.edge_u[i] = new_id[g_graph.edge_u[e]] - first;
          root.edge_v[i] = new_id[g_graph.edge_v[e]] - first;
          root.edge_gid[i] = e;
        });
        // The whole rotation of every vertex, in local edge ids.
        root.rot_first = BlockOffsets(root_n, [&](uint32_t i) {
          return g_graph.rot_first[root.gid[i] + 1] -
                 g_graph.rot_first[root.gid[i]];
        });
        root.rot = parlay::sequence<uint32_t>(root.rot_first[root_n]);
        parlay::parallel_for(0, root_n, [&](size_t i) {
          uint32_t g = root.gid[i], p = root.rot_first[i];
          for (uint32_t r = g_graph.rot_first[g]; r < g_graph.rot_first[g + 1];
               r++) {
            root.rot[p++] = local_edge[g_graph.rot_edge[r]];
          }
        });
        FillRootCrossings(root, edges, comp, local_edge, local_crossing);
        for (int d = 0; d < (g_params.wide_dirs > 4 ? kNumDirs : 4); d++) {
          root.proj_order[d] =
              SortByProjection(g_graph.coords.data(), root.gid, d);
        }
      },
      1);
  return roots;
}

}  // namespace planarcutter
