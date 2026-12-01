// The pieces of the nested-dissection recursion.
//
// A Task is a self-contained subproblem: its vertices (as global ids), its
// local edges, the rotation system and crossings it inherits from the drawing,
// and its vertices sorted along the projection directions. Tasks are created by
// TopLevelTasks (one per connected component of the graph) and by the split of
// their parent (MakeChildrenPar / MakeChildrenSeq).
//
// A PlanarPiece is the planarized form of a task, built for one separator step
// (BuildPlanarPiece / BuildPlanarPieceSeq): every crossing becomes a virtual
// vertex of degree 4, every edge a chain of segments, every segment two
// half-edges, and the faces are the cycles of the next-half-edge map.
//
// Coordinates and vertex classes are not copied into the pieces; they are read
// from g_graph.coords and g_non_core through the global ids.
#ifndef PLANARCUTTER_SRC_SEPARATOR_PIECE_H_
#define PLANARCUTTER_SRC_SEPARATOR_PIECE_H_

#include <cstdint>
#include <vector>

#include "src/util/common.h"

namespace planarcutter {

struct Task {
  // Per vertex: its global id.
  parlay::sequence<uint32_t> gid;
  // Per vertex: 1 if a neighbour has already been ordered as a separator
  // vertex.
  parlay::sequence<uint8_t> attached;
  // Local edges and their global edge ids: gid[edge_u[e]] and gid[edge_v[e]]
  // are the endpoints of the global edge edge_gid[e], in the same order.
  parlay::sequence<uint32_t> edge_u, edge_v, edge_gid;
  // Rotation system: rot[rot_first[v] .. rot_first[v + 1]) are the local edges
  // at v in counter-clockwise order.
  parlay::sequence<uint32_t> rot_first, rot;
  // Per edge: cross_list[cross_first[e] .. cross_first[e + 1]) are its local
  // crossings in order along the edge, from edge_u to edge_v.
  parlay::sequence<uint32_t> cross_first, cross_list;
  // Per local crossing: its two edges, cross_e1 < cross_e2.
  parlay::sequence<uint32_t> cross_e1, cross_e2;
  // Per local crossing: 1 if e2 points counter-clockwise of e1.
  parlay::sequence<uint8_t> cross_ccw;
  // The vertices sorted by their projection on direction d (kDirX / kDirY),
  // ties by id. Directions 4..7 are filled only for the pieces that use them.
  parlay::sequence<uint32_t> proj_order[kNumDirs];
  // Faces inherited from the parent, per half-edge of the planarized task
  // (empty: nothing inherited). inherited_face_root[h] is the smallest
  // half-edge of the face of h, or kNone if the split changed that face and it
  // must be recomputed. inherited_face_rank[h] is the position of h in the
  // increasing list of its face; at the root it holds the face size instead.
  parlay::sequence<uint32_t> inherited_face_root, inherited_face_rank;
  // Total vertex weight (the vertex count without contraction). 0 means not
  // computed yet; use TaskWeight.
  uint64_t weight = 0;
  // Recursion depth, for the statistics.
  int depth = 0;
  // The task's range of the output order (num_vertices() positions).
  uint32_t* order_out = nullptr;

  uint32_t num_vertices() const { return gid.size(); }
};

// The planarized piece.
//
//   vertices    The real vertices 0 .. num_real - 1 are the task's vertices.
//               The task's crossing c is the virtual vertex num_real + c, of
//               degree 4.
//   segments    Edge e is cut by its crossings into the segments
//               seg_first[e] .. seg_first[e + 1] - 1, in order from edge_u[e]
//               to edge_v[e].
//   half-edges  Segment s has the half-edges 2s (forward, towards edge_v) and
//               2s + 1 (backward). The twin of h is h ^ 1.
//   rotation    rot[rot_first[v] .. rot_first[v + 1]) are the half-edges
//               leaving v in counter-clockwise order.
//   faces       next[h] is the half-edge leaving head[h] right after the twin
//               of h in clockwise order. The cycles of next are the faces;
//               every face lies left of its half-edges, so inner faces run
//               counter-clockwise and the outer face clockwise. Faces are
//               numbered in order of their smallest half-edge.
//   face lists  face_half_edges[face_first[f] .. face_first[f + 1]) are the
//               half-edges of face f. BuildPlanarPiece lists them in increasing
//               order, except for the outer face, which is in walk order from
//               the outer half-edge. BuildPlanarPieceSeq lists every face in
//               walk order from its smallest half-edge.
//   adjacency   adj[rot_first[v] .. rot_first[v + 1]) are the neighbours of
//               the real vertex v along the original edges (a real vertex has
//               one rotation entry per edge). BuildPlanarPiece stores them in
//               rotation order, BuildPlanarPieceSeq in edge order.
struct PlanarPiece {
  uint32_t num_real = 0;
  uint32_t num_crossings = 0;
  uint32_t num_vertices = 0, num_edges = 0;  // num_real + num_crossings; edges
  uint32_t num_segments = 0, num_half_edges = 0;  // half-edges = 2 * segments
  uint32_t num_faces = 0, outer_face = kNone;
  uint64_t weight = 0;  // total vertex weight
  // Global ids of the real vertices, and the edges, as in the task.
  parlay::sequence<uint32_t> gid;
  parlay::sequence<uint32_t> edge_u, edge_v, edge_gid;
  // Per edge: its first segment (num_edges + 1 entries).
  parlay::sequence<uint32_t> seg_first;
  // Per segment: its edge.
  parlay::sequence<uint32_t> seg_edge;
  // Per half-edge: the vertex it points to.
  parlay::sequence<uint32_t> head;
  parlay::sequence<uint32_t> rot_first, rot;
  parlay::sequence<uint32_t> next;
  // face[h] is the face of half-edge h.
  parlay::sequence<uint32_t> face, face_first, face_half_edges;
  parlay::sequence<uint32_t> adj;
  // Per real vertex: 1 if it lies on the outer face.
  parlay::sequence<uint8_t> on_outer;
  // Global coordinates and vertex classes (g_graph.coords, g_non_core), indexed
  // by gid. Not owned.
  const Point* coords = nullptr;
  const uint8_t* non_core = nullptr;

  int64_t x(uint32_t v) const { return coords[gid[v]].x; }
  int64_t y(uint32_t v) const { return coords[gid[v]].y; }
  uint8_t NonCoreClass(uint32_t v) const { return non_core[gid[v]]; }
  uint32_t Tail(uint32_t h) const { return head[h ^ 1]; }
};

// Builds the planarized piece of a task, moving the vertices and edges out of
// the task. BuildPlanarPiece is the parallel version for the big pieces,
// BuildPlanarPieceSeq the sequential one. They produce the same plane graph and
// differ only in the order inside the face lists and the adjacency lists (see
// PlanarPiece).
void BuildPlanarPiece(PlanarPiece& piece, Task& task);
void BuildPlanarPieceSeq(PlanarPiece& piece, Task& task);

// Creates the child tasks of `task`, one per component of the task minus the
// separator.
//   comp       per vertex its component, kNone for separator vertices
//   comp_size  per component its number of vertices
//   vstart     per component the first position of its block of vertices
//   new_id     per vertex its position; the child id is new_id[v] - vstart[c]
//   by_pos     the inverse of new_id: the parent vertex at each position
//   attached   per parent vertex the attachment flag after the split
//   out        the parent's output range; child c gets out + vstart[c]
// MakeChildrenPar is the parallel version. It takes the parent's planarized
// piece so that the children which will be built in parallel inherit the faces
// that the split leaves unchanged. MakeChildrenSeq creates the same children
// with one thread, without inherited faces.
std::vector<Task> MakeChildrenPar(const Task& task,
                                  const parlay::sequence<uint32_t>& comp,
                                  uint32_t num_comps,
                                  const parlay::sequence<uint32_t>& comp_size,
                                  const parlay::sequence<uint32_t>& vstart,
                                  const parlay::sequence<uint32_t>& new_id,
                                  const parlay::sequence<uint32_t>& by_pos,
                                  const parlay::sequence<uint8_t>& attached,
                                  uint32_t* out, const PlanarPiece& piece);
std::vector<Task> MakeChildrenSeq(
    const Task& task, const std::vector<uint32_t>& comp, uint32_t num_comps,
    const std::vector<uint32_t>& comp_size, const std::vector<uint32_t>& vstart,
    const std::vector<uint32_t>& new_id, const std::vector<uint8_t>& attached,
    uint32_t* out);

// Returns the total vertex weight of the task, computing and caching it in
// Task::weight on first use (with a parallel reduce if `parallel` is set).
uint64_t TaskWeight(Task& task, bool parallel);

// Creates the root tasks, one per connected component of g_graph. Their output
// ranges partition `order`.
std::vector<Task> TopLevelTasks(PodVector<unsigned>& order);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_SEPARATOR_PIECE_H_
