// The straight-line drawing of the road graph that the whole method works on,
// and the classification of its vertices into core and non-core.
//
// Terms:
//   drawing           Every vertex is a point (perturbed integer coordinates,
//                     no two equal), every edge the straight segment between
//                     its endpoints.
//   rotation system   For every vertex, its incident edges in counter-clockwise
//                     order of their direction.
//   crossing          Two edges without a common endpoint whose segments cross
//                     in one interior point (a "proper" crossing). Touching or
//                     overlapping pairs are only counted as degenerate; the
//                     perturbation makes them very unlikely.
//   pendant tree      The vertices removed by repeatedly peeling vertices of
//                     degree <= 1.
//   chain interior    A remaining vertex of degree 2. A chain is a maximal path
//                     of chain interiors between two core vertices.
//   core              All other vertices. Non-core vertices (trees and chain
//                     interiors) are never put into a separator.
//   contracted graph  The core graph the nested dissection runs on
//                     (contraction.cc): every chain becomes one edge drawn as a
//                     polyline, and every core vertex gets a weight, the number
//                     of original vertices it stands for.
#ifndef PLANARCUTTER_SRC_GRAPH_EMBEDDING_H_
#define PLANARCUTTER_SRC_GRAPH_EMBEDDING_H_

#include <cstdint>

#include "src/graph/graph.h"
#include "src/util/common.h"

namespace planarcutter {

// A proper crossing of the edges e1 < e2, at parameter t1 along e1 (from edge_u
// to edge_v) and t2 along e2. On a contracted graph the edges are polylines and
// a parameter is the segment index plus the parameter along that segment.
struct Crossing {
  uint32_t e1, e2;
  double t1, t2;
  bool ccw;  // e2 points counter-clockwise of e1
};

// The drawing of a graph: the full input graph, or the contracted graph while
// the nested dissection runs on it.
struct Embedding {
  uint32_t num_vertices = 0, num_edges = 0;
  // Perturbed coordinates: the input coordinates scaled by 2^20 plus a hashed
  // offset below 2^20.
  PodVector<Point> coords;
  // Edge endpoints, edge_u[e] <= edge_v[e].
  PodVector<uint32_t> edge_u, edge_v;
  // Adjacency lists with edge ids, sorted by (neighbour, edge id). Built for
  // the full graph only (core detection and contraction read them).
  PodVector<uint32_t> adj_first, adj, adj_edge;
  // Rotation system: the incident edges of v in counter-clockwise order.
  PodVector<uint32_t> rot_first, rot_edge;
  // All proper crossings. Full graph: sorted by (e1, e2); contracted graph: in
  // the order of the full graph's crossings they come from.
  PodVector<Crossing> crossings;
  // Per edge: its crossings sorted along the edge. The full graph builds them
  // only when the nested dissection runs on it (-contract 0).
  PodVector<uint32_t> cross_first, cross_list;
  // Number of touching or overlapping edge pairs (not crossings).
  uint64_t degenerate = 0;
};

// The graph the nested dissection currently works on: the input graph, or the
// contracted core graph while ContractedND has it swapped in.
extern Embedding g_graph;

// Vertex class: 0 = core, 1 = pendant tree vertex, 2 = chain interior.
extern parlay::sequence<uint8_t> g_non_core;
// Full graph: the 1-based peeling round of every pendant tree vertex.
extern parlay::sequence<uint32_t> g_peel_round;
// Contracted graph: the number of original vertices a core vertex stands for.
// Empty means that all weights are 1.
extern parlay::sequence<uint32_t> g_vertex_weight;

inline uint64_t WeightOf(uint32_t g) {
  return g_vertex_weight.empty() ? 1 : g_vertex_weight[g];
}

// Polyline data of the contracted graph. A chain edge is drawn as a polyline,
// so its direction at an endpoint (needed to find the outer face of a piece) is
// the direction to the next polyline point rather than to the other endpoint.
struct Polylines {
  bool enabled = false;
  // Contracted edges [0, num_core_edges) join two core vertices directly; the
  // edges from num_core_edges on are chain edges, and chain i is the edge
  // num_core_edges + i.
  uint32_t num_core_edges = 0;
  // Per chain: the polyline point next to edge_u / next to edge_v.
  PodVector<Point> poly_u, poly_v;
  // Projection extents of the chains that have crossings. ext_idx[i] is the
  // index of chain i in ext (kNone: the chain has no crossing); ext
  // holds 2 * kNumDirs values per chain: for every direction d the minimum of
  // kDirX[d] * x + kDirY[d] * y over the chain's interior points, then for
  // every direction the maximum.
  PodVector<uint32_t> ext_idx;
  PodVector<int64_t> ext;
};
extern Polylines g_polylines;

// Builds the drawing of the input graph: perturbed coordinates, adjacency
// lists, rotation system and all proper crossings.
void BuildEmbedding(Embedding& emb, const InputGraph& input);

// Classifies the vertices of the full graph: fills g_non_core and g_peel_round.
void ComputeCore(const Embedding& emb);

// CSR helpers shared with the contraction.

// Offsets of the incidence lists: first[v] = number of edge ends at vertices
// below v (n + 1 entries).
parlay::sequence<uint32_t> IncidenceOffsets(uint32_t n, uint32_t m,
                                            const PodVector<uint32_t>& edge_u,
                                            const PodVector<uint32_t>& edge_v);

// Per edge, its crossings ordered by their parameter along the edge:
// list[first[e] .. first[e + 1]).
void CrossingListsByEdge(uint32_t m, const PodVector<Crossing>& crossings,
                         PodVector<uint32_t>& first, PodVector<uint32_t>& list);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_GRAPH_EMBEDDING_H_
