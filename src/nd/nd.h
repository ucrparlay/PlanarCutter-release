// The nested-dissection recursion.
//
// The recursion runs level by level over the pieces of the graph. A piece
// writes its separator at the end of its range of the output order and passes
// the rest of the range to its children, the connected components of the piece
// minus the separator. Big pieces are split with all threads; the others are
// handled by one thread each.
#ifndef PLANARCUTTER_SRC_ND_ND_H_
#define PLANARCUTTER_SRC_ND_ND_H_

#include <cstdint>

#include "src/graph/graph.h"
#include "src/separator/piece.h"
#include "src/util/common.h"

namespace planarcutter {

// Pieces of at least this many vertices (or this much weight) are split with
// all threads. Set by SetParallelThreshold.
extern uint32_t g_parallel_min_size;

// Sets g_parallel_min_size to about 2% of n, clamped to [10k, 500k]. n must be
// the vertex count of the input graph, not of the contracted graph, so this is
// called before the contraction.
void SetParallelThreshold(uint32_t n);

// Returns true if the task is split with all threads: it has at least
// g_parallel_min_size vertices, or more than g_params.subtree_max vertices and
// a weight of at least g_parallel_min_size (in the contracted graph a piece of
// few vertices can stand for many original ones). May compute and cache the
// task's weight.
bool IsParallelTask(Task& task);

// Returns the nested-dissection order of g_graph: its vertex ids, the first
// eliminated first. The input is read only for its coordinates, and only by
// the inertial-flow fallback (-if-fallback 1). Releases the topology of
// g_graph.
PodVector<unsigned> NestedDissection(const InputGraph& input);

struct NdStats {
  StatCounter calls;              // separator steps
  StatCounter fallbacks;          // inertial-flow fallbacks
  StatCounter fallback_vertices;  // vertices of the pieces that fell back
  StatCounter sep_by_depth[64];   // separator vertices by recursion depth
};
extern NdStats g_nd_stats;

// Single-thread splits whose components were reused from the validation of the
// chosen separator, and those that had to compute them again.
extern StatCounter g_split_reused;
extern StatCounter g_split_recomputed;

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_ND_ND_H_
