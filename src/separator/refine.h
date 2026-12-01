// Band refinement: tries to replace a candidate separator X of a piece by a
// smaller one. The replacement is a minimum vertex cut, found by a maximum
// flow in the band of vertices within a few hops of X, that separates the far
// edge of the band on one side of X from the far edge on the other side.
#ifndef PLANARCUTTER_SRC_SEPARATOR_REFINE_H_
#define PLANARCUTTER_SRC_SEPARATOR_REFINE_H_

#include "src/separator/candidates.h"
#include "src/separator/piece.h"
#include "src/util/common.h"

namespace planarcutter {

// The band width of a piece in hops: g_params.band_big for pieces of weight
// >= g_params.big_weight, else g_params.band_small.
int RefineBand(const PlanarPiece& piece);

// Refines the valid candidate cand of piece with a band of band_hops hops.
// Returns true if cand.sep was replaced by a strictly smaller separator that
// still splits the piece; cand.k, cand.side_a, cand.side_b and cand.ratio then
// describe the new separator. If `parallel` is set, the band and the flow
// network are built in parallel; the flow itself always runs on the calling
// thread.
bool RefineCandidate(const PlanarPiece& piece, Candidate& cand, int band_hops,
                     bool parallel);

// Statistics: number of refinements, how many of them found a smaller
// separator, and the summed decrease of k.
extern StatCounter g_refine_calls, g_refine_improved, g_refine_gain;
// Refinements with `parallel` set and their summed wall time in microseconds
// (only measured with -profile).
extern StatCounter g_refine_parallel_calls, g_refine_parallel_micros;

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_SEPARATOR_REFINE_H_
