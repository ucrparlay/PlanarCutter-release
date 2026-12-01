// Choosing the separator of one piece.
//
// A candidate is a pair (direction, slab fraction): the two ends of the piece
// along the direction become the terminals S and T, and a shortest "wall" of
// vertices between them is found by a BFS. The walls are validated (do they
// separate S from T, and how balanced are the sides), the best ones are
// improved by band refinement, and the wall with the smallest
// k / min(A, B)^select_beta wins (k = separator size, A and B = side weights).
#ifndef PLANARCUTTER_SRC_SEPARATOR_SEPARATOR_H_
#define PLANARCUTTER_SRC_SEPARATOR_SEPARATOR_H_

#include <cstdint>
#include <vector>

#include "src/separator/candidates.h"
#include "src/separator/piece.h"
#include "src/util/common.h"

namespace planarcutter {

// Fills `cands` with the candidates of `piece` and returns the index of the
// chosen one, or -1 if none is valid. `inherited` points to the projection
// orders the task inherited, one per direction; the piece needs those of all
// directions of its size class. This is the parallel path, used for big pieces.
int ChooseSeparator(const PlanarPiece& piece, std::vector<Candidate>& cands,
                    bool allow_all,
                    const parlay::sequence<uint32_t>* inherited);

// The same choice on one thread. `scratch` keeps the components of the best
// validated wall so that the caller can reuse them for the split.
int ChooseSeparatorSeq(const PlanarPiece& piece, std::vector<Candidate>& cands,
                       bool allow_all,
                       const parlay::sequence<uint32_t>* inherited,
                       SeqScratch& scratch);

// Statistics: refinement targets skipped because an equal wall was already a
// target.
extern StatCounter g_refine_duplicates;

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_SEPARATOR_SEPARATOR_H_
