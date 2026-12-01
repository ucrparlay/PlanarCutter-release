// Per-stage timers, enabled with -profile and printed by PrintProfile. Without
// -profile every function here returns at once and ProfileNow() returns 0, so
// the instrumentation costs nothing.
//
// Three groups of timers are kept:
//   - parallel path: wall time of the pieces per phase (Phase) and per step of
//     BuildPlanarPiece (BuildPhase), summed by piece size class;
//   - sequential path: thread time per phase (SeqPhase);
//   - refinement: thread time per step (RefinePhase) and call counts,
//     separately for pieces of weight >= big_weight and for the others.
#ifndef PLANARCUTTER_SRC_UTIL_PROFILE_H_
#define PLANARCUTTER_SRC_UTIL_PROFILE_H_

#include <cstdint>

#include "src/util/common.h"
#include "src/util/params.h"

namespace planarcutter {

// Phases of the parallel path (ProfilePhase).
enum Phase {
  kPhaseBuild,
  kPhaseSort,
  kPhaseBfs,
  kPhaseValidate,
  kPhaseTunnelPrep,
  kPhaseTunnelBfs,
  kPhaseTunnelPost,
  kPhaseTunnelValidate,
  kPhaseRefine,
  kPhaseSplit,
  kPhaseTotal,
  kPhaseCount
};

// Phases of the sequential path (ProfileSeq). kSeqCall and kSeqTotal enclose
// the others.
enum SeqPhase {
  kSeqBuild,
  kSeqSort,
  kSeqBfs,
  kSeqValidate,
  kSeqTunnelPrep,
  kSeqTunnelBfs,
  kSeqTunnelValidate,
  kSeqRefine,
  kSeqSplit,
  kSeqTrivial,
  kSeqSelect,
  kSeqCall,   // the sequential splits as a whole
  kSeqTotal,  // the sequential tasks of the level loop as a whole
  kSeqPhaseCount
};

// Steps of BuildPlanarPiece on the parallel path (ProfileBuild).
enum BuildPhase {
  kBuildSegments,
  kBuildRotation,
  kBuildNext,
  kBuildFaces,
  kBuildOuter,
  kBuildAdjacency,
  kBuildPhaseCount
};

// Steps of one refinement (ProfileRefine).
enum RefinePhase {
  kRefineRegion,
  kRefineNetwork,
  kRefineFlow,
  kRefineCut,
  kRefinePhaseCount
};

// The current time in seconds with -profile, else 0. A timer written as
// ProfileNow() - t0 therefore never reads the clock without -profile.
inline double ProfileNow() { return g_params.profile ? Now() : 0; }

// Parallel path: adds sec to a Phase of a piece of n vertices.
void ProfilePhase(uint32_t n, int phase, double sec);

// Parallel path: counts one finished piece of n vertices.
void ProfilePieceDone(uint32_t n);

// Sequential path: adds sec to a SeqPhase.
void ProfileSeq(int phase, double sec);

// The calling thread's total over the sequential phases so far, in seconds,
// without kSeqCall and kSeqTotal.
double ProfileSeqSum();

// Adds sec to a RefinePhase. big: the piece has weight >= big_weight.
void ProfileRefine(bool big, int phase, double sec);

// Adds sec to a BuildPhase of a piece of n vertices.
void ProfileBuild(uint32_t n, int phase, double sec);

// Records the band size and the number of augmentations of one refinement.
void ProfileRefineCounts(bool big, uint64_t band_size, uint64_t augmentations);

// Prints all timers; does nothing without -profile.
void PrintProfile();

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_UTIL_PROFILE_H_
