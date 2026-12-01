// The tunable parameters of PlanarCutter. The defaults are the main
// configuration; the command line (main.cc) exposes only the switches needed
// for the ablation, band-width and candidate-set experiments.
//
// Terms used below: the weight W of a piece is the number of original vertices
// it stands for (its vertex count when contraction is off). Hops are edges of
// the contracted graph. For a separator, k is its size and A, B are the
// weights of its two sides.
#ifndef PLANARCUTTER_SRC_UTIL_PARAMS_H_
#define PLANARCUTTER_SRC_UTIL_PARAMS_H_

#include <cstdint>
#include <vector>

namespace planarcutter {

struct Params {
  // Size classes, by piece weight W.

  // Pieces with W >= large_weight are "large": their walls come from the
  // tunneling BFS on the wide candidate set (wide_dirs x wide_fractions) and
  // the best ones are refined. Smaller pieces use the plain BFS on
  // dirs x fractions and are not refined.
  uint64_t large_weight = 10000;
  // Pieces with W >= big_weight are "big": they are refined with the band
  // width band_big instead of band_small.
  uint64_t big_weight = 4000000;

  // Candidates: inertial directions (kDirX / kDirY in common.h) x slab
  // fractions.

  // Slab fractions of the pieces below large_weight.
  std::vector<double> fractions{0.33, 0.25};
  // Slab fractions of the large pieces.
  std::vector<double> wide_fractions{0.15, 0.25, 0.35};
  // Number of directions of the small / large pieces.
  int dirs = 4, wide_dirs = 8;

  // Tunneling BFS and selection.

  // At most this many tunneling candidates per piece are validated, in order
  // of estimated ratio.
  int tunnel_validate_top = 12;
  // A tunneling candidate is rejected if min(A, B) <
  // tunnel_min_balance * (A + B + k), i.e. if its smaller side holds less than
  // this fraction of the piece.
  double tunnel_min_balance = 0.2;
  // The final choice minimizes k / min(A, B)^select_beta; a value below 1
  // trades a little balance for smaller separators. Pruning, lazy validation
  // and the refinement ranking use the plain ratio k / min(A, B).
  double select_beta = 0.85;

  // Band max-flow refinement.

  // The refine_top best distinct walls of a piece (by ratio) are refined.
  int refine_top = 4;
  // Band width in hops for pieces below / at least big_weight. At most 255:
  // band layers are stored in bytes.
  int band_small = 20, band_big = 40;

  // Recursion.

  // A task with at most this many vertices is ordered by a single thread, down
  // to the leaves.
  uint32_t subtree_max = 2000;
  // A tree piece with at most this many vertices and one attachment is ordered
  // directly, children before parents.
  uint32_t tree_max = 1000;
  // Contracted pendant trees and tree pieces with one attachment are ordered
  // children before parents (no fill-in) up to this height, and by centroid
  // decomposition above it. All other tree pieces use the centroid order.
  uint32_t tree_height = 128;

  // Experiment switches.

  // Chain / tree contraction; false runs the ND on the full graph.
  bool contract = true;
  // Tunneling BFS on large pieces; false uses the plain BFS everywhere.
  bool tunnel = true;
  // Band refinement of the best walls.
  bool refine = true;
  // What to do with a piece whose walls all fail: true falls back to
  // RoutingKit's inertial flow, false uses the fallback-free rules (see
  // NoFallbackStats in candidates.h).
  bool if_fallback = false;
  // Per-stage timers (profile.h).
  bool profile = false;
};

extern Params g_params;

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_UTIL_PARAMS_H_
