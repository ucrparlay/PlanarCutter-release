// Choosing the separator of one piece: the candidate set, the walls (plain
// BFS, or the tunneling BFS on large pieces), their validation, band refinement
// of the best walls, and the final selection.
//
// Pieces come in two size classes. A large piece (weight >= large_weight) uses
// the wide candidate set, tunneling walls (plain ones with -tunnel 0) and
// refinement; a small piece uses the narrow set and plain walls only.
//
// Validation is lazy: walls are validated in order of increasing separator size
// k, and a wall is skipped once it could not beat the best ratio so far even if
// it were perfectly balanced.
#include "src/separator/separator.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>

#include "src/separator/candidates.h"
#include "src/separator/piece.h"
#include "src/separator/refine.h"
#include "src/separator/tunneling.h"
#include "src/util/common.h"
#include "src/util/params.h"
#include "src/util/profile.h"

namespace planarcutter {

StatCounter g_refine_duplicates;

namespace {

// On the parallel path, a piece with at least this many vertices advances the
// plain BFSs of all its candidates together, one level at a time.
constexpr uint32_t kLockstepMin = 1000000;

bool IsLargePiece(const PlanarPiece& piece) {
  return piece.weight >= g_params.large_weight;
}

bool UsesTunneling(const PlanarPiece& piece) {
  return g_params.tunnel && IsLargePiece(piece);
}

int NumDirs(const PlanarPiece& piece) {
  return IsLargePiece(piece) ? g_params.wide_dirs : g_params.dirs;
}

const std::vector<double>& FractionsOf(const PlanarPiece& piece) {
  return IsLargePiece(piece) ? g_params.wide_fractions : g_params.fractions;
}

// Lists the candidates of the piece's size class, direction-major: every
// direction paired with every slab fraction.
void CandidateSet(const PlanarPiece& piece, std::vector<int>& dir_of,
                  std::vector<double>& frac_of) {
  dir_of.clear();
  frac_of.clear();
  for (int d = 0; d < NumDirs(piece); d++) {
    for (double fraction : FractionsOf(piece)) {
      dir_of.push_back(d);
      frac_of.push_back(fraction);
    }
  }
}

// Returns views of the inherited projection orders of directions 0 ..
// num_dirs - 1. Whoever creates a task gives it the orders of all directions
// of its size class, so a missing one is a bug.
std::vector<ProjectionOrder> InheritedOrders(
    const PlanarPiece& piece, const parlay::sequence<uint32_t>* inherited,
    int num_dirs) {
  std::vector<ProjectionOrder> orders(num_dirs);
  for (int d = 0; d < num_dirs; d++) {
    if (inherited[d].size() != piece.num_real) {
      fprintf(
          stderr,
          "planarcutter: piece of %u vertices without the projection order of "
          "direction %d\n",
          piece.num_real, d);
      exit(1);
    }
    orders[d] = inherited[d];
  }
  return orders;
}

// Validates the walls that are neither validated nor failed yet, in order of
// increasing k, skipping those that cannot beat the best ratio. validate(cand)
// validates one wall. Walls of equal k are visited in the order std::sort
// leaves them in.
template <class Validate>
void LazyValidate(std::vector<Candidate>& cands, uint64_t weight,
                  Validate&& validate) {
  double best_ratio = kNoRatio;
  std::vector<size_t> pending;
  for (size_t i = 0; i < cands.size(); i++) {
    if (cands[i].ok) {
      best_ratio = std::min(best_ratio, cands[i].ratio);
    } else if (!cands[i].fail) {
      pending.push_back(i);
    }
  }
  std::sort(pending.begin(), pending.end(),
            [&](size_t a, size_t b) { return cands[a].k < cands[b].k; });
  for (size_t i : pending) {
    Candidate& cand = cands[i];
    if (SeparatorRatio(cand.k, weight / 2.0) >= best_ratio) {
      cand.fail = kFailSkipped;
      continue;
    }
    validate(cand);
    if (cand.ok && cand.ratio < best_ratio) {
      best_ratio = cand.ratio;
    }
  }
}

// Reduces `ranked` (pairs of ratio and candidate index, best first) to its
// first `limit` entries with distinct separators. Different candidates often
// find the same wall, and refining it twice gives the same result, so the slot
// goes to the next distinct wall instead.
void DedupRanked(const std::vector<Candidate>& cands,
                 std::vector<std::pair<double, size_t>>& ranked, size_t limit) {
  std::vector<std::pair<double, size_t>> distinct;
  std::vector<std::vector<uint32_t>> kept;  // their separators, sorted
  for (auto& entry : ranked) {
    if (distinct.size() >= limit) {
      break;
    }
    const Candidate& cand = cands[entry.second];
    std::vector<uint32_t> sep(cand.sep.begin(), cand.sep.end());
    std::sort(sep.begin(), sep.end());
    if (std::find(kept.begin(), kept.end(), sep) != kept.end()) {
      g_refine_duplicates++;
      continue;
    }
    kept.push_back(std::move(sep));
    distinct.push_back(entry);
  }
  ranked.swap(distinct);
}

// Returns the candidates to refine: the refine_top best distinct valid walls
// by ratio.
std::vector<size_t> RefineTargets(const std::vector<Candidate>& cands) {
  std::vector<std::pair<double, size_t>> ranked;
  for (size_t i = 0; i < cands.size(); i++) {
    if (cands[i].ok) {
      ranked.push_back({cands[i].ratio, i});
    }
  }
  std::sort(ranked.begin(), ranked.end());
  DedupRanked(cands, ranked, g_params.refine_top);
  std::vector<size_t> targets;
  for (auto& entry : ranked) {
    targets.push_back(entry.second);
  }
  return targets;
}

// Returns the valid candidate with the smallest k / min(A, B)^select_beta, or
// -1 if none is valid. An exponent below 1 trades a little balance for a
// smaller separator. Ties go to the smaller k, then to the smaller index.
int BestCandidate(const std::vector<Candidate>& cands) {
  int best = -1;
  double best_score = 0;
  for (size_t i = 0; i < cands.size(); i++) {
    const Candidate& cand = cands[i];
    if (!cand.ok) {
      continue;
    }
    const double smaller_side =
        static_cast<double>(std::min(cand.side_a, cand.side_b));
    const double score =
        cand.k / std::pow(std::max(1.0, smaller_side), g_params.select_beta);
    if (best < 0 || score < best_score ||
        (score == best_score && cand.k < cands[best].k)) {
      best = i;
      best_score = score;
    }
  }
  return best;
}

// Parallel path: the plain walls of all candidates, then lazy validation.
// cands[i] belongs to candidate (dir_of[i], frac_of[i]).
void PlainWalls(const PlanarPiece& piece, const std::vector<int>& dir_of,
                const std::vector<double>& frac_of,
                const std::vector<ProjectionOrder>& orders, bool allow_all,
                std::vector<Candidate>& cands) {
  const size_t num_cands = dir_of.size();
  cands.assign(num_cands, Candidate());
  const double bfs_start = Now();
  if (piece.num_real >= kLockstepMin) {
    std::vector<CandidateState> states(num_cands);
    parlay::parallel_for(
        0, num_cands,
        [&](size_t i) {
          PrepareCandidate(piece, frac_of[i], orders[dir_of[i]], dir_of[i],
                           allow_all, states[i]);
        },
        1);
    std::vector<CandidateState*> active;
    for (size_t i = 0; i < num_cands; i++) {
      if (states[i].active) {
        active.push_back(&states[i]);
      }
    }
    if (!active.empty()) {
      BfsLockstep(piece, active);
    }
    parlay::parallel_for(
        0, num_cands,
        [&](size_t i) {
          FinishCandidate(piece, states[i]);
          cands[i] = std::move(states[i].cand);
        },
        1);
  } else {
    parlay::parallel_for(
        0, num_cands,
        [&](size_t i) {
          cands[i] = PlainWall(piece, frac_of[i], orders[dir_of[i]], dir_of[i],
                               allow_all);
        },
        1);
  }
  const double validate_start = Now();
  ProfilePhase(piece.num_real, kPhaseBfs, validate_start - bfs_start);
  LazyValidate(cands, piece.weight,
               [&](Candidate& cand) { ValidateCandidate(piece, cand); });
  ProfilePhase(piece.num_real, kPhaseValidate, Now() - validate_start);
}

// Parallel path: band refinement of the refinement targets.
void RefineAll(const PlanarPiece& piece, std::vector<Candidate>& cands) {
  const double start = Now();
  const std::vector<size_t> targets = RefineTargets(cands);
  parlay::parallel_for(
      0, targets.size(),
      [&](size_t t) {
        RefineCandidate(piece, cands[targets[t]], RefineBand(piece), true);
      },
      1);
  ProfilePhase(piece.num_real, kPhaseRefine, Now() - start);
}

// Sequential path: the plain walls, one candidate at a time, then lazy
// validation of the rest.
//
// Each BFS is cut off at the wall length that could still beat the best ratio
// so far, and a wall that may win is validated at once so that the bound
// tightens early. That early test assumes sides of num_real / 2 vertices, the
// lazy validation at the end sides of weight / 2.
//
// The walls are stored fraction-major, unlike on the parallel path. The index
// breaks ties in the validation order and in the selection, so the layout is
// part of the result.
void PlainWallsSeq(const PlanarPiece& piece,
                   const std::vector<ProjectionOrder>& orders, bool allow_all,
                   std::vector<Candidate>& cands, SeqScratch& scratch) {
  const std::vector<double>& fractions = FractionsOf(piece);
  const size_t num_dirs = orders.size();
  cands.assign(num_dirs * fractions.size(), Candidate());
  auto validate = [&](Candidate& cand) {
    const double start = ProfileNow();
    ValidateSeq(piece, cand, scratch);
    ProfileSeq(kSeqValidate, ProfileNow() - start);
  };
  double best_ratio = kNoRatio;
  for (size_t d = 0; d < num_dirs; d++) {
    for (size_t a = 0; a < fractions.size(); a++) {
      // A wall of this length or more cannot win.
      const uint32_t max_length =
          best_ratio < kNoRatio ? static_cast<uint32_t>(std::min<double>(
                                      4e9, best_ratio * (piece.weight / 2.0)))
                                : kNone;
      const double start = ProfileNow();
      Candidate& cand = cands[num_dirs * a + d];
      cand = PlainWallSeq(piece, fractions[a], orders[d], static_cast<int>(d),
                          allow_all, max_length, scratch);
      ProfileSeq(kSeqBfs, ProfileNow() - start);
      if (!cand.fail &&
          SeparatorRatio(cand.k, piece.num_real / 2.0) < best_ratio) {
        validate(cand);
        cand.labels = parlay::sequence<uint8_t>();  // not needed after this
        if (cand.ok && cand.ratio < best_ratio) {
          best_ratio = cand.ratio;
        }
      }
    }
  }
  LazyValidate(cands, piece.weight, validate);
}

}  // namespace

int ChooseSeparator(const PlanarPiece& piece, std::vector<Candidate>& cands,
                    bool allow_all,
                    const parlay::sequence<uint32_t>* inherited) {
  const double start = Now();
  std::vector<int> dir_of;
  std::vector<double> frac_of;
  CandidateSet(piece, dir_of, frac_of);
  const std::vector<ProjectionOrder> orders =
      InheritedOrders(piece, inherited, NumDirs(piece));
  ProfilePhase(piece.num_real, kPhaseSort, Now() - start);
  const bool tunnel = UsesTunneling(piece);
  if (tunnel) {
    cands = TunnelCandidates(piece, dir_of, frac_of, orders, allow_all, false);
  } else {
    PlainWalls(piece, dir_of, frac_of, orders, allow_all, cands);
  }
  if (g_params.refine && IsLargePiece(piece)) {
    RefineAll(piece, cands);
  }
  const int best = BestCandidate(cands);
  if (best >= 0 && tunnel) {
    g_tunnel_pieces_solved++;
  }
  return best;
}

int ChooseSeparatorSeq(const PlanarPiece& piece, std::vector<Candidate>& cands,
                       bool allow_all,
                       const parlay::sequence<uint32_t>* inherited,
                       SeqScratch& scratch) {
  // No validated wall of this piece yet.
  scratch.best_ratio = kNoRatio;
  scratch.best_k = 0;
  scratch.best_sep.clear();
  const double sort_start = ProfileNow();
  const std::vector<ProjectionOrder> orders =
      InheritedOrders(piece, inherited, NumDirs(piece));
  ProfileSeq(kSeqSort, ProfileNow() - sort_start);
  const bool tunnel = UsesTunneling(piece);
  if (tunnel) {
    std::vector<int> dir_of;
    std::vector<double> frac_of;
    CandidateSet(piece, dir_of, frac_of);
    cands = TunnelCandidates(piece, dir_of, frac_of, orders, allow_all, true);
  } else {
    PlainWallsSeq(piece, orders, allow_all, cands, scratch);
  }
  if (g_params.refine && IsLargePiece(piece)) {
    const double refine_start = ProfileNow();
    for (size_t i : RefineTargets(cands)) {
      RefineCandidate(piece, cands[i], RefineBand(piece), false);
    }
    ProfileSeq(kSeqRefine, ProfileNow() - refine_start);
  }
  const int best = BestCandidate(cands);
  if (best >= 0 && tunnel) {
    g_tunnel_pieces_solved++;
  }
  return best;
}

}  // namespace planarcutter
