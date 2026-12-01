// Wall candidates of a piece. A candidate is one (direction, slab fraction)
// pair; this file computes its terminals and outer-face runs, finds a plain
// wall by BFS and validates it. separator.cc generates the candidates of a
// piece and picks one; tunneling.cc finds walls that take edge crossings into
// account.
//
// Terms:
//   projection order  the real vertices of the piece sorted by their projection
//                     on one of the 8 directions (kDirX / kDirY in common.h)
//   slab              for a fraction alpha, the first (S-slab) and the last
//                     (T-slab) alpha of a projection order, by vertex weight
//   terminal          the largest component of a slab that touches the outer
//                     face; the rest of the slab is free again. The two
//                     terminals are called S and T
//   W run, E run      the outer-face walk splits into S runs, T runs and free
//                     runs; a free run passed on the way from S to T is a W
//                     run, one passed from T to S an E run
//   wall              a shortest W-E path in the face-vertex graph (vertex ->
//                     its faces -> their boundary vertices; only vertices
//                     count) that avoids the outer face and the terminals. Its
//                     vertices separate S from T
//   validation        a wall is valid if no component of the piece minus the
//                     wall holds both S and T vertices
#ifndef PLANARCUTTER_SRC_SEPARATOR_CANDIDATES_H_
#define PLANARCUTTER_SRC_SEPARATOR_CANDIDATES_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <unordered_map>
#include <vector>

#include "src/separator/piece.h"
#include "src/util/common.h"

namespace planarcutter {

// A projection order: piece-local vertex ids, length num_real. Not owning, so
// orders inherited from the parent piece are used without a copy.
using ProjectionOrder = std::span<const uint32_t>;

// Label of a vertex in a candidate. Label arrays have one byte per vertex of
// the piece, virtual crossing vertices included.
enum Label : uint8_t {
  kFree = 0,
  kTerminalS = 1,
  kTerminalT = 2,
  kUncuttable = 3  // non-core vertex: never part of a separator
};

// Why a candidate has no separator.
// "No ratio yet": larger than the ratio of any separator, which is at most
// its size k < 2^32.
constexpr double kNoRatio = 1e30;

// Slabs of at least this many vertices are always processed in parallel, also
// on the sequential path.
constexpr uint32_t kBigSlab = 1u << 16;

// Pieces with fewer vertices size their slabs by vertex count even if the
// vertices have weights.
constexpr uint32_t kWeightedSlabMinVertices = 8;

enum FailReason : int {
  kFailNone = 0,
  kFailTerminal,  // a slab has no component on the outer face
  kFailNoLabel,   // no terminal vertex on the outer face
  kFailNoRuns,    // no W run or no E run
  kFailNoWall,    // E is not reachable from W
  kFailInvalid,   // the wall does not separate S from T
  // Tunneling: an odd-crossed lifted edge joins two vertices that cannot be
  // cut.
  kFailRepair,
  // Lazy validation: the wall cannot beat the best ratio, or the validation
  // budget is used up.
  kFailSkipped,
  kFailBalance,  // tunneling: the smaller side is below the balance floor
  kFailPruned,   // the BFS stopped early: the wall would be too long
};

struct Candidate {
  bool ok = false;  // holds a validated separator
  int fail = kFailNone;
  // The parity repair of tunneling cut a terminal vertex. S may then fall
  // apart, so the candidate needs the full validation.
  bool cuts_terminal = false;
  uint32_t k = 0;                    // separator size
  uint32_t side_a = 0, side_b = 0;   // side weights: A holds S, B holds T
  double ratio = kNoRatio;           // k / min(side_a, side_b)
  parlay::sequence<uint32_t> sep;    // separator vertices (piece-local ids)
  parlay::sequence<uint8_t> labels;  // Label per vertex (size num_vertices)
};

// Ratio of a separator of size k whose smaller side weighs m.
inline double SeparatorRatio(double k, double m) {
  return k / std::max(1.0, m);
}

// Slab size in vertices for fraction alpha by vertex count: at least 1, and
// small enough that the two slabs leave a vertex between them.
uint32_t SlabSizeByCount(uint32_t num_real, double alpha);

// Slab sizes by vertex weight: the shortest prefix and the shortest suffix of
// the order that hold alpha of the weight. prefix holds the exclusive prefix
// sums of the weights along the order and total their sum. Leaves slab_s and
// slab_t unchanged if the two slabs would cover the piece.
void WeightedSlabSizes(uint32_t num_real,
                       const parlay::sequence<uint32_t>& prefix, uint32_t total,
                       double alpha, uint32_t& slab_s, uint32_t& slab_t);

// Sizes of the S-slab (a prefix of proj) and the T-slab (a suffix): by weight
// if the graph is contracted and the piece has at least
// kWeightedSlabMinVertices vertices, by count otherwise. parallel selects
// parallel prefix sums. If given, prefix_out receives the weight prefix sums
// (empty if the weights are not used) and total_out the total weight of the
// order; TieOrder takes both.
void SlabSizes(const PlanarPiece& piece, ProjectionOrder proj, double alpha,
               uint32_t& slab_s, uint32_t& slab_t, bool parallel,
               parlay::sequence<uint32_t>* prefix_out = nullptr,
               uint64_t* total_out = nullptr);

// Total vertex weight of the order (1 per vertex without contraction).
uint64_t OrderWeight(const PlanarPiece& piece, ProjectionOrder proj);

// Tie order of the wall BFSs for one projection order: vertices compare by
// (mid(v), v), where
//   mid(v) = |2 * (weight before v in the order) + weight(v) - total|
// is twice the distance of v to the weighted median of the order. Whenever the
// BFS could continue a wall through several vertices, it takes the first in
// this order, so walls stay near the middle of the piece and do not depend on
// the thread schedule. Only real vertices are compared.
//
// Weights are at least 1, so on either side of the median mid is strictly
// monotone in the position, and the position is monotone in the projection
// key. Two vertices on the same side with different keys are therefore compared
// by key alone. Only the remaining pairs compute mid: the position of v by a
// galloping search outwards from the median (such vertices lie close to it),
// and the weight before it from the prefix sums.
struct TieOrder {
  static constexpr uint32_t kStride = 16;
  // Not a mid value (those are at most total < 2^32 - 1).
  static constexpr uint32_t kUnset = 0xFFFFFFFFu;

  const PlanarPiece* piece = nullptr;
  ProjectionOrder proj;
  int dir = 0;
  uint64_t total = 0;  // total weight of proj
  // The median: the first position p with 2 * before(p) + weight(p) >= total,
  // and its projection key. Computed lazily after InitRef, hence mutable.
  mutable uint32_t median_pos = 0;
  mutable int64_t median_key = 0;
  mutable bool ready = false;
  // After InitRef: the caller's exclusive prefix sums (not owned).
  const uint32_t* full_prefix = nullptr;
  // After Init: the prefix sum at every kStride-th position. Empty without
  // weights, where the weight before position p is p.
  parlay::sequence<uint32_t> checkpoints;

  // prefix holds the exclusive weight prefix sums along proj (null or empty
  // without weights) and total their sum; both come from SlabSizes.
  //
  // Init copies every kStride-th prefix sum and finds the median right away,
  // so the TieOrder may then be shared read-only between threads. InitRef keeps
  // a pointer to *prefix, which must outlive the TieOrder, and finds the median
  // at the first comparison; such a TieOrder must stay on one thread.
  void Init(const PlanarPiece& piece, ProjectionOrder proj, int dir,
            const parlay::sequence<uint32_t>* prefix, uint64_t total);
  void InitRef(const PlanarPiece& piece, ProjectionOrder proj, int dir,
               const parlay::sequence<uint32_t>* prefix, uint64_t total);

  // Projection key of v: proj is sorted by (Key, id).
  int64_t Key(uint32_t v) const {
    return kDirX[dir] * piece->x(v) + kDirY[dir] * piece->y(v);
  }
  size_t PositionOf(uint32_t v) const;  // position of v in proj
  uint32_t Mid(uint32_t v) const;

  // Running minimum of the tie order. Caches the key of the current minimum
  // once a second vertex is offered, and its mid once it had to be computed.
  struct RunningMin {
    const TieOrder& tie_order;
    uint32_t vertex = kNone, mid = kUnset;
    int64_t key = 0;
    bool key_set = false;
    explicit RunningMin(const TieOrder& tie_order) : tie_order(tie_order) {}
    // u becomes the minimum if it precedes the current one. Must not be called
    // with the current minimum itself.
    void Offer(uint32_t u);
  };

 private:
  void FindMedian() const;
  uint64_t Before(size_t pos) const;  // weight of the positions before pos
};

// Labels before the slabs are marked: kUncuttable for non-core vertices (unless
// allow_all), kFree for all others.
parlay::sequence<uint8_t> BaseLabels(const PlanarPiece& piece, bool allow_all);

// The two edges that cross at virtual vertex x (num_real <= x < num_vertices).
// eb is kNone if only one edge passes through x.
inline void CrossingEdges(const PlanarPiece& piece, uint32_t x, uint32_t& ea,
                          uint32_t& eb) {
  ea = eb = kNone;
  for (uint32_t h = piece.rot_first[x]; h < piece.rot_first[x + 1]; h++) {
    uint32_t e = piece.seg_edge[piece.rot[h] >> 1];
    if (ea == kNone || ea == e) {
      ea = e;
    } else {
      eb = e;
    }
  }
}

// Claims a BFS slot (the level of a vertex or face) for level lev by
// compare-and-swap; none is the value of an unclaimed slot. Returns true if
// this call claimed it. All claimers of a slot in one round write the same
// level, and walls are read off the levels alone, so the outcome of the race
// does not affect the result.
inline bool ClaimLevel(uint32_t* slot, uint32_t none, uint32_t lev) {
  return *slot == none && __sync_bool_compare_and_swap(slot, none, lev);
}

// The same for a visited flag (0 -> 1).
inline bool ClaimFlag(uint8_t* flag) {
  return *flag == 0 &&
         __sync_bool_compare_and_swap(flag, uint8_t{0}, uint8_t{1});
}

enum RunKind : int { kWRun = 1, kERun = 2 };

// Calls on_free(kind, v) for every free vertex v of a W run (kind == kWRun) or
// an E run (kind == kERun), in the order of the outer-face walk. A vertex the
// walk visits twice is reported twice. Returns false if no terminal vertex lies
// on the outer face.
template <class F>
bool ForEachOuterRunVertex(const PlanarPiece& piece, const uint8_t* labels,
                           F&& on_free) {
  const uint32_t num_real = piece.num_real;
  const uint32_t walk_len = piece.face_first[piece.outer_face + 1] -
                            piece.face_first[piece.outer_face];
  const uint32_t* walk =
      piece.face_half_edges.begin() + piece.face_first[piece.outer_face];
  // Label at walk position i. Virtual and uncuttable vertices count as free.
  auto label_at = [&](uint32_t i) {
    uint32_t v = piece.Tail(walk[i]);
    return (v < num_real && labels[v] != kUncuttable)
               ? labels[v]
               : static_cast<uint8_t>(kFree);
  };
  // The walk is cyclic; read it starting at its first terminal position, so
  // that no run wraps around.
  uint32_t start = kNone;
  for (uint32_t i = 0; i < walk_len; i++) {
    if (label_at(i) != kFree) {
      start = i;
      break;
    }
  }
  if (start == kNone) {
    return false;
  }
  struct Run {
    uint8_t label;
    uint32_t begin, end;  // [begin, end) in rotated walk positions
  };
  std::vector<Run> runs;
  for (uint32_t i = 0; i < walk_len;) {
    uint8_t label = label_at((start + i) % walk_len);
    uint32_t j = i;
    while (j < walk_len && label_at((start + j) % walk_len) == label) {
      j++;
    }
    runs.push_back({label, i, j});
    i = j;
  }
  const size_t num_runs = runs.size();
  for (size_t r = 0; r < num_runs; r++) {
    if (runs[r].label != kFree) {
      continue;
    }
    uint8_t before = runs[(r + num_runs - 1) % num_runs].label;
    uint8_t after = runs[(r + 1) % num_runs].label;
    int kind = (before == kTerminalS && after == kTerminalT)   ? kWRun
               : (before == kTerminalT && after == kTerminalS) ? kERun
                                                               : 0;
    if (!kind) {
      continue;
    }
    for (uint32_t i = runs[r].begin; i < runs[r].end; i++) {
      uint32_t v = piece.Tail(walk[(start + i) % walk_len]);
      if (v >= num_real || labels[v] == kUncuttable) {
        continue;
      }
      on_free(kind, v);
    }
  }
  return true;
}

// Marks cand as a valid separator with sides of weight weight_a (the components
// with S vertices) and weight_b (those with T vertices). The components without
// terminals, of total weight rest, join the lighter side (side B on a tie).
// Sets side_a, side_b, ratio, ok and fail = kFailNone.
void AcceptSides(Candidate& cand, uint64_t weight_a, uint64_t weight_b,
                 uint64_t rest);

// Validates cand (labels, sep and k set) in parallel: computes the components
// of the piece minus cand.sep and either accepts the sides (AcceptSides) or
// sets fail = kFailInvalid.
void ValidateCandidate(const PlanarPiece& piece, Candidate& cand);

// Terminals of several nested slabs in one pass over the largest one. Slab j
// consists of the first slab_sizes[j] vertices of proj (the last ones if
// from_end). On return keep[j][i] tells whether the slab's i-th vertex,
// counted from that end of the order, belongs to its terminal, and
// terminal_sizes[j] is the size of the terminal; if no component of the slab
// touches the outer face, the size is 0 and keep[j] is empty.
// NestedTerminals runs on one thread, NestedTerminalsPar is parallel.
void NestedTerminals(const PlanarPiece& piece, ProjectionOrder proj,
                     bool from_end, const std::vector<uint32_t>& slab_sizes,
                     std::vector<parlay::sequence<uint8_t>>& keep,
                     std::vector<uint32_t>& terminal_sizes);
void NestedTerminalsPar(const PlanarPiece& piece, ProjectionOrder proj,
                        bool from_end, const std::vector<uint32_t>& slab_sizes,
                        std::vector<parlay::sequence<uint8_t>>& keep,
                        std::vector<uint32_t>& terminal_sizes);

// Parallel path, plain walls (only used with -tunnel 0).

// BFS state of one candidate in the lockstep BFS.
struct CandidateState {
  Candidate cand;
  // labels: Label per vertex. in_e_run, vertex_visited: flags per vertex.
  // face_visited: flag per face.
  parlay::sequence<uint8_t> labels, in_e_run, vertex_visited, face_visited;
  parlay::sequence<uint32_t> frontier;  // BFS frontier before the first round
  // hit: an E vertex the BFS reached (kNone: none yet). rounds: BFS rounds run
  // so far.
  uint32_t hit = kNone, rounds = 0;
  bool active = false;  // still searching
  // BFS round in which each vertex was reached (1: W run, 0: not reached).
  parlay::sequence<uint32_t> dist;
  std::vector<uint32_t> e_run;  // E-run vertices in walk order (may repeat)
  TieOrder tie_order;           // tie order of the candidate
};

// Computes the terminals, the W and E runs and the initial BFS state of the
// candidate (alpha, proj). Leaves state.active set unless state.cand.fail is.
void PrepareCandidate(const PlanarPiece& piece, double alpha,
                      ProjectionOrder proj, int dir, bool allow_all,
                      CandidateState& state);

// Runs the BFSs of all active candidates together, one round at a time over a
// common frontier, so that the rounds of all candidates parallelize as one.
// A candidate stops at its first E vertex, when its frontier runs empty
// (kFailNoWall), or once it has run twice as many rounds as the shortest wall
// found so far (kFailPruned).
void BfsLockstep(const PlanarPiece& piece,
                 std::vector<CandidateState*>& states);

// Reads the wall of a candidate off its BFS rounds after BfsLockstep: sets
// cand.sep and cand.k and moves the labels to cand.labels. The wall is not
// validated.
void FinishCandidate(const PlanarPiece& piece, CandidateState& state);

// The wall of a single candidate by a parallel BFS of its own (not validated).
Candidate PlainWall(const PlanarPiece& piece, double alpha,
                    ProjectionOrder proj, int dir, bool allow_all);

// Sequential path: small pieces, one thread per piece.

// A wall exists if S and T are both connected, touch the outer face and are not
// adjacent. Unless -if-fallback 1 is given, these rules handle the pieces where
// that fails; the counters say how often each rule fired.
//   precut      S and T touch (an S-T edge, or an S edge crossing a T edge):
//               one endpoint of each contact goes into the separator and the
//               wall is searched again. precut_ok counts the walls found
//   outer       a slab has no component on the outer face: its outermost
//               outer-face vertex becomes the terminal
//   unbalanced  tunneling: all valid walls miss the balance floor; the one
//               with the best ratio is taken
//   contact     every wall failed: the precut vertex of the most failed walls
//               becomes the separator of this level
//   generic     every wall failed without a contact: the vertex of largest
//               degree becomes the separator (generic_vertices: total size of
//               the pieces this happened on)
struct NoFallbackStats {
  StatCounter precut, precut_ok, outer, unbalanced, contact, generic,
      generic_vertices;
};
extern NoFallbackStats g_no_fallback_stats;

// Reusable buffers of the sequential path; one per sequential task.
struct SeqScratch {
  // Votes for the contact rule: how many failed walls of the current piece
  // precut each vertex.
  std::unordered_map<uint32_t, uint32_t> contact_votes;
  // labels: Label per vertex. in_e_run, vertex_visited, cut (in the wall):
  // flags per vertex. face_visited: per face.
  std::vector<uint8_t> labels, in_e_run, vertex_visited, face_visited, cut;
  // BFS frontiers and a DFS stack.
  std::vector<uint32_t> frontier, next_faces, next_vertices, stack;
  std::vector<uint32_t> vertex_dist;  // BFS round per vertex (0: not reached)
  parlay::sequence<uint32_t> prefix;  // weight prefix sums of the candidate
  TieOrder tie_order;                 // tie order of the candidate
  // Component of each vertex and vertex count of each component.
  std::vector<uint32_t> comp;
  std::vector<uint32_t> comp_size;
  // The best validated wall of the current piece so far (smallest ratio, then
  // smallest k) with its components. nd.cc reuses them for the split if that
  // wall wins.
  std::vector<uint32_t> best_comp, best_comp_size, best_sep;
  uint32_t best_num_comps = 0, best_k = 0;
  double best_ratio = kNoRatio;
};

// Sequential ValidateCandidate. Also updates the best-wall cache of scratch.
void ValidateSeq(const PlanarPiece& piece, Candidate& cand,
                 SeqScratch& scratch);

// The plain wall of candidate (alpha, proj) on one thread, not validated;
// cand.labels holds the labels on success. The BFS gives up with kFailPruned
// once the wall would need more than bound rounds.
Candidate PlainWallSeq(const PlanarPiece& piece, double alpha,
                       ProjectionOrder proj, int dir, bool allow_all,
                       uint32_t bound, SeqScratch& scratch);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_SEPARATOR_CANDIDATES_H_
