// Wall candidates (terms: see candidates.h): slab sizes, terminal components,
// the W / E runs, the plain wall BFS of the parallel path (all candidates in
// one lockstep BFS, or one candidate at a time) and of the sequential path, and
// the validation of a wall.
//
// Determinism: every BFS records only the round in which a vertex is reached,
// which does not depend on the thread schedule. The wall is then read off the
// rounds (TraceMid, BestHit), and every choice goes to the first vertex in the
// tie order (TieOrder). Union-find roots are always the smallest ids.
#include "src/separator/candidates.h"

#include <parlay/parallel.h>
#include <parlay/primitives.h>
#include <parlay/sequence.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "src/graph/embedding.h"
#include "src/separator/piece.h"
#include "src/util/common.h"
#include "src/util/params.h"

namespace planarcutter {

namespace {

// PlainWall: faces with more boundary vertices get a nested parallel loop.
constexpr uint32_t kBigFace = 2048;
// The block-parallel component searches work on blocks of this many vertex
// ids. Ids are Morton-ordered, so a block is spatially local.
constexpr uint32_t kIdBlock = 4096;

}  // namespace

// Slabs and labels.

uint32_t SlabSizeByCount(uint32_t num_real, double alpha) {
  uint32_t k = std::max<uint32_t>(1, static_cast<uint32_t>(alpha * num_real));
  if (2 * k >= num_real) {
    k = (num_real - 1) / 2;
  }
  return k;
}

void WeightedSlabSizes(uint32_t num_real,
                       const parlay::sequence<uint32_t>& prefix, uint32_t total,
                       double alpha, uint32_t& slab_s, uint32_t& slab_t) {
  const uint32_t need =
      std::max<uint32_t>(1, static_cast<uint32_t>(alpha * total));
  // The S-slab ends at the first position with at least `need` weight before
  // it; the T-slab starts at the last position with at least `need` weight
  // from it on, i.e. with at most total - need before it.
  const uint32_t end_s =
      std::lower_bound(prefix.begin(), prefix.end(), need) - prefix.begin();
  const uint32_t start_t =
      std::upper_bound(prefix.begin(), prefix.end(), total - need) -
      prefix.begin() - 1;
  const uint32_t count_s = std::max<uint32_t>(1, end_s);
  const uint32_t count_t = std::max<uint32_t>(1, num_real - start_t);
  if (count_s + count_t < num_real) {
    slab_s = count_s;
    slab_t = count_t;
  }
}

void SlabSizes(const PlanarPiece& piece, ProjectionOrder proj, double alpha,
               uint32_t& slab_s, uint32_t& slab_t, bool parallel,
               parlay::sequence<uint32_t>* prefix_out, uint64_t* total_out) {
  const uint32_t num_real = piece.num_real;
  slab_s = slab_t = SlabSizeByCount(num_real, alpha);
  if (g_vertex_weight.empty() || num_real < kWeightedSlabMinVertices) {
    if (prefix_out) {
      prefix_out->clear();
    }
    if (total_out) {
      *total_out = OrderWeight(piece, proj);
    }
    return;
  }
  auto weight_at = [&](uint32_t i) -> uint32_t {
    return g_vertex_weight[piece.gid[proj[i]]];
  };
  parlay::sequence<uint32_t> prefix;  // exclusive prefix sums along proj
  uint32_t total = 0;
  if (parallel) {
    auto scanned = parlay::scan(parlay::tabulate(num_real, weight_at));
    prefix = std::move(scanned.first);
    total = scanned.second;
  } else {
    prefix = parlay::sequence<uint32_t>::uninitialized(num_real);
    for (uint32_t i = 0; i < num_real; i++) {
      prefix[i] = total;
      total += weight_at(i);
    }
  }
  WeightedSlabSizes(num_real, prefix, total, alpha, slab_s, slab_t);
  if (total_out) {
    *total_out = total;
  }
  if (prefix_out) {
    *prefix_out = std::move(prefix);
  }
}

uint64_t OrderWeight(const PlanarPiece& piece, ProjectionOrder proj) {
  if (g_vertex_weight.empty()) {
    return proj.size();
  }
  uint64_t total = 0;
  for (uint32_t v : proj) {
    total += g_vertex_weight[piece.gid[v]];
  }
  return total;
}

void TieOrder::Init(const PlanarPiece& piece, ProjectionOrder proj, int dir,
                    const parlay::sequence<uint32_t>* prefix, uint64_t total) {
  InitRef(piece, proj, dir, prefix, total);
  FindMedian();  // while the full prefix sums are still at hand
  full_prefix = nullptr;
  if (prefix == nullptr || prefix->empty()) {
    return;
  }
  // Below this many checkpoints a parallel loop is not worth its overhead.
  constexpr size_t kSequentialCheckpoints = 4096;
  const parlay::sequence<uint32_t>& sums = *prefix;
  const size_t num_checkpoints = (proj.size() + kStride - 1) / kStride;
  if (num_checkpoints < kSequentialCheckpoints) {
    checkpoints = parlay::sequence<uint32_t>::uninitialized(num_checkpoints);
    for (size_t i = 0; i < num_checkpoints; i++) {
      checkpoints[i] = sums[i * kStride];
    }
  } else {
    checkpoints = parlay::tabulate(num_checkpoints,
                                   [&](size_t i) { return sums[i * kStride]; });
  }
}

void TieOrder::InitRef(const PlanarPiece& piece, ProjectionOrder proj, int dir,
                       const parlay::sequence<uint32_t>* prefix,
                       uint64_t total) {
  this->piece = &piece;
  this->proj = proj;
  this->dir = dir;
  this->total = total;
  checkpoints.clear();
  full_prefix = prefix && !prefix->empty() ? prefix->begin() : nullptr;
  ready = false;
}

uint64_t TieOrder::Before(size_t pos) const {
  if (g_vertex_weight.empty()) {
    return pos;
  }
  if (full_prefix) {
    return full_prefix[pos];
  }
  // The last checkpoint at or before pos, plus the weights from there on.
  size_t i = 0;
  uint64_t before = 0;
  if (!checkpoints.empty()) {
    i = pos / kStride * kStride;
    before = checkpoints[pos / kStride];
  }
  for (; i < pos; i++) {
    before += g_vertex_weight[piece->gid[proj[i]]];
  }
  return before;
}

void TieOrder::FindMedian() const {
  ready = true;
  const size_t n = proj.size();
  if (n == 0) {
    return;
  }
  if (g_vertex_weight.empty()) {
    median_pos = n / 2;  // the first p with 2p + 1 >= n
  } else if (full_prefix) {
    // Binary search, using 2 * before(p) + weight(p) = before(p) +
    // before(p + 1) with before(n) = total. The condition holds at n - 1.
    size_t lo = 0, hi = n - 1;
    while (lo < hi) {
      const size_t m = (lo + hi) / 2;
      const uint64_t next =
          m + 1 < n ? static_cast<uint64_t>(full_prefix[m + 1]) : total;
      if (static_cast<uint64_t>(full_prefix[m]) + next >= total) {
        hi = m;
      } else {
        lo = m + 1;
      }
    }
    median_pos = lo;
  } else {
    uint64_t before = 0;
    median_pos = n - 1;
    for (size_t p = 0; p < n; p++) {
      const uint64_t w = g_vertex_weight[piece->gid[proj[p]]];
      if (2 * before + w >= total) {
        median_pos = p;
        break;
      }
      before += w;
    }
  }
  median_key = Key(proj[median_pos]);
}

size_t TieOrder::PositionOf(uint32_t v) const {
  if (!ready) {
    FindMedian();
  }
  const size_t n = proj.size();
  const int64_t key = Key(v);
  // Gallop away from the median until the first position with a key >= `key`
  // is bracketed in [lo, hi], then binary search.
  size_t lo, hi;
  if (key <= median_key) {
    hi = median_pos;
    for (size_t step = 1;; step <<= 1) {
      if (step > hi) {
        lo = 0;
        break;
      }
      const size_t m = hi - step;
      if (Key(proj[m]) < key) {
        lo = m + 1;
        break;
      }
      hi = m;
    }
  } else {
    lo = median_pos + 1;
    for (size_t step = 1;; step <<= 1) {
      const size_t m = lo + step - 1;
      if (m >= n) {
        hi = n;
        break;
      }
      if (Key(proj[m]) >= key) {
        hi = m;
        break;
      }
      lo = m + 1;
    }
  }
  while (lo < hi) {
    const size_t m = (lo + hi) / 2;
    if (Key(proj[m]) < key) {
      lo = m + 1;
    } else {
      hi = m;
    }
  }
  while (lo < n && proj[lo] != v) {
    lo++;  // step over other vertices with the same key
  }
  return lo;
}

uint32_t TieOrder::Mid(uint32_t v) const {
  if (!ready) {
    FindMedian();
  }
  const uint64_t weight =
      g_vertex_weight.empty() ? 1 : g_vertex_weight[piece->gid[v]];
  const int64_t d = static_cast<int64_t>(2 * Before(PositionOf(v)) + weight) -
                    static_cast<int64_t>(total);
  return static_cast<uint32_t>(d < 0 ? -d : d);
}

void TieOrder::RunningMin::Offer(uint32_t u) {
  if (vertex == kNone) {
    vertex = u;
    key_set = false;
    mid = kUnset;
    return;
  }
  if (!tie_order.ready) {
    tie_order.FindMedian();
  }
  if (!key_set) {
    key = tie_order.Key(vertex);
    key_set = true;
  }
  const int64_t key_u = tie_order.Key(u);
  if (key_u != key) {
    // Strictly on the same side of the median, the key closer to the median
    // key comes first; no mid value is needed.
    const int64_t median = tie_order.median_key;
    const bool both_below = key_u < median && key < median;
    const bool both_above = key_u > median && key > median;
    if (both_below || both_above) {
      if (both_below ? key_u > key : key_u < key) {
        vertex = u;
        key = key_u;
        mid = kUnset;
      }
      return;
    }
  }
  if (mid == kUnset) {
    mid = tie_order.Mid(vertex);
  }
  const uint32_t mid_u = tie_order.Mid(u);
  if (mid_u < mid || (mid_u == mid && u < vertex)) {
    vertex = u;
    key = key_u;
    mid = mid_u;
  }
}

parlay::sequence<uint8_t> BaseLabels(const PlanarPiece& piece, bool allow_all) {
  parlay::sequence<uint8_t> labels(piece.num_vertices, kFree);
  if (!allow_all) {
    parlay::parallel_for(0, piece.num_real, [&](size_t v) {
      if (piece.NonCoreClass(v)) {
        labels[v] = kUncuttable;
      }
    });
  }
  return labels;
}

namespace {

// Collects the W and E runs of a labelled candidate. The W run goes to w_run
// in walk order without repeats, and is marked in in_w_run. The E run is
// marked in in_e_run and, if e_run is given, appended to it in walk order
// (repeats possible). Both flag arrays must be zero on entry. Returns
// kFailNone, kFailNoLabel or kFailNoRuns.
template <class WFlags, class EFlags>
int CollectRuns(const PlanarPiece& piece, const uint8_t* labels,
                WFlags& in_w_run, EFlags& in_e_run,
                std::vector<uint32_t>& w_run,
                std::vector<uint32_t>* e_run = nullptr) {
  bool any_e = false;
  if (!ForEachOuterRunVertex(piece, labels, [&](int kind, uint32_t v) {
        if (kind == kERun) {
          in_e_run[v] = 1;
          if (e_run) {
            e_run->push_back(v);
          }
          any_e = true;
        } else if (!in_w_run[v]) {
          in_w_run[v] = 1;
          w_run.push_back(v);
        }
      })) {
    return kFailNoLabel;
  }
  return (w_run.empty() || !any_e) ? kFailNoRuns : kFailNone;
}

}  // namespace

// Validation.

void AcceptSides(Candidate& cand, uint64_t weight_a, uint64_t weight_b,
                 uint64_t rest) {
  if (weight_a < weight_b) {
    weight_a += rest;
  } else {
    weight_b += rest;
  }
  cand.side_a = weight_a;
  cand.side_b = weight_b;
  cand.ok = true;
  cand.fail = kFailNone;
  cand.ratio =
      SeparatorRatio(cand.k, static_cast<double>(std::min(weight_a, weight_b)));
}

void ValidateCandidate(const PlanarPiece& piece, Candidate& cand) {
  const uint32_t num_real = piece.num_real;
  const parlay::sequence<uint8_t>& labels = cand.labels;
  parlay::sequence<uint8_t> cut(num_real, 0);
  for (uint32_t v : cand.sep) {
    cut[v] = 1;
  }
  UnionFind uf(num_real);
  parlay::parallel_for(0, piece.num_edges, [&](size_t e) {
    uint32_t a = piece.edge_u[e], b = piece.edge_v[e];
    if (!cut[a] && !cut[b]) {
      uf.Unite(a, b);
    }
  });
  parlay::sequence<uint32_t> comp_id, comp_size;
  auto active = parlay::tabulate(
      num_real, [&](uint32_t v) { return static_cast<uint8_t>(!cut[v]); });
  const uint32_t num_comps =
      LabelComponents(uf, num_real, active.begin(), comp_id, comp_size);
  // Classify each component by the terminals it holds: kFree (none),
  // kTerminalS, kTerminalT, or kBoth if the wall fails to separate S from T.
  constexpr uint8_t kBoth = 3;
  parlay::sequence<uint8_t> has_s(num_comps, 0), has_t(num_comps, 0);
  parlay::parallel_for(0, num_real, [&](size_t v) {
    if (cut[v]) {
      return;
    }
    if (labels[v] == kTerminalS) {
      has_s[comp_id[v]] = 1;
    } else if (labels[v] == kTerminalT) {
      has_t[comp_id[v]] = 1;
    }
  });
  auto comp_class = parlay::tabulate(num_comps, [&](uint32_t c) {
    return static_cast<uint8_t>(has_s[c] && has_t[c] ? kBoth
                                : has_s[c]           ? kTerminalS
                                : has_t[c]           ? kTerminalT
                                                     : kFree);
  });
  if (parlay::any_of(comp_class, [](uint8_t x) { return x == kBoth; })) {
    cand.fail = kFailInvalid;
    cand.ok = false;
    return;
  }
  auto weight_of_class = [&](uint8_t which) -> uint64_t {
    if (g_vertex_weight.empty()) {
      return parlay::reduce(parlay::tabulate(num_comps, [&](uint32_t c) {
        return comp_class[c] == which ? static_cast<uint64_t>(comp_size[c]) : 0;
      }));
    }
    return parlay::reduce(parlay::tabulate(num_real, [&](uint32_t v) {
      return (!cut[v] && comp_class[comp_id[v]] == which)
                 ? static_cast<uint64_t>(g_vertex_weight[piece.gid[v]])
                 : 0;
    }));
  };
  AcceptSides(cand, weight_of_class(kTerminalS), weight_of_class(kTerminalT),
              weight_of_class(kFree));
}

// Terminals.

namespace {

// Terminal of one slab, block-parallel version; see KeepTerminalComponent for
// the contract. A DFS inside each block of kIdBlock vertex ids forms groups, a
// union-find joins the groups across blocks, and a histogram counts the
// components. This scans the whole piece, but in id order and without
// contention on a single counter, so it scales to many threads.
uint32_t KeepTerminalComponentBlocks(const PlanarPiece& piece,
                                     parlay::sequence<uint8_t>& labels,
                                     ProjectionOrder proj, uint8_t label,
                                     uint32_t from, uint32_t to) {
  const uint32_t num_real = piece.num_real;
  const uint32_t num_blocks = (num_real + kIdBlock - 1) / kIdBlock;
  // Per slab vertex: the first vertex of its group inside its id block.
  parlay::sequence<uint32_t> block_root(num_real, kNone);
  parlay::parallel_for(
      0, num_blocks,
      [&](size_t block) {
        uint32_t begin = block * kIdBlock;
        uint32_t end = std::min(num_real, begin + kIdBlock);
        std::vector<uint32_t> stack;
        for (uint32_t s = begin; s < end; s++) {
          if (labels[s] != label || block_root[s] != kNone) {
            continue;
          }
          block_root[s] = s;
          stack.push_back(s);
          while (!stack.empty()) {
            uint32_t v = stack.back();
            stack.pop_back();
            for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1];
                 a++) {
              uint32_t w = piece.adj[a];
              if (w >= begin && w < end && labels[w] == label &&
                  block_root[w] == kNone) {
                block_root[w] = s;
                stack.push_back(w);
              }
            }
          }
        }
      },
      1);
  UnionFind uf(num_real);  // joins the groups along slab edges across blocks
  parlay::parallel_for(from, to, [&](size_t i) {
    uint32_t v = proj[i], block_v = v / kIdBlock;
    for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
      uint32_t w = piece.adj[a];
      if (w > v && labels[w] == label && w / kIdBlock != block_v) {
        uf.Unite(block_root[v], block_root[w]);
      }
    }
  });
  const uint32_t slab_size = to - from;
  auto root_of = parlay::tabulate(slab_size, [&](uint32_t i) {
    return uf.Find(block_root[proj[from + i]]);
  });
  auto outer_roots = parlay::remove_duplicates_ordered(
      parlay::map(parlay::filter(parlay::iota<uint32_t>(slab_size),
                                 [&](uint32_t i) {
                                   return static_cast<bool>(
                                       piece.on_outer[proj[from + i]]);
                                 }),
                  [&](uint32_t i) { return root_of[i]; }),
      std::less<uint32_t>());
  if (outer_roots.empty()) {
    return 0u;
  }
  auto sizes = parlay::histogram_by_key(root_of);  // (root, vertex count)
  uint32_t best_root = kNone;
  size_t best_size = 0;
  for (auto& [root, size] : sizes) {
    if (std::binary_search(outer_roots.begin(), outer_roots.end(), root) &&
        (size > best_size || (size == best_size && root < best_root))) {
      best_size = size;
      best_root = root;
    }
  }
  return parlay::reduce(parlay::tabulate(slab_size, [&](size_t i) {
    if (root_of[i] == best_root) {
      return 1u;
    }
    labels[proj[from + i]] = kFree;
    return 0u;
  }));
}

// Terminal of the slab proj[from, to), whose vertices are labelled `label`:
// keeps the largest component (by vertex count) that touches the outer face
// and relabels the other slab vertices kFree. Ties go to the component with
// the smaller root, i.e. the smaller smallest vertex. Returns the size of the
// terminal, or 0 if no component touches the outer face.
//
// On one worker and for small slabs this uses a union-find over the slab
// vertices alone and counts sequentially at the roots, which is the fastest
// way on one thread. With many threads the block version is faster.
uint32_t KeepTerminalComponent(const PlanarPiece& piece,
                               parlay::sequence<uint8_t>& labels,
                               ProjectionOrder proj, uint8_t label,
                               uint32_t from, uint32_t to) {
  if (parlay::num_workers() > 1 || to - from >= kBigSlab) {
    return KeepTerminalComponentBlocks(piece, labels, proj, label, from, to);
  }
  UnionFind uf(piece.num_real, UnionFind::NoInit{});
  parlay::parallel_for(from, to,
                       [&](size_t i) { uf.parent[proj[i]] = proj[i]; });
  parlay::parallel_for(from, to, [&](size_t i) {
    uint32_t v = proj[i];
    for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
      uint32_t w = piece.adj[a];
      if (w > v && labels[w] == label) {
        uf.Unite(v, w);
      }
    }
  });
  const uint32_t slab_size = to - from;
  auto root_of = parlay::tabulate(
      slab_size, [&](uint32_t i) { return uf.Find(proj[from + i]); });
  // Count at the roots, reusing the union-find array, which is no longer
  // needed: the low 31 bits hold the size, bit 31 says whether the component
  // touches the outer face.
  constexpr uint32_t kTouchFlag = 1u << 31;
  uint32_t* count = uf.parent.begin();
  for (uint32_t i = 0; i < slab_size; i++) {
    uint32_t v = proj[from + i];
    if (root_of[i] == v) {
      count[v] = 0;
    }
  }
  for (uint32_t i = 0; i < slab_size; i++) {
    uint32_t root = root_of[i];
    count[root]++;
    if (piece.on_outer[proj[from + i]]) {
      count[root] |= kTouchFlag;
    }
  }
  // The largest key (size << 32 | ~root) belongs to the largest touching
  // component, the one with the smaller root on a tie.
  uint64_t best_key = 0;
  for (uint32_t i = 0; i < slab_size; i++) {
    uint32_t v = proj[from + i];
    if (root_of[i] != v || !(count[v] & kTouchFlag)) {
      continue;
    }
    best_key = std::max(best_key,
                        (static_cast<uint64_t>(count[v] & ~kTouchFlag) << 32) |
                            static_cast<uint32_t>(~v));
  }
  if (best_key == 0) {
    return 0u;
  }
  const uint32_t best_root = ~static_cast<uint32_t>(best_key);
  return parlay::reduce(parlay::tabulate(slab_size, [&](size_t i) {
    if (root_of[i] == best_root) {
      return 1u;
    }
    labels[proj[from + i]] = kFree;
    return 0u;
  }));
}

// Common start of NestedTerminals and NestedTerminalsPar: clears the outputs
// and returns the slab indices sorted by slab size (stable).
std::vector<uint32_t> SlabsBySize(const std::vector<uint32_t>& slab_sizes,
                                  std::vector<parlay::sequence<uint8_t>>& keep,
                                  std::vector<uint32_t>& terminal_sizes) {
  const size_t num_slabs = slab_sizes.size();
  keep.assign(num_slabs, parlay::sequence<uint8_t>());
  terminal_sizes.assign(num_slabs, 0);
  std::vector<uint32_t> by_size(num_slabs);
  for (size_t j = 0; j < num_slabs; j++) {
    by_size[j] = j;
  }
  std::stable_sort(by_size.begin(), by_size.end(), [&](uint32_t a, uint32_t b) {
    return slab_sizes[a] < slab_sizes[b];
  });
  return by_size;
}

}  // namespace

// The vertices join one union-find in slab order, with min-id roots; a root
// carries the size of its component and whether it touches the outer face.
// The best component (most vertices among those touching the outer face, the
// smaller root on a tie) is kept up to date, and each slab is read off as soon
// as its last vertex has joined. This way the slab edges are scanned once
// rather than once per slab.
void NestedTerminals(const PlanarPiece& piece, ProjectionOrder proj,
                     bool from_end, const std::vector<uint32_t>& slab_sizes,
                     std::vector<parlay::sequence<uint8_t>>& keep,
                     std::vector<uint32_t>& terminal_sizes) {
  const uint32_t num_real = piece.num_real;
  const std::vector<uint32_t> by_size =
      SlabsBySize(slab_sizes, keep, terminal_sizes);
  const size_t num_slabs = slab_sizes.size();
  if (num_slabs == 0 || slab_sizes[by_size.back()] == 0) {
    return;
  }
  // The vertex at position i, counted from the slabs' end of the order.
  auto at = [&](uint32_t i) {
    return from_end ? proj[num_real - 1 - i] : proj[i];
  };
  // A phase is the step from one slab size to the next larger one. phase_of
  // holds the phase in which a vertex joined (0: not yet).
  parlay::sequence<uint8_t> phase_of(num_real, 0);
  auto parent = parlay::sequence<uint32_t>::uninitialized(num_real);
  auto comp_size = parlay::sequence<uint32_t>::uninitialized(num_real);
  auto touches = parlay::sequence<uint8_t>::uninitialized(num_real);
  auto find = [&](uint32_t x) {
    while (parent[x] != x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  };
  uint64_t best_key = 0;  // (size << 32 | ~root) of the best component so far
  uint32_t best_root = kNone;
  auto offer = [&](uint32_t root) {
    if (!touches[root]) {
      return;
    }
    uint64_t key = (static_cast<uint64_t>(comp_size[root]) << 32) |
                   static_cast<uint32_t>(~root);
    if (key > best_key) {
      best_key = key;
      best_root = root;
    }
  };
  uint32_t joined = 0;  // positions [0, joined) are in the union-find
  uint8_t phase = 0;
  for (size_t q = 0; q < num_slabs;) {
    const uint32_t size = slab_sizes[by_size[q]];
    if (size > joined) {
      phase++;
      for (uint32_t i = joined; i < size; i++) {
        uint32_t v = at(i);
        phase_of[v] = phase;
        parent[v] = v;
        comp_size[v] = 1;
        touches[v] = piece.on_outer[v];
        offer(v);
      }
      for (uint32_t i = joined; i < size; i++) {
        uint32_t v = at(i);
        for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
          uint32_t w = piece.adj[a];
          uint8_t phase_w = phase_of[w];
          // Skip neighbours outside the slab, and edges inside this phase
          // that were already handled from their smaller end.
          if (!phase_w || (phase_w == phase && w < v)) {
            continue;
          }
          uint32_t x = find(v), y = find(w);
          if (x == y) {
            continue;
          }
          if (x < y) {
            std::swap(x, y);
          }
          parent[x] = y;
          comp_size[y] += comp_size[x];
          touches[y] |= touches[x];
          offer(y);
        }
      }
      joined = size;
    }
    // Read off all slabs of this size.
    for (; q < num_slabs && slab_sizes[by_size[q]] == size; q++) {
      const uint32_t j = by_size[q];
      if (best_key == 0) {
        continue;
      }
      keep[j] = parlay::sequence<uint8_t>::uninitialized(size);
      for (uint32_t i = 0; i < size; i++) {
        keep[j][i] = find(at(i)) == best_root;
      }
      terminal_sizes[j] = comp_size[best_root];
    }
  }
}

namespace {

// One phase of NestedTerminalsPar: the vertices at positions [from, to) of the
// order join. Inside each id block, a DFS from the new vertices (smallest
// first) over new vertices forms groups; block_root is the smallest vertex of
// a group. A new vertex next to an older vertex of its block unites its group
// with that vertex's group, and slab edges across blocks are united directly.
void JoinPhasePar(const PlanarPiece& piece, ProjectionOrder proj, bool from_end,
                  uint32_t from, uint32_t to, uint8_t phase,
                  parlay::sequence<uint8_t>& phase_of,
                  parlay::sequence<uint32_t>& block_root, UnionFind& uf) {
  const uint32_t num_real = piece.num_real;
  const uint32_t num_blocks = (num_real + kIdBlock - 1) / kIdBlock;
  auto at = [&](uint32_t i) {
    return from_end ? proj[num_real - 1 - i] : proj[i];
  };
  parlay::parallel_for(from, to, [&](size_t i) {
    uint32_t v = at(i);
    phase_of[v] = phase;
    block_root[v] = kNone;
    uf.parent[v] = v;
  });
  parlay::parallel_for(
      0, num_blocks,
      [&](size_t block) {
        uint32_t begin = block * kIdBlock;
        uint32_t end = std::min(num_real, begin + kIdBlock);
        std::vector<uint32_t> stack;
        for (uint32_t s = begin; s < end; s++) {
          if (phase_of[s] != phase || block_root[s] != kNone) {
            continue;
          }
          block_root[s] = s;
          stack.push_back(s);
          while (!stack.empty()) {
            uint32_t v = stack.back();
            stack.pop_back();
            for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1];
                 a++) {
              uint32_t w = piece.adj[a];
              if (w < begin || w >= end) {
                continue;
              }
              uint8_t phase_w = phase_of[w];
              if (phase_w == phase) {
                if (block_root[w] == kNone) {
                  block_root[w] = s;
                  stack.push_back(w);
                }
              } else if (phase_w) {
                uf.Unite(s, block_root[w]);
              }
            }
          }
        }
      },
      1);
  parlay::parallel_for(from, to, [&](size_t i) {
    uint32_t v = at(i), block_v = v / kIdBlock;
    for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
      uint32_t w = piece.adj[a];
      if (w / kIdBlock == block_v) {
        continue;
      }
      uint8_t phase_w = phase_of[w];
      if (phase_w && (phase_w < phase || w > v)) {
        uf.Unite(block_root[v], block_root[w]);
      }
    }
  });
}

// Read-off step of NestedTerminalsPar. Sets root_of for every slab vertex and
// returns the key (size << 32 | ~root) of the best component: most vertices
// among those touching the outer face, the smaller root on a tie; 0 if no
// component touches the outer face.
//
// Roots that touch the outer face are marked from the outer-face vertices, and
// only the vertices of marked roots are counted. Each id block counts into a
// small table of its own (ids are spatially local, so a block sees few roots),
// with a spill list for the rest; the tables are then merged by one sort.
// Counting per block avoids contention on the root of the big component.
// `marked` must be zero on entry and is zero again on return.
uint64_t BestOuterComponentPar(uint32_t num_real,
                               const parlay::sequence<uint32_t>& outer_vertices,
                               const parlay::sequence<uint8_t>& phase_of,
                               const parlay::sequence<uint32_t>& block_root,
                               UnionFind& uf, parlay::sequence<uint8_t>& marked,
                               parlay::sequence<uint32_t>& root_of) {
  using RootCount = std::pair<uint32_t, uint32_t>;  // (root, vertex count)
  constexpr uint32_t kTableSize = 8;                // table entries per block
  const uint32_t num_blocks = (num_real + kIdBlock - 1) / kIdBlock;
  parlay::parallel_for(0, outer_vertices.size(), [&](size_t i) {
    uint32_t v = outer_vertices[i];
    if (phase_of[v]) {
      __atomic_store_n(&marked[uf.Find(block_root[v])], uint8_t{1},
                       __ATOMIC_RELAXED);
    }
  });
  parlay::sequence<RootCount> table(num_blocks * kTableSize);
  parlay::sequence<uint32_t> used(num_blocks, 0);
  std::vector<std::vector<RootCount>> spill(num_blocks);
  parlay::parallel_for(
      0, num_blocks,
      [&](size_t block) {
        const uint32_t begin = block * kIdBlock;
        const uint32_t end = std::min(num_real, begin + kIdBlock);
        RootCount* slots = &table[block * kTableSize];
        uint32_t num_slots = 0;
        for (uint32_t v = begin; v < end; v++) {
          if (!phase_of[v]) {
            continue;
          }
          const uint32_t root = uf.Find(block_root[v]);
          root_of[v] = root;
          if (!marked[root]) {
            continue;
          }
          uint32_t t = 0;
          while (t < num_slots && slots[t].first != root) {
            t++;
          }
          if (t < num_slots) {
            slots[t].second++;
            continue;
          }
          if (num_slots < kTableSize) {
            slots[num_slots++] = {root, 1};
            continue;
          }
          bool found = false;
          for (RootCount& entry : spill[block]) {
            if (entry.first == root) {
              entry.second++;
              found = true;
              break;
            }
          }
          if (!found) {
            spill[block].push_back({root, 1});
          }
        }
        used[block] = num_slots;
      },
      1);
  std::vector<RootCount> counts;
  for (uint32_t block = 0; block < num_blocks; block++) {
    for (uint32_t t = 0; t < used[block]; t++) {
      counts.push_back(table[block * kTableSize + t]);
    }
    for (RootCount& entry : spill[block]) {
      counts.push_back(entry);
    }
  }
  std::sort(counts.begin(), counts.end());
  uint64_t best_key = 0;
  for (size_t i = 0; i < counts.size();) {
    size_t j = i;
    uint64_t size = 0;
    while (j < counts.size() && counts[j].first == counts[i].first) {
      size += counts[j++].second;
    }
    best_key = std::max(best_key,
                        (size << 32) | static_cast<uint32_t>(~counts[i].first));
    i = j;
  }
  parlay::parallel_for(0, outer_vertices.size(), [&](size_t i) {
    uint32_t v = outer_vertices[i];
    if (phase_of[v]) {
      marked[root_of[v]] = 0;
    }
  });
  return best_key;
}

}  // namespace

// Phase by phase (one per distinct slab size), the new vertices join
// (JoinPhasePar) and the slabs of that size are read off
// (BestOuterComponentPar).
void NestedTerminalsPar(const PlanarPiece& piece, ProjectionOrder proj,
                        bool from_end, const std::vector<uint32_t>& slab_sizes,
                        std::vector<parlay::sequence<uint8_t>>& keep,
                        std::vector<uint32_t>& terminal_sizes) {
  const uint32_t num_real = piece.num_real;
  const std::vector<uint32_t> by_size =
      SlabsBySize(slab_sizes, keep, terminal_sizes);
  const size_t num_slabs = slab_sizes.size();
  if (num_slabs == 0 || slab_sizes[by_size.back()] == 0) {
    return;
  }
  auto at = [&](uint32_t i) {
    return from_end ? proj[num_real - 1 - i] : proj[i];
  };
  // The phase in which a vertex joined (0: not yet).
  parlay::sequence<uint8_t> phase_of(num_real, 0);
  auto block_root = parlay::sequence<uint32_t>::uninitialized(num_real);
  UnionFind uf(num_real, UnionFind::NoInit{});
  const uint32_t outer_begin = piece.face_first[piece.outer_face];
  const uint32_t outer_end = piece.face_first[piece.outer_face + 1];
  // The real vertices of the outer face (may repeat).
  const parlay::sequence<uint32_t> outer_vertices = parlay::filter(
      parlay::delayed_tabulate(outer_end - outer_begin,
                               [&](uint32_t i) {
                                 return piece.Tail(
                                     piece.face_half_edges[outer_begin + i]);
                               }),
      [&](uint32_t v) { return v < num_real; });
  // Root of each slab vertex, set anew by every read-off.
  auto root_of = parlay::sequence<uint32_t>::uninitialized(num_real);
  // Scratch flags of the read-off.
  parlay::sequence<uint8_t> marked(num_real, 0);
  uint32_t joined = 0;  // positions [0, joined) are in the union-find
  uint8_t phase = 0;
  for (size_t q = 0; q < num_slabs;) {
    const uint32_t size = slab_sizes[by_size[q]];
    if (size > joined) {
      JoinPhasePar(piece, proj, from_end, joined, size, ++phase, phase_of,
                   block_root, uf);
      joined = size;
    }
    const uint64_t best_key = BestOuterComponentPar(
        num_real, outer_vertices, phase_of, block_root, uf, marked, root_of);
    const uint32_t best_root =
        best_key ? ~static_cast<uint32_t>(best_key) : kNone;
    const uint32_t best_size = static_cast<uint32_t>(best_key >> 32);
    // Slabs of equal size share one keep array: computed for the first, copied
    // for the others.
    const size_t first = q;
    for (; q < num_slabs && slab_sizes[by_size[q]] == size; q++) {
      if (best_root == kNone) {
        continue;
      }
      const uint32_t j = by_size[q];
      if (q == first) {
        keep[j] = parlay::tabulate(size, [&](uint32_t i) {
          return static_cast<uint8_t>(root_of[at(i)] == best_root);
        });
      } else {
        keep[j] = keep[by_size[first]];
      }
      terminal_sizes[j] = best_size;
    }
  }
}

namespace {

// Labels of candidate (alpha, proj): the base labels, then kTerminalS on the
// S-slab and kTerminalT on the T-slab, of which only the terminal components
// keep their label. Returns false with cand.fail = kFailTerminal if a slab
// has no terminal. prefix and total receive the weight prefix sums and the
// total weight of the order (see SlabSizes).
bool LabelTerminals(const PlanarPiece& piece, double alpha,
                    ProjectionOrder proj, bool allow_all,
                    parlay::sequence<uint8_t>& labels, Candidate& cand,
                    parlay::sequence<uint32_t>* prefix, uint64_t* total) {
  const uint32_t num_real = piece.num_real;
  uint32_t slab_s, slab_t;
  SlabSizes(piece, proj, alpha, slab_s, slab_t, true, prefix, total);
  labels = BaseLabels(piece, allow_all);
  parlay::parallel_for(0, slab_s,
                       [&](size_t i) { labels[proj[i]] = kTerminalS; });
  parlay::parallel_for(0, slab_t, [&](size_t i) {
    labels[proj[num_real - 1 - i]] = kTerminalT;
  });
  const uint32_t terminal_size_s =
      KeepTerminalComponent(piece, labels, proj, kTerminalS, 0, slab_s);
  const uint32_t terminal_size_t = KeepTerminalComponent(
      piece, labels, proj, kTerminalT, num_real - slab_t, num_real);
  if (terminal_size_s == 0 || terminal_size_t == 0) {
    cand.fail = kFailTerminal;
    return false;
  }
  return true;
}

// Reading a wall off the BFS rounds.

// Traces the wall back from the E vertex hit. dist[v] is the BFS round of v
// (1: W run, 0: not reached). Each step moves to a vertex one round earlier
// that shares an inner face with the current vertex; among all of those, i.e.
// all vertices the BFS could have come from, it takes the first in the tie
// order. face_ok(f, d) may return false for faces that cannot hold such a
// vertex for a vertex of round d; it only saves work.
template <class Dist, class FaceOk>
parlay::sequence<uint32_t> TraceMid(const PlanarPiece& piece, uint32_t hit,
                                    const Dist& dist, const TieOrder& tie_order,
                                    FaceOk&& face_ok) {
  std::vector<uint32_t> wall;
  for (uint32_t v = hit;;) {
    wall.push_back(v);
    if (dist[v] <= 1) {
      break;
    }
    TieOrder::RunningMin best(tie_order);
    for (uint32_t i = piece.rot_first[v]; i < piece.rot_first[v + 1]; i++) {
      const uint32_t f = piece.face[piece.rot[i]];
      if (f == piece.outer_face || !face_ok(f, dist[v])) {
        continue;
      }
      for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1]; j++) {
        const uint32_t u = piece.Tail(piece.face_half_edges[j]);
        if (dist[u] + 1 == dist[v] && u != best.vertex) {
          best.Offer(u);
        }
      }
    }
    if (best.vertex == kNone) {
      break;
    }
    v = best.vertex;
  }
  return parlay::sequence<uint32_t>(wall.begin(), wall.end());
}

template <class Dist>
parlay::sequence<uint32_t> TraceMid(const PlanarPiece& piece, uint32_t hit,
                                    const Dist& dist,
                                    const TieOrder& tie_order) {
  return TraceMid(piece, hit, dist, tie_order,
                  [](uint32_t, uint32_t) { return true; });
}

// Of the E-run vertices reached in the same round as hit, the first in the tie
// order.
template <class Dist>
uint32_t BestHit(uint32_t hit, const Dist& dist,
                 const std::vector<uint32_t>& e_run,
                 const TieOrder& tie_order) {
  const uint32_t round = dist[hit];
  TieOrder::RunningMin best(tie_order);
  best.Offer(hit);
  for (uint32_t v : e_run) {
    if (dist[v] == round && v != best.vertex) {
      best.Offer(v);
    }
  }
  return best.vertex;
}

}  // namespace

// Plain walls, parallel path.

void PrepareCandidate(const PlanarPiece& piece, double alpha,
                      ProjectionOrder proj, int dir, bool allow_all,
                      CandidateState& state) {
  Candidate& cand = state.cand;
  parlay::sequence<uint32_t> prefix;
  uint64_t total = 0;
  if (!LabelTerminals(piece, alpha, proj, allow_all, state.labels, cand,
                      &prefix, &total)) {
    return;
  }
  const uint32_t num_vertices = piece.num_vertices;
  state.in_e_run = parlay::sequence<uint8_t>(num_vertices, 0);
  // CollectRuns marks the W run as visited.
  state.vertex_visited = parlay::sequence<uint8_t>(num_vertices, 0);
  std::vector<uint32_t> w_run;
  cand.fail = CollectRuns(piece, state.labels.begin(), state.vertex_visited,
                          state.in_e_run, w_run, &state.e_run);
  if (cand.fail) {
    return;
  }
  state.face_visited = parlay::sequence<uint8_t>(piece.num_faces, 0);
  state.frontier = parlay::sequence<uint32_t>(w_run.begin(), w_run.end());
  state.tie_order.Init(piece, proj, dir, &prefix, total);
  state.dist = parlay::sequence<uint32_t>(num_vertices, 0);
  for (uint32_t v : w_run) {
    state.dist[v] = 1;
  }
  // A W vertex that is also an E vertex is a wall of one vertex.
  for (uint32_t v : state.frontier) {
    if (state.in_e_run[v] && v < state.hit) {
      state.hit = v;
    }
  }
  state.rounds = 1;
  state.active = true;
}

namespace {

// Items of the lockstep frontier: (candidate index, vertex).
uint64_t LockstepItem(uint32_t cand, uint32_t v) {
  return (static_cast<uint64_t>(cand) << 32) | v;
}
uint32_t ItemCandidate(uint64_t item) {
  return static_cast<uint32_t>(item >> 32);
}
uint32_t ItemVertex(uint64_t item) { return static_cast<uint32_t>(item); }

// The frontiers of all active candidates, concatenated in candidate order.
parlay::sequence<uint64_t> InitialLockstepFrontier(
    const std::vector<CandidateState*>& states) {
  size_t total = 0;
  for (const CandidateState* state : states) {
    if (state->active) {
      total += state->frontier.size();
    }
  }
  auto frontier = parlay::sequence<uint64_t>::uninitialized(total);
  size_t out = 0;
  for (size_t c = 0; c < states.size(); c++) {
    if (states[c]->active) {
      for (uint32_t v : states[c]->frontier) {
        frontier[out++] = LockstepItem(c, v);
      }
    }
  }
  return frontier;
}

// End of a lockstep round: counts the round for every active candidate and
// deactivates those that are done. `next` is the new frontier and min_rounds
// the number of rounds of the shortest wall found before this round (kNone:
// none). Returns true if a candidate was deactivated.
bool StopFinishedCandidates(const std::vector<CandidateState*>& states,
                            const parlay::sequence<uint64_t>& next,
                            uint32_t min_rounds) {
  const size_t num_cands = states.size();
  parlay::sequence<size_t> pushed(num_cands, 0);  // new items per candidate
  if (!next.empty()) {
    pushed = parlay::histogram_by_index(
        parlay::map(next, [&](uint64_t item) { return ItemCandidate(item); }),
        num_cands);
  }
  bool changed = false;
  for (size_t c = 0; c < num_cands; c++) {
    CandidateState& state = *states[c];
    if (!state.active) {
      continue;
    }
    state.rounds++;
    if (state.hit != kNone) {
      state.active = false;
      changed = true;
    } else if (pushed[c] == 0) {
      state.active = false;
      state.cand.fail = kFailNoWall;
      changed = true;
    } else if (min_rounds != kNone && state.rounds >= 2 * min_rounds) {
      state.active = false;
      state.cand.fail = kFailPruned;
      changed = true;
    }
  }
  return changed;
}

}  // namespace

// Faces and vertices are claimed by compare-and-swap, so each vertex enters
// the frontier once. Which frontier item claims a face or vertex depends on
// the schedule, but the set claimed in a round does not.
void BfsLockstep(const PlanarPiece& piece,
                 std::vector<CandidateState*>& states) {
  const uint32_t num_real = piece.num_real;
  for (CandidateState* state : states) {
    if (state->active && state->hit != kNone) {
      state->active = false;  // a wall of one vertex
    }
  }
  parlay::sequence<uint64_t> frontier = InitialLockstepFrontier(states);
  while (!frontier.empty()) {
    uint32_t min_rounds = kNone;  // rounds of the shortest wall found so far
    for (const CandidateState* state : states) {
      if (!state->active && state->hit != kNone) {
        min_rounds = std::min(min_rounds, state->rounds);
      }
    }
    // An item claims the unvisited inner faces of its vertex; the claimer of a
    // face claims and pushes the free unvisited vertices on its boundary.
    parlay::sequence<uint64_t> next = ExpandFrontier<uint64_t>(
        frontier, [&](uint64_t item, parlay::sequence<uint64_t>& out) {
          const uint32_t c = ItemCandidate(item), v = ItemVertex(item);
          CandidateState& state = *states[c];
          for (uint32_t i = piece.rot_first[v]; i < piece.rot_first[v + 1];
               i++) {
            uint32_t f = piece.face[piece.rot[i]];
            if (f == piece.outer_face || !ClaimFlag(&state.face_visited[f])) {
              continue;
            }
            for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1];
                 j++) {
              uint32_t w = piece.Tail(piece.face_half_edges[j]);
              if (w >= num_real || state.labels[w] != kFree ||
                  !ClaimFlag(&state.vertex_visited[w])) {
                continue;
              }
              state.dist[w] = state.rounds + 1;
              out.push_back(LockstepItem(c, w));
              if (state.in_e_run[w]) {
                // Any E vertex of the round will do: FinishCandidate picks
                // the wall's end among all of them.
                __atomic_store_n(&state.hit, w, __ATOMIC_RELAXED);
              }
            }
          }
        });
    if (StopFinishedCandidates(states, next, min_rounds)) {
      next = parlay::filter(next, [&](uint64_t item) {
        return states[ItemCandidate(item)]->active;
      });
    }
    frontier = std::move(next);
  }
}

void FinishCandidate(const PlanarPiece& piece, CandidateState& state) {
  Candidate& cand = state.cand;
  if (cand.fail) {
    return;
  }
  if (state.hit == kNone) {
    cand.fail = kFailNoWall;
    return;
  }
  cand.sep = TraceMid(
      piece, BestHit(state.hit, state.dist, state.e_run, state.tie_order),
      state.dist, state.tie_order);
  cand.k = cand.sep.size();
  cand.labels = std::move(state.labels);
}

namespace {

// Helper of PlainWall. The entries of `next` with `flag` set are the big faces
// claimed in this round. Removes them from `next`, calls visit_vertex(w) for
// each of their boundary vertices in a nested parallel loop, and appends the
// vertices for which it returned true.
template <class Visit>
void ExpandBigFaces(const PlanarPiece& piece, parlay::sequence<uint32_t>& next,
                    uint32_t flag, Visit&& visit_vertex) {
  parlay::sequence<uint32_t> big_faces =
      parlay::filter(next, [&](uint32_t x) { return (x & flag) != 0; });
  if (big_faces.empty()) {
    return;
  }
  next = parlay::filter(next, [&](uint32_t x) { return (x & flag) == 0; });
  for (auto& f : big_faces) {
    f &= ~flag;
  }
  auto [offset, total] =
      parlay::scan(parlay::tabulate(big_faces.size(), [&](size_t i) {
        uint32_t f = big_faces[i];
        return piece.face_first[f + 1] - piece.face_first[f];
      }));
  // Per boundary position: the vertex if this visit discovered it, else kNone.
  parlay::sequence<uint32_t> found(total);
  parlay::parallel_for(
      0, big_faces.size(),
      [&](size_t i) {
        uint32_t f = big_faces[i], out = offset[i];
        uint32_t begin = piece.face_first[f];
        parlay::parallel_for(
            begin, piece.face_first[f + 1],
            [&](size_t j) {
              uint32_t w = piece.Tail(piece.face_half_edges[j]);
              found[out + (j - begin)] = visit_vertex(w) ? w : kNone;
            },
            kBigFace);
      },
      1);
  next = parlay::append(
      next, parlay::filter(found, [](uint32_t w) { return w != kNone; }));
}

}  // namespace

// A layered BFS of one candidate. Here vertex_round / face_round hold the
// round in which a vertex / face was claimed (0: not yet).
Candidate PlainWall(const PlanarPiece& piece, double alpha,
                    ProjectionOrder proj, int dir, bool allow_all) {
  Candidate cand;
  parlay::sequence<uint8_t> labels;
  parlay::sequence<uint32_t> prefix;
  uint64_t total = 0;
  if (!LabelTerminals(piece, alpha, proj, allow_all, labels, cand, &prefix,
                      &total)) {
    return cand;
  }
  const uint32_t num_real = piece.num_real, num_vertices = piece.num_vertices;
  parlay::sequence<uint32_t> vertex_round(num_vertices, 0);
  parlay::sequence<uint8_t> in_e_run(num_vertices, 0);
  std::vector<uint32_t> w_run, e_run;
  // CollectRuns gives the W run round 1.
  cand.fail =
      CollectRuns(piece, labels.begin(), vertex_round, in_e_run, w_run, &e_run);
  if (cand.fail) {
    return cand;
  }
  parlay::sequence<uint32_t> face_round(piece.num_faces, 0);
  parlay::sequence<uint32_t> frontier(w_run.begin(), w_run.end());
  uint32_t hit = kNone;
  for (uint32_t v : frontier) {
    if (in_e_run[v] && v < hit) {
      hit = v;
    }
  }
  // Marks a big face among the vertices that ExpandFrontier returns.
  constexpr uint32_t kFaceFlag = 0x80000000u;
  for (uint32_t round = 1; hit == kNone; round++) {
    uint32_t round_hit = kNone;
    // Returns true if this call discovered w.
    auto visit_vertex = [&](uint32_t w) {
      if (w >= num_real || labels[w] != kFree ||
          !ClaimLevel(&vertex_round[w], 0, round + 1)) {
        return false;
      }
      if (in_e_run[w]) {
        // Any E vertex of the round will do: BestHit picks among all of them.
        __atomic_store_n(&round_hit, w, __ATOMIC_RELAXED);
      }
      return true;
    };
    parlay::sequence<uint32_t> next = ExpandFrontier<uint32_t>(
        frontier, [&](uint32_t v, parlay::sequence<uint32_t>& out) {
          for (uint32_t i = piece.rot_first[v]; i < piece.rot_first[v + 1];
               i++) {
            uint32_t f = piece.face[piece.rot[i]];
            if (f == piece.outer_face) {
              continue;
            }
            if (!ClaimLevel(&face_round[f], 0, round)) {
              continue;
            }
            if (piece.face_first[f + 1] - piece.face_first[f] > kBigFace) {
              out.push_back(f | kFaceFlag);  // left to ExpandBigFaces
              continue;
            }
            for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1];
                 j++) {
              uint32_t w = piece.Tail(piece.face_half_edges[j]);
              if (visit_vertex(w)) {
                out.push_back(w);
              }
            }
          }
        });
    ExpandBigFaces(piece, next, kFaceFlag, visit_vertex);
    frontier = std::move(next);
    if (frontier.empty()) {
      cand.fail = kFailNoWall;
      return cand;
    }
    hit = round_hit;
  }
  TieOrder tie_order;
  tie_order.Init(piece, proj, dir, &prefix, total);
  // A vertex of round d was reached through a face claimed in round d - 1.
  cand.sep = TraceMid(piece, BestHit(hit, vertex_round, e_run, tie_order),
                      vertex_round, tie_order, [&](uint32_t f, uint32_t d) {
                        return face_round[f] + 1 == d;
                      });
  cand.k = cand.sep.size();
  cand.labels = std::move(labels);
  return cand;
}

// Sequential path.

NoFallbackStats g_no_fallback_stats;

void ValidateSeq(const PlanarPiece& piece, Candidate& cand,
                 SeqScratch& scratch) {
  const uint32_t num_real = piece.num_real;
  const parlay::sequence<uint8_t>& labels = cand.labels;
  auto& cut = scratch.cut;
  cut.assign(num_real, 0);
  for (uint32_t v : cand.sep) {
    cut[v] = 1;
  }
  auto& comp = scratch.comp;
  comp.assign(num_real, kNone);
  auto& stack = scratch.stack;
  stack.clear();
  auto& comp_size = scratch.comp_size;
  comp_size.clear();
  uint32_t num_comps = 0;
  // Weights of the components with S vertices, with T vertices, with neither.
  uint64_t weight_a = 0, weight_b = 0, rest = 0;
  bool valid = true;
  // A DFS from every vertex not reached yet finds one component.
  for (uint32_t s = 0; s < num_real && valid; s++) {
    if (cut[s] || comp[s] != kNone) {
      continue;
    }
    const uint32_t c = num_comps++;
    uint64_t size = 0, weight = 0;
    bool has_s = false, has_t = false;
    stack.push_back(s);
    comp[s] = c;
    while (!stack.empty()) {
      uint32_t v = stack.back();
      stack.pop_back();
      size++;
      weight += WeightOf(piece.gid[v]);
      has_s |= labels[v] == kTerminalS;
      has_t |= labels[v] == kTerminalT;
      for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
        uint32_t w = piece.adj[a];
        if (!cut[w] && comp[w] == kNone) {
          comp[w] = c;
          stack.push_back(w);
        }
      }
    }
    if (has_s && has_t) {
      valid = false;
    } else if (has_s) {
      weight_a += weight;
    } else if (has_t) {
      weight_b += weight;
    } else {
      rest += weight;
    }
    comp_size.push_back(size);
  }
  if (!valid) {
    cand.fail = kFailInvalid;
    return;
  }
  AcceptSides(cand, weight_a, weight_b, rest);
  // The best wall so far: keep its components. The swap leaves the previous
  // best in the scratch buffers, which the next validation overwrites.
  if (cand.ratio < scratch.best_ratio ||
      (cand.ratio == scratch.best_ratio && cand.k < scratch.best_k)) {
    scratch.best_ratio = cand.ratio;
    scratch.best_k = cand.k;
    scratch.best_num_comps = num_comps;
    std::swap(scratch.comp, scratch.best_comp);
    std::swap(scratch.comp_size, scratch.best_comp_size);
    scratch.best_sep.assign(cand.sep.begin(), cand.sep.end());
  }
}

namespace {

// Sequential layered BFS from the W run until an E vertex is reached. On entry
// scratch.frontier holds the W run, already marked in scratch.vertex_visited,
// and scratch.tie_order the tie order. On success cand.sep and cand.k hold the
// wall. Returns false with cand.fail = kFailNoWall if E cannot be reached, or
// kFailPruned once the BFS would need more than bound rounds.
bool BfsSeq(const PlanarPiece& piece, const std::vector<uint8_t>& labels,
            Candidate& cand, uint32_t bound, SeqScratch& scratch) {
  const uint32_t num_real = piece.num_real, num_vertices = piece.num_vertices;
  auto& vertex_visited = scratch.vertex_visited;
  auto& in_e_run = scratch.in_e_run;
  auto& face_tag = scratch.face_visited;
  face_tag.assign(piece.num_faces, 0);
  auto& dist = scratch.vertex_dist;
  auto& frontier = scratch.frontier;
  auto& next_faces = scratch.next_faces;
  auto& next_vertices = scratch.next_vertices;
  dist.assign(num_vertices, 0);
  for (uint32_t v : frontier) {
    dist[v] = 1;
  }
  // A face is tagged with the round in which it was entered, reduced to
  // 1..255 so that it fits a byte (0: not entered).
  auto tag_of_round = [](uint32_t round) {
    return static_cast<uint8_t>((round - 1) % 255 + 1);
  };
  uint32_t rounds = 1, hit = kNone;
  for (;;) {
    TieOrder::RunningMin best(scratch.tie_order);
    for (uint32_t v : frontier) {
      if (in_e_run[v]) {
        best.Offer(v);
      }
    }
    hit = best.vertex;
    if (hit != kNone) {
      break;
    }
    next_faces.clear();
    next_vertices.clear();
    const uint8_t tag = tag_of_round(rounds);
    for (uint32_t v : frontier) {
      for (uint32_t i = piece.rot_first[v]; i < piece.rot_first[v + 1]; i++) {
        uint32_t f = piece.face[piece.rot[i]];
        if (f == piece.outer_face || face_tag[f]) {
          continue;
        }
        face_tag[f] = tag;
        next_faces.push_back(f);
      }
    }
    for (uint32_t f : next_faces) {
      for (uint32_t j = piece.face_first[f]; j < piece.face_first[f + 1]; j++) {
        uint32_t w = piece.Tail(piece.face_half_edges[j]);
        if (w >= num_real || labels[w] != kFree || vertex_visited[w]) {
          continue;
        }
        vertex_visited[w] = 1;
        dist[w] = rounds + 1;
        next_vertices.push_back(w);
      }
    }
    if (next_vertices.empty()) {
      cand.fail = kFailNoWall;
      return false;
    }
    frontier.swap(next_vertices);
    rounds++;
    if (rounds > bound) {
      cand.fail = kFailPruned;
      return false;
    }
  }
  // A vertex of round d was reached through a face entered in round d - 1;
  // its other faces hold no vertex of round d - 1.
  cand.sep = TraceMid(piece, hit, dist, scratch.tie_order,
                      [&](uint32_t f, uint32_t d) {
                        return face_tag[f] == tag_of_round(d - 1);
                      });
  cand.k = cand.sep.size();
  return true;
}

// The W / E runs and the BFS wall of a labelled candidate. Returns false with
// cand.fail set if there is no wall.
bool FindWallSeq(const PlanarPiece& piece, const std::vector<uint8_t>& labels,
                 Candidate& cand, uint32_t bound, SeqScratch& scratch) {
  scratch.in_e_run.assign(piece.num_vertices, 0);
  scratch.vertex_visited.assign(piece.num_vertices, 0);
  scratch.frontier.clear();
  cand.fail = CollectRuns(piece, labels.data(), scratch.vertex_visited,
                          scratch.in_e_run, scratch.frontier);
  return !cand.fail && BfsSeq(piece, labels, cand, bound, scratch);
}

// Precut rule. Where S and T touch (an S-T edge, or an S edge crossing a T
// edge), no wall can pass between them. One endpoint of every such contact is
// appended to `forced`, to go into the separator, and relabelled kFree so that
// a wall may pass through it. The endpoints are chosen as a greedy cover:
// contacts whose busier endpoint has more contacts come first, and of an
// uncovered contact the endpoint with more contacts is taken (the T endpoint
// on a tie). Returns false if there is no contact.
bool PrecutContacts(const PlanarPiece& piece, std::vector<uint8_t>& labels,
                    std::vector<uint32_t>& forced) {
  auto is_contact = [&](uint32_t a, uint32_t b) {
    return (labels[a] == kTerminalS && labels[b] == kTerminalT) ||
           (labels[a] == kTerminalT && labels[b] == kTerminalS);
  };
  std::vector<std::pair<uint32_t, uint32_t>> contacts;
  for (uint32_t e = 0; e < piece.num_edges; e++) {
    if (is_contact(piece.edge_u[e], piece.edge_v[e])) {
      contacts.push_back({piece.edge_u[e], piece.edge_v[e]});
    }
  }
  for (uint32_t x = piece.num_real; x < piece.num_vertices; x++) {
    uint32_t ea, eb;
    CrossingEdges(piece, x, ea, eb);
    if (eb == kNone) {
      continue;
    }
    for (uint32_t a : {piece.edge_u[ea], piece.edge_v[ea]}) {
      for (uint32_t b : {piece.edge_u[eb], piece.edge_v[eb]}) {
        if (is_contact(a, b)) {
          contacts.push_back({a, b});
        }
      }
    }
  }
  if (contacts.empty()) {
    return false;
  }
  std::unordered_map<uint32_t, uint32_t> degree;  // contacts per endpoint
  for (auto& [a, b] : contacts) {
    degree[a]++;
    degree[b]++;
  }
  std::sort(contacts.begin(), contacts.end(), [&](auto& p, auto& q) {
    return std::max(degree[p.first], degree[p.second]) >
           std::max(degree[q.first], degree[q.second]);
  });
  std::unordered_set<uint32_t> cut;
  for (auto& [a, b] : contacts) {
    if (cut.count(a) || cut.count(b)) {
      continue;
    }
    uint32_t pick = degree[a] > degree[b]   ? a
                    : degree[b] > degree[a] ? b
                                            : (labels[a] == kTerminalT ? a : b);
    cut.insert(pick);
    forced.push_back(pick);
  }
  for (uint32_t v : forced) {
    labels[v] = kFree;
  }
  return true;
}

// The wall of a labelled candidate; on success cand.labels holds the labels.
// If there is no wall because S and T touch (no runs, or no path), the precut
// rule cuts the contacts and the search is repeated, unless -if-fallback 1 is
// set. The separator is then the wall plus the precut vertices. If the second
// search fails too, the precut vertices get a vote for the contact rule.
void WallSeq(const PlanarPiece& piece, std::vector<uint8_t>& labels,
             Candidate& cand, uint32_t bound, SeqScratch& scratch) {
  if (!FindWallSeq(piece, labels, cand, bound, scratch)) {
    std::vector<uint32_t> forced;
    if (g_params.if_fallback ||
        (cand.fail != kFailNoRuns && cand.fail != kFailNoWall) ||
        !PrecutContacts(piece, labels, forced)) {
      return;
    }
    cand = Candidate();
    g_no_fallback_stats.precut++;
    if (!FindWallSeq(piece, labels, cand, bound, scratch)) {
      for (uint32_t v : forced) {
        scratch.contact_votes[v]++;
      }
      return;
    }
    g_no_fallback_stats.precut_ok++;
    std::unordered_set<uint32_t> in_wall(cand.sep.begin(), cand.sep.end());
    std::vector<uint32_t> sep(cand.sep.begin(), cand.sep.end());
    for (uint32_t v : forced) {
      if (!in_wall.count(v)) {
        sep.push_back(v);
      }
    }
    cand.sep = parlay::sequence<uint32_t>(sep.begin(), sep.end());
    cand.k = sep.size();
  }
  cand.labels = parlay::sequence<uint8_t>(labels.begin(), labels.end());
}

// Sequential KeepTerminalComponent, by DFS. Ties go to the component found
// first in projection order. comp must be kNone on the slab on entry, and is
// again on return; stack must be empty.
uint32_t KeepTerminalComponentSeq(const PlanarPiece& piece,
                                  std::vector<uint8_t>& labels,
                                  ProjectionOrder proj, uint8_t label,
                                  uint32_t from, uint32_t to,
                                  std::vector<uint32_t>& comp,
                                  std::vector<uint32_t>& stack) {
  uint32_t best_comp = kNone, best_size = 0, num_comps = 0;
  for (uint32_t i = from; i < to; i++) {
    uint32_t s = proj[i];
    if (comp[s] != kNone) {
      continue;
    }
    uint32_t c = num_comps++, size = 0;
    bool touches_outer = false;
    stack.push_back(s);
    comp[s] = c;
    while (!stack.empty()) {
      uint32_t v = stack.back();
      stack.pop_back();
      size++;
      touches_outer |= piece.on_outer[v];
      for (uint32_t a = piece.rot_first[v]; a < piece.rot_first[v + 1]; a++) {
        uint32_t w = piece.adj[a];
        if (labels[w] == label && comp[w] == kNone) {
          comp[w] = c;
          stack.push_back(w);
        }
      }
    }
    if (touches_outer && size > best_size) {
      best_size = size;
      best_comp = c;
    }
  }
  for (uint32_t i = from; i < to; i++) {
    uint32_t v = proj[i];
    if (comp[v] != best_comp) {
      labels[v] = kFree;
    }
    comp[v] = kNone;
  }
  return best_size;
}

// Outer rule: the first outer-face vertex of the order (the last if from_end)
// that is not a terminal vertex becomes a terminal with label `label` on its
// own. Returns the size of the terminal: 1, or 0 if there is no such vertex.
uint32_t OuterTerminal(const PlanarPiece& piece, std::vector<uint8_t>& labels,
                       ProjectionOrder proj, bool from_end, uint8_t label) {
  const uint32_t num_real = piece.num_real;
  for (uint32_t i = 0; i < num_real; i++) {
    uint32_t v = from_end ? proj[num_real - 1 - i] : proj[i];
    if (piece.on_outer[v] && labels[v] != kTerminalS &&
        labels[v] != kTerminalT) {
      labels[v] = label;
      return 1;
    }
  }
  return 0;
}

}  // namespace

Candidate PlainWallSeq(const PlanarPiece& piece, double alpha,
                       ProjectionOrder proj, int dir, bool allow_all,
                       uint32_t bound, SeqScratch& scratch) {
  Candidate cand;
  const uint32_t num_real = piece.num_real, num_vertices = piece.num_vertices;
  uint32_t slab_s, slab_t;
  uint64_t total;
  SlabSizes(piece, proj, alpha, slab_s, slab_t, false, &scratch.prefix, &total);
  scratch.tie_order.InitRef(piece, proj, dir, &scratch.prefix, total);
  auto& labels = scratch.labels;
  labels.assign(num_vertices, kFree);
  if (!allow_all) {
    for (uint32_t v = 0; v < num_real; v++) {
      if (piece.NonCoreClass(v)) {
        labels[v] = kUncuttable;
      }
    }
  }
  for (uint32_t i = 0; i < slab_s; i++) {
    labels[proj[i]] = kTerminalS;
  }
  for (uint32_t i = 0; i < slab_t; i++) {
    labels[proj[num_real - 1 - i]] = kTerminalT;
  }
  scratch.comp.assign(num_real, kNone);
  scratch.stack.clear();
  uint32_t terminal_size_s = KeepTerminalComponentSeq(
      piece, labels, proj, kTerminalS, 0, slab_s, scratch.comp, scratch.stack);
  uint32_t terminal_size_t = KeepTerminalComponentSeq(
      piece, labels, proj, kTerminalT, num_real - slab_t, num_real,
      scratch.comp, scratch.stack);
  if ((terminal_size_s == 0 || terminal_size_t == 0) && !g_params.if_fallback) {
    if (terminal_size_s == 0) {
      terminal_size_s = OuterTerminal(piece, labels, proj, false, kTerminalS);
    }
    if (terminal_size_t == 0 && terminal_size_s > 0) {
      terminal_size_t = OuterTerminal(piece, labels, proj, true, kTerminalT);
    }
    if (terminal_size_s > 0 && terminal_size_t > 0) {
      g_no_fallback_stats.outer++;
    }
  }
  if (terminal_size_s == 0 || terminal_size_t == 0) {
    cand.fail = kFailTerminal;
    return cand;
  }
  WallSeq(piece, labels, cand, bound, scratch);
  return cand;
}

}  // namespace planarcutter
