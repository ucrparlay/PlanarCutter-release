// The out-of-line parts of common.h: component labelling and the release of
// ParlayLib's pooled memory.
#include "src/util/common.h"

#include <parlay/alloc.h>

namespace planarcutter {

namespace {

// PoolClear keeps the free blocks of up to this many bytes per vertex of the
// largest piece of the next level.
constexpr double kPoolBytesPerVertex = 4.0;

}  // namespace

uint32_t LabelComponents(UnionFind& uf, uint32_t n, const uint8_t* active,
                         parlay::sequence<uint32_t>& comp_id,
                         parlay::sequence<uint32_t>& comp_size) {
  auto root = parlay::tabulate(n, [&](uint32_t v) {
    return (active && !active[v]) ? kNone : uf.Find(v);
  });
  // A prefix sum over the root flags numbers the roots by increasing id.
  auto is_root = parlay::tabulate(
      n, [&](uint32_t v) { return static_cast<uint32_t>(root[v] == v); });
  auto [ids, num_comps] = parlay::scan(is_root);
  comp_id = parlay::tabulate(
      n, [&](uint32_t v) { return root[v] == kNone ? kNone : ids[root[v]]; });
  if (num_comps) {
    comp_size = parlay::histogram_by_index(
        parlay::filter(comp_id, [](uint32_t c) { return c != kNone; }),
        num_comps);
  } else {
    comp_size = parlay::sequence<uint32_t>();
  }
  return num_comps;
}

void PoolClear(size_t next_max_n) {
  if (next_max_n > 0) {
    parlay::internal::memory_clear_above(
        static_cast<size_t>(kPoolBytesPerVertex * next_max_n));
  } else {
    parlay::internal::memory_clear();
  }
}

}  // namespace planarcutter
