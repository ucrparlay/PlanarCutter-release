// Types and small utilities shared by all of PlanarCutter: container aliases, a
// contention-free statistics counter, exact integer geometry, the projection
// directions, and a few parallel building blocks (BFS frontier expansion,
// union-find, connected components).
//
// Everything parallel in here is deterministic: concurrent claims are resolved
// by id rather than by arrival, so the result never depends on how the
// scheduler interleaves the workers.
#ifndef PLANARCUTTER_SRC_UTIL_COMMON_H_
#define PLANARCUTTER_SRC_UTIL_COMMON_H_

#include <parlay/parallel.h>
#include <parlay/primitives.h>
#include <parlay/sequence.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace planarcutter {

using Int128 = __int128;

// "No value" for vertex ids, indices and positions.
constexpr uint32_t kNone = ~0u;

// A statistics counter that all workers can bump without contention: each
// worker adds into its own cache-line-aligned slot and load() sums the slots.
// Meant to be read once, when the statistics are printed.
struct StatCounter {
  // Workers with an id >= kSlots share a slot, which is still correct.
  static constexpr size_t kSlots = 256;
  struct alignas(128) Slot {
    std::atomic<uint64_t> value{0};
  };
  Slot slots[kSlots];

  void operator+=(uint64_t x) {
    slots[parlay::worker_id() % kSlots].value.fetch_add(
        x, std::memory_order_relaxed);
  }
  void operator++(int) { *this += 1; }
  uint64_t load() const {
    uint64_t total = 0;
    for (const Slot& s : slots) {
      total += s.value.load(std::memory_order_relaxed);
    }
    return total;
  }
  operator uint64_t() const { return load(); }
};

// An allocator whose construct() default-initializes, so that resize() of a
// vector of trivial elements does not zero them. The big arrays (input graph,
// embedding, contracted graph) use it: they are filled by parallel loops, and
// leaving the first touch of each page to those loops spreads the pages over
// the NUMA nodes.
template <class T, class A = std::allocator<T>>
struct DefaultInitAllocator : A {
  template <class U>
  struct rebind {
    using other = DefaultInitAllocator<
        U, typename std::allocator_traits<A>::template rebind_alloc<U>>;
  };
  using A::A;
  DefaultInitAllocator() = default;
  template <class U>
  DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept {}
  template <class U>
  void construct(U* p) noexcept(
      std::is_nothrow_default_constructible<U>::value) {
    ::new (static_cast<void*>(p)) U;
  }
  template <class U, class... Args>
  void construct(U* p, Args&&... args) {
    std::allocator_traits<A>::construct(static_cast<A&>(*this), p,
                                        std::forward<Args>(args)...);
  }
};

// std::vector that leaves trivial elements uninitialized on resize().
template <class T>
using PodVector = std::vector<T, DefaultInitAllocator<T>>;

// Sets v to n copies of x, written in parallel.
template <class V, class T>
void ParallelAssign(V& v, size_t n, T x) {
  v.clear();
  v.resize(n);
  parlay::parallel_for(0, n, [&](size_t i) { v[i] = x; });
}

// Sets dst to a copy of src, written in parallel.
template <class V, class W>
void ParallelCopy(V& dst, const W& src) {
  dst.clear();
  dst.resize(src.size());
  parlay::parallel_for(0, src.size(), [&](size_t i) { dst[i] = src[i]; });
}

// Wall-clock time in seconds.
inline double Now() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

// Exact 2D geometry on 64-bit integer coordinates.

struct Point {
  int64_t x, y;
};

// The z component of the cross product a x b. Exact: the products are 128-bit.
inline Int128 Cross(int64_t ax, int64_t ay, int64_t bx, int64_t by) {
  return static_cast<Int128>(ax) * by - static_cast<Int128>(ay) * bx;
}

inline int Sign(Int128 v) { return (v > 0) - (v < 0); }

// Positive if c lies to the left of the directed line a -> b (a, b, c are in
// counter-clockwise order), negative if to the right, 0 if collinear.
inline Int128 Orient(Point a, Point b, Point c) {
  return Cross(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
}

// Compares two directions by counter-clockwise angle, starting at the positive
// x axis. Directions in the upper half-plane (y > 0, or y = 0 and x > 0) come
// first; within a half-plane the cross product decides.
inline bool AngleLess(int64_t ax, int64_t ay, int64_t bx, int64_t by) {
  auto upper = [](int64_t dx, int64_t dy) {
    return dy > 0 || (dy == 0 && dx > 0);
  };
  const bool a_upper = upper(ax, ay), b_upper = upper(bx, by);
  if (a_upper != b_upper) {
    return a_upper;
  }
  return Cross(ax, ay, bx, by) > 0;
}

// Projection directions: the projection of a point on direction d is
// kDirX[d] * x + kDirY[d] * y. The first four are the standard ones (0, 90, 45
// and -45 degrees); the other four (about 27, 63, 117 and 153 degrees) are used
// only by the wide candidate set (-wide-dirs > 4).
constexpr int kNumDirs = 8;
constexpr int64_t kDirX[kNumDirs] = {1, 0, 1, 1, 2, 1, -1, -2};
constexpr int64_t kDirY[kNumDirs] = {0, 1, 1, -1, 1, 2, 2, 1};

// The SplitMix64 hash. Supplies the deterministic pseudo-random offsets of the
// coordinate perturbation.
inline uint64_t SplitMix64(uint64_t z) {
  z += 0x9e3779b97f4a7c15ull;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}

// Parallel helpers.

// Frontier items handled by one task of ExpandFrontier.
constexpr size_t kFrontierChunk = 32;

// One round of a parallel BFS. Calls expand(item, out) for every frontier item;
// expand appends the items it discovers to out. Returns the next frontier: the
// outputs of the chunks, concatenated in chunk order.
template <class T, class F>
parlay::sequence<T> ExpandFrontier(const parlay::sequence<T>& frontier,
                                   F&& expand) {
  const size_t num_chunks =
      (frontier.size() + kFrontierChunk - 1) / kFrontierChunk;
  parlay::sequence<parlay::sequence<T>> local(num_chunks);
  parlay::parallel_for(
      0, num_chunks,
      [&](size_t c) {
        parlay::sequence<T>& out = local[c];
        const size_t begin = c * kFrontierChunk;
        const size_t end = std::min(frontier.size(), begin + kFrontierChunk);
        for (size_t i = begin; i < end; i++) {
          expand(frontier[i], out);
        }
      },
      1);
  if (num_chunks == 1) {
    return std::move(local[0]);
  }
  auto sizes =
      parlay::tabulate(num_chunks, [&](size_t c) { return local[c].size(); });
  auto [offsets, total] = parlay::scan(sizes);
  parlay::sequence<T> next(total);
  parlay::parallel_for(
      0, num_chunks,
      [&](size_t c) {
        memcpy(next.begin() + offsets[c], local[c].begin(),
               local[c].size() * sizeof(T));
      },
      1);
  return next;
}

// Concurrent union-find with CAS linking and path halving. A link always
// points the larger root to the smaller one, so once all unions are done the
// root of a set is its smallest element, in whatever order the unions ran.
// Callers rely on this to get schedule-independent component ids.
struct UnionFind {
  // parent[x] <= x, and parent[x] == x for a root.
  parlay::sequence<uint32_t> parent;

  explicit UnionFind(uint32_t n)
      : parent(parlay::tabulate(n, [](uint32_t i) { return i; })) {}

  // Leaves parent uninitialized: the caller sets parent[x] = x for the
  // elements it uses.
  struct NoInit {};
  UnionFind(uint32_t n, NoInit)
      : parent(parlay::sequence<uint32_t>::uninitialized(n)) {}

  uint32_t Find(uint32_t x) {
    for (;;) {
      const uint32_t up = parent[x];
      if (up == x) {
        return x;
      }
      const uint32_t grandparent = parent[up];
      if (grandparent == up) {
        return up;
      }
      parent[x] = grandparent;
      x = grandparent;
    }
  }

  void Unite(uint32_t a, uint32_t b) {
    for (;;) {
      a = Find(a);
      b = Find(b);
      if (a == b) {
        return;
      }
      if (a < b) {
        std::swap(a, b);
      }
      if (__sync_bool_compare_and_swap(&parent[a], a, b)) {
        return;
      }
    }
  }
};

// Labels the connected components of the sets in uf over the vertices
// 0 .. n-1, restricted to the vertices with active[v] != 0 (all of them if
// active is null). Components are numbered in order of their smallest vertex.
// Sets comp_id[v] (kNone for an inactive vertex) and comp_size[c], and returns
// the number of components.
uint32_t LabelComponents(UnionFind& uf, uint32_t n, const uint8_t* active,
                         parlay::sequence<uint32_t>& comp_id,
                         parlay::sequence<uint32_t>& comp_size);

// Returns free blocks of parlay's pool allocator to malloc. The pools keep
// freed blocks for later requests of the same size class and never release
// them on their own, so as the pieces shrink from one ND level to the next the
// blocks of every level would pile up. Releases the free blocks that are too
// large for a piece of next_max_n vertices, or all free blocks if next_max_n
// is 0. Needs the patched ParlayLib in third_party/.
void PoolClear(size_t next_max_n = 0);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_UTIL_COMMON_H_
