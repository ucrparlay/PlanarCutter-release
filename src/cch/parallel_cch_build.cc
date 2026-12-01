// Parallel construction of a customizable contraction hierarchy.
//
// BuildCchInParallel produces exactly the members that the constructor of
// RoutingKit::CustomizableContractionHierarchy produces. Only the default path
// is parallel; with filter_always_inf_arcs it calls the constructor.
//
// Contraction. RoutingKit's constructor visits the nodes in rank order and
// appends the upward neighbourhood of x, minus its lowest member p (the parent
// of x in the elimination tree), to the list of p. The rank order matters only
// in that p must not be visited before all its children, so here the nodes are
// visited bottom-up along the elimination tree instead. Every node has a
// counter of the entries equal to it that unvisited nodes still hold. Visiting
// u deduplicates its list; the copy of U(u)\{p} that p will pull replaces all
// of u's entries, so only the counter of p can drop to zero, and the child that
// drops it goes on to visit p. A child announces itself to its parent through
// a lock-free list and the parent pulls the children's lists, which are final
// and sorted, so no list is written by two threads. There are no rounds and no
// barriers: the parallelism is bounded by the shape of the tree alone.
//
// The remaining members are computed directly from their definition instead of
// through the sequence of sorts the constructor uses: the CCH arc of an input
// arc by binary search in the upward adjacency of its lower endpoint, the
// downward arcs by an atomic scatter whose rows are then sorted, and the input
// arcs of a CCH arc by an atomic minimum per direction, the rare surplus arcs
// being collected and sorted separately.
#include "src/cch/parallel_cch_build.h"

#include <routingkit/bit_vector.h>
#include <routingkit/constants.h>
#include <routingkit/customizable_contraction_hierarchy.h>
#include <routingkit/id_mapper.h>
#include <routingkit/timer.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#if defined(_OPENMP) && defined(__GLIBCXX__)
#include <parallel/algorithm>
#endif

namespace planarcutter {

namespace {

using RoutingKit::get_micro_time;
using RoutingKit::invalid_id;

#ifdef _OPENMP
inline int ThreadId() { return omp_get_thread_num(); }
#else
inline int ThreadId() { return 0; }
#endif

// Uninitialized storage: whoever first writes a page also faults it in, which
// a std::vector would do sequentially when it zero-fills on resize.
template <class T>
class Buffer {
 public:
  explicit Buffer(size_t n) : data_(n ? new T[n] : nullptr) {}
  T& operator[](size_t i) { return data_[i]; }
  const T& operator[](size_t i) const { return data_[i]; }
  T* data() { return data_.get(); }

 private:
  std::unique_ptr<T[]> data_;
};

// Per-thread bump allocator for the final upward lists; chunks never move, so
// a pointer handed to the parent stays valid.
struct Arena {
  unsigned* Alloc(size_t k) {
    if (k > left) {
      size_t c = std::max<size_t>(k, chunk_size);
      chunks.emplace_back(new unsigned[c]);
      cur = chunks.back().get();
      left = c;
    }
    unsigned* r = cur;
    cur += k;
    left -= k;
    return r;
  }

  std::vector<std::unique_ptr<unsigned[]>> chunks;
  unsigned* cur = nullptr;
  size_t left = 0;
  size_t chunk_size = 1u << 20;
};

// out[i] = in[0] + ... + in[i-1]; returns the total. in and out may alias.
uint64_t ExclusiveScan(const unsigned* in, unsigned* out, size_t n,
                       int num_threads) {
  std::vector<uint64_t> part(num_threads + 1, 0);
  int used = 1;
#pragma omp parallel num_threads(num_threads)
  {
#ifdef _OPENMP
    int t = omp_get_thread_num(), nt = omp_get_num_threads();
#else
    int t = 0, nt = 1;
#endif
    size_t b = n * t / nt, e = n * (t + 1) / nt;
    uint64_t s = 0;
    for (size_t i = b; i < e; ++i) {
      s += in[i];
    }
    part[t + 1] = s;
#pragma omp barrier
#pragma omp single
    {
      used = nt;
      for (int k = 1; k <= nt; ++k) {
        part[k] += part[k - 1];
      }
    }
    uint64_t acc = part[t];
    for (size_t i = b; i < e; ++i) {
      unsigned v = in[i];
      out[i] = static_cast<unsigned>(acc);
      acc += v;
    }
  }
  return part[used];
}

inline void AtomicAdd(unsigned& x, unsigned v) {
  __atomic_fetch_add(&x, v, __ATOMIC_RELAXED);
}
inline void AtomicMin(unsigned& x, unsigned v) {
  unsigned cur = __atomic_load_n(&x, __ATOMIC_RELAXED);
  while (v < cur &&
         !__atomic_compare_exchange_n(&x, &cur, v, true, __ATOMIC_RELAXED,
                                      __ATOMIC_RELAXED)) {
  }
}

// Sorts large ranges in parallel when libstdc++'s parallel mode is available.
template <class It>
void SortMaybeParallel(It b, It e) {
#if defined(_OPENMP) && defined(__GLIBCXX__)
  if (e - b > (1 << 16)) {
    __gnu_parallel::sort(b, e);
    return;
  }
#endif
  std::sort(b, e);
}

// Fills a bit vector of size n word by word, so no two threads share a word.
template <class F>
void FillBits(RoutingKit::BitVector& bits, uint64_t n, int num_threads,
              const F& is_set) {
  bits.resize(n, false);
  uint64_t* words = bits.data();
  int64_t word_count = (n + 63) / 64;
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t w = 0; w < word_count; ++w) {
    uint64_t word = 0;
    uint64_t end = std::min<uint64_t>(n, static_cast<uint64_t>(w) * 64 + 64);
    for (uint64_t i = static_cast<uint64_t>(w) * 64; i < end; ++i) {
      if (is_set(i)) {
        word |= 1ull << (i % 64);
      }
    }
    words[w] = word;
  }
}

// Resizes several output vectors at once: std::vector zero-fills on one
// thread, so doing them one after another serializes all the page faults.
inline void ResizeConcurrently(
    std::vector<std::pair<std::vector<unsigned>*, size_t>> jobs,
    int num_threads) {
#pragma omp parallel for num_threads(num_threads) schedule(dynamic, 1)
  for (int64_t j = 0; j < static_cast<int64_t>(jobs.size()); ++j) {
    jobs[j].first->resize(jobs[j].second);
  }
}

}  // namespace

RoutingKit::CustomizableContractionHierarchy BuildCchInParallel(
    const std::vector<unsigned>& order, const std::vector<unsigned>& input_tail,
    const std::vector<unsigned>& input_head,
    std::function<void(const std::string&)> log_message,
    bool filter_always_inf_arcs, unsigned thread_count) {
  if (filter_always_inf_arcs) {
    return RoutingKit::CustomizableContractionHierarchy(
        order, input_tail, input_head, log_message, true);
  }

#ifdef _OPENMP
  const int num_threads = thread_count != 0 ? static_cast<int>(thread_count)
                                            : omp_get_max_threads();
#else
  static_cast<void>(thread_count);
  const int num_threads = 1;
#endif

  const unsigned node_count = order.size();
  const unsigned input_arc_count = input_tail.size();
  assert(input_head.size() == input_arc_count);

  long long timer = 0;
  if (log_message) {
    log_message("Building CCH in parallel with " + std::to_string(num_threads) +
                " threads");
    log_message("Input graph has " + std::to_string(node_count) +
                " nodes and " + std::to_string(input_arc_count) + " arcs");
    log_message("Start reordering nodes according to order");
    timer = -get_micro_time();
  }

  RoutingKit::CustomizableContractionHierarchy cch;
  ResizeConcurrently({{&cch.order, node_count},
                      {&cch.rank, node_count},
                      {&cch.input_arc_to_cch_arc, input_arc_count}},
                     num_threads);

#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t i = 0; i < static_cast<int64_t>(node_count); ++i) {
    cch.order[i] = order[i];
    cch.rank[order[i]] = i;
  }

  // Input arcs in rank space.
  Buffer<unsigned> rank_tail(input_arc_count), rank_head(input_arc_count);
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t i = 0; i < static_cast<int64_t>(input_arc_count); ++i) {
    rank_tail[i] = cch.rank[input_tail[i]];
    rank_head[i] = cch.rank[input_head[i]];
  }

  if (log_message) {
    timer += get_micro_time();
    log_message("Finished reordering nodes, needed " + std::to_string(timer) +
                "musec");
    log_message("Start building chordal supergraph");
    timer = -get_micro_time();
  }

  // Upward adjacency of the symmetrized input, unsorted and with repetitions.
  // state[x] packs two fields that the contraction updates together: the
  // number of entries equal to x not yet consumed by a child of x (high half)
  // and the head of x's list of visited children (low half).
  Buffer<unsigned> row_begin(node_count + 1);
  Buffer<uint64_t> state(node_count);
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t x = 0; x <= static_cast<int64_t>(node_count); ++x) {
    row_begin[x] = 0;
    if (x < static_cast<int64_t>(node_count)) {
      state[x] = invalid_id;
    }
  }
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t i = 0; i < static_cast<int64_t>(input_arc_count); ++i) {
    unsigned t = rank_tail[i], h = rank_head[i];
    if (t != h) {
      AtomicAdd(row_begin[std::min(t, h)], 1);
      __atomic_fetch_add(&state[std::max(t, h)], 1ull << 32, __ATOMIC_RELAXED);
    }
  }
  uint64_t entry_count = ExclusiveScan(row_begin.data(), row_begin.data(),
                                       node_count, num_threads);
  row_begin[node_count] = entry_count;

  Buffer<unsigned> row_entry(entry_count), cursor(node_count);
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t x = 0; x < static_cast<int64_t>(node_count); ++x) {
    cursor[x] = row_begin[x];
  }
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t i = 0; i < static_cast<int64_t>(input_arc_count); ++i) {
    unsigned t = rank_tail[i], h = rank_head[i];
    if (t != h) {
      row_entry[__atomic_fetch_add(&cursor[std::min(t, h)], 1u,
                                   __ATOMIC_RELAXED)] = std::max(t, h);
    }
  }

  if (log_message) {
    log_message("Built the upward adjacency of the input, " +
                std::to_string(entry_count) + " entries");
  }

  // Bottom-up contraction along the elimination tree. A list entry is
  // (node << 32 | weight), the weight being the number of input entries it
  // stands for, so merging duplicates only adds weights and the one atomic
  // update per node is the hand-over to its parent.
  Buffer<uint64_t*> up_list(node_count);
  Buffer<unsigned> up_degree(node_count), next_sibling(node_count),
      subtree_size(node_count);
  // Search space statistics, gathered bottom-up instead of by a top-down walk:
  // the sum over x of the nodes (arcs) on the path from x to its root is the
  // sum over y of |subtree(y)| (deg(y)*|subtree(y)|), and the maxima are the
  // tree height in nodes and the heaviest root-to-leaf path in arcs.
  Buffer<unsigned> height_in_nodes(node_count), height_in_arcs(node_count);
  Buffer<unsigned char> is_leaf(node_count);
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t x = 0; x < static_cast<int64_t>(node_count); ++x) {
    is_leaf[x] = (state[x] >> 32) == 0;
  }

  // Chunks sized to the expected output per thread, so small inputs neither
  // waste memory nor unmap a page range per thread when the arenas go.
  std::vector<Arena> arena(num_threads);
  for (auto& a : arena) {
    a.chunk_size = std::min<size_t>(
        1u << 20, std::max<size_t>(1u << 14, 4 * entry_count / num_threads));
  }
  [[maybe_unused]] const int leaf_chunk = std::min<int64_t>(
      1024, std::max<int64_t>(
                64, node_count / (64 * static_cast<int64_t>(num_threads))));
  uint64_t cch_arc_total = 0;
  unsigned max_upward_degree = 0;
  unsigned long long search_space_node_sum = 0, search_space_arc_sum = 0;
  unsigned max_search_space_nodes = 0, max_search_space_arcs = 0;

#pragma omp parallel num_threads(num_threads)                                 \
    reduction(+ : cch_arc_total, search_space_node_sum, search_space_arc_sum) \
    reduction(max : max_upward_degree, max_search_space_nodes,                \
                  max_search_space_arcs)
  {
    Arena& my_arena = arena[ThreadId()];
    std::vector<uint64_t> list;

#pragma omp for schedule(dynamic, leaf_chunk)
    for (int64_t leaf = 0; leaf < static_cast<int64_t>(node_count); ++leaf) {
      if (!is_leaf[leaf]) {
        continue;
      }
      unsigned u = leaf;
      for (;;) {
        list.clear();
        for (unsigned i = row_begin[u]; i < row_begin[u + 1]; ++i) {
          list.push_back(static_cast<uint64_t>(row_entry[i]) << 32 | 1);
        }
        unsigned size = 1, child_height_in_nodes = 0, child_height_in_arcs = 0;
        for (unsigned c = static_cast<unsigned>(
                 __atomic_load_n(&state[u], __ATOMIC_RELAXED));
             c != invalid_id; c = next_sibling[c]) {
          list.insert(list.end(), up_list[c] + 1, up_list[c] + up_degree[c]);
          size += subtree_size[c];
          child_height_in_nodes =
              std::max(child_height_in_nodes, height_in_nodes[c]);
          child_height_in_arcs =
              std::max(child_height_in_arcs, height_in_arcs[c]);
        }
        subtree_size[u] = size;
        height_in_nodes[u] = 1 + child_height_in_nodes;
        search_space_node_sum += size;

        if (list.empty()) {
          up_list[u] = nullptr;
          up_degree[u] = 0;
          height_in_arcs[u] = child_height_in_arcs;
          max_search_space_nodes =
              std::max(max_search_space_nodes, height_in_nodes[u]);
          max_search_space_arcs =
              std::max(max_search_space_arcs, height_in_arcs[u]);
          break;
        }

        std::sort(list.begin(), list.end());

        // Merge equal nodes, adding their weights.
        unsigned k = 0;
        for (size_t i = 0; i < list.size();) {
          uint64_t node = list[i] >> 32, weight = 0;
          size_t j = i;
          for (; j < list.size() && (list[j] >> 32) == node; ++j) {
            weight += static_cast<uint32_t>(list[j]);
          }
          list[k++] = node << 32 | weight;
          i = j;
        }

        uint64_t* out = reinterpret_cast<uint64_t*>(
            my_arena.Alloc(2 * static_cast<size_t>(k)));
        std::copy(list.begin(), list.begin() + k, out);
        up_list[u] = out;
        up_degree[u] = k;
        cch_arc_total += k;
        max_upward_degree = std::max(max_upward_degree, k);
        height_in_arcs[u] = k + child_height_in_arcs;
        search_space_arc_sum += static_cast<unsigned long long>(k) * size;

        // Hand u to its parent p: consume p's entries and push u onto p's
        // child list in one CAS, whose release publishes u's list; the child
        // that empties the count visits p.
        unsigned p = out[0] >> 32;
        uint64_t consumed = static_cast<uint64_t>(static_cast<uint32_t>(out[0]))
                            << 32;
        uint64_t old = __atomic_load_n(&state[p], __ATOMIC_RELAXED), now;
        do {
          next_sibling[u] = static_cast<unsigned>(old);
          now = ((old - consumed) & ~0xFFFFFFFFull) | u;
        } while (!__atomic_compare_exchange_n(
            &state[p], &old, now, false, __ATOMIC_ACQ_REL, __ATOMIC_RELAXED));
        if ((now >> 32) != 0) {
          break;
        }
        u = p;
      }
    }
  }

  if (cch_arc_total > invalid_id) {
    if (log_message) {
      log_message(
          "CCH Construction aborted because chordal supergraph "
          "contains 2^32 or more arcs");
    }
    throw std::runtime_error("CCH must contain at most 2^32-1 arcs");
  }
  const unsigned cch_arc_count = cch_arc_total;

  if (log_message) {
    log_message("The treewidth of the input graph is bounded by " +
                std::to_string(max_upward_degree));
  }

  ResizeConcurrently({{&cch.up_first_out, node_count + 1},
                      {&cch.up_head, cch_arc_count},
                      {&cch.up_tail, cch_arc_count},
                      {&cch.down_first_out, node_count + 1},
                      {&cch.down_head, cch_arc_count},
                      {&cch.down_to_up, cch_arc_count},
                      {&cch.elimination_tree_parent, node_count}},
                     num_threads);

  ExclusiveScan(up_degree.data(), cch.up_first_out.data(), node_count,
                num_threads);
  cch.up_first_out[node_count] = cch_arc_count;

#pragma omp parallel for num_threads(num_threads) schedule(dynamic, 4096)
  for (int64_t x = 0; x < static_cast<int64_t>(node_count); ++x) {
    unsigned b = cch.up_first_out[x], d = up_degree[x];
    for (unsigned i = 0; i < d; ++i) {
      cch.up_head[b + i] = up_list[x][i] >> 32;
      cch.up_tail[b + i] = x;
    }
    cch.elimination_tree_parent[x] =
        d != 0 ? static_cast<unsigned>(up_list[x][0] >> 32) : invalid_id;
  }
  arena.clear();

  if (log_message) {
    timer += get_micro_time();
    log_message("Finished building chordal supergraph, needed " +
                std::to_string(timer) + "musec");
    log_message("Chordal supergraph contains " + std::to_string(cch_arc_count) +
                " arcs");
    log_message("Start computing mapping from input arcs to CCH arcs");
    timer = -get_micro_time();
  }

  // CCH arc of every input arc: the arc between its endpoints, stored at the
  // lower one. The same pass scatters every input arc into the slot of its
  // CCH arc and direction with a plain store; a CAS here would stall on every
  // cache miss. If fewer slots end up filled than there are non-loop input
  // arcs, some slot was claimed twice, and only then are the slots recomputed
  // as exact minima.
  Buffer<unsigned> first_forward(cch_arc_count), first_backward(cch_arc_count);
#pragma omp parallel for num_threads(num_threads) schedule(static)
  for (int64_t a = 0; a < static_cast<int64_t>(cch_arc_count); ++a) {
    first_forward[a] = first_backward[a] = invalid_id;
  }
  FillBits(cch.is_input_arc_upward, input_arc_count, num_threads,
           [&](uint64_t i) {
             unsigned t = rank_tail[i], h = rank_head[i];
             if (t == h) {
               cch.input_arc_to_cch_arc[i] = invalid_id;
               return false;
             }
             unsigned lo = std::min(t, h), hi = std::max(t, h);
             const unsigned* b = cch.up_head.data() + cch.up_first_out[lo];
             const unsigned* e = cch.up_head.data() + cch.up_first_out[lo + 1];
             unsigned a = std::lower_bound(b, e, hi) - cch.up_head.data();
             cch.input_arc_to_cch_arc[i] = a;
             __atomic_store_n(t < h ? &first_forward[a] : &first_backward[a],
                              static_cast<unsigned>(i), __ATOMIC_RELAXED);
             return t < h;
           });

  if (log_message) {
    timer += get_micro_time();
    log_message("Finished computing mapping, needed " + std::to_string(timer) +
                "musec");
  }

  if (log_message) {
    log_message(
        "The average number of nodes in a search space is " +
        std::to_string(node_count ? search_space_node_sum / node_count : 0));
    log_message("The maximum number of nodes in a search space is " +
                std::to_string(max_search_space_nodes));
    log_message(
        "The average number of arcs in a search space is " +
        std::to_string(node_count ? search_space_arc_sum / node_count : 0));
    log_message("The maximum number of arcs in a search space is " +
                std::to_string(max_search_space_arcs));
  }

  if (log_message) {
    log_message("Not filtering upward arcs");
    log_message("Start computing downward arcs");
    timer = -get_micro_time();
  }

  // Downward arcs: the upward arcs grouped by head, ordered by tail.
  {
    Buffer<unsigned> in_degree(node_count);
#pragma omp parallel for num_threads(num_threads) schedule(static)
    for (int64_t x = 0; x < static_cast<int64_t>(node_count); ++x) {
      in_degree[x] = 0;
    }
#pragma omp parallel for num_threads(num_threads) schedule(static)
    for (int64_t a = 0; a < static_cast<int64_t>(cch_arc_count); ++a) {
      AtomicAdd(in_degree[cch.up_head[a]], 1);
    }
    ExclusiveScan(in_degree.data(), cch.down_first_out.data(), node_count,
                  num_threads);
    cch.down_first_out[node_count] = cch_arc_count;

#pragma omp parallel for num_threads(num_threads) schedule(static)
    for (int64_t x = 0; x < static_cast<int64_t>(node_count); ++x) {
      cursor[x] = cch.down_first_out[x];
    }
#pragma omp parallel for num_threads(num_threads) schedule(dynamic, 4096)
    for (int64_t x = 0; x < static_cast<int64_t>(node_count); ++x) {
      for (unsigned a = cch.up_first_out[x]; a < cch.up_first_out[x + 1]; ++a) {
        cch.down_to_up[__atomic_fetch_add(&cursor[cch.up_head[a]], 1u,
                                          __ATOMIC_RELAXED)] = a;
      }
    }
#pragma omp parallel for num_threads(num_threads) schedule(dynamic, 1024)
    for (int64_t y = 0; y < static_cast<int64_t>(node_count); ++y) {
      unsigned b = cch.down_first_out[y], e = cch.down_first_out[y + 1];
      std::sort(cch.down_to_up.data() + b, cch.down_to_up.data() + e);
      for (unsigned i = b; i < e; ++i) {
        cch.down_head[i] = cch.up_tail[cch.down_to_up[i]];
      }
    }
  }

  if (log_message) {
    timer += get_micro_time();
    log_message("Finished computing downward arcs, needed " +
                std::to_string(timer) + "musec");
    log_message("Start computing mapping from CCH arcs to input arcs");
    timer = -get_micro_time();
  }

  // Input arcs of every CCH arc: the first one per direction, plus the
  // surplus ones in input order.
  {
    // A CCH arc has an input arc iff one of its slots is filled, whichever
    // arc won the slot, so these bits are right before any recomputation.
    uint64_t filled_slots = 0;
    cch.does_cch_arc_have_input_arc.resize(cch_arc_count, false);
    {
      uint64_t* words = cch.does_cch_arc_have_input_arc.data();
      int64_t word_count = (static_cast<uint64_t>(cch_arc_count) + 63) / 64;
#pragma omp parallel for num_threads(num_threads) schedule(static) \
    reduction(+ : filled_slots)
      for (int64_t w = 0; w < word_count; ++w) {
        uint64_t word = 0;
        unsigned end = std::min<uint64_t>(cch_arc_count,
                                          static_cast<uint64_t>(w) * 64 + 64);
        for (unsigned a = w * 64; a < end; ++a) {
          unsigned f = first_forward[a] != invalid_id,
                   b = first_backward[a] != invalid_id;
          filled_slots += f + b;
          if (f | b) {
            word |= 1ull << (a % 64);
          }
        }
        words[w] = word;
      }
    }
    const bool has_surplus_input_arc = filled_slots != entry_count;
    if (has_surplus_input_arc) {
#pragma omp parallel for num_threads(num_threads) schedule(static)
      for (int64_t a = 0; a < static_cast<int64_t>(cch_arc_count); ++a) {
        first_forward[a] = first_backward[a] = invalid_id;
      }
#pragma omp parallel for num_threads(num_threads) schedule(static)
      for (int64_t i = 0; i < static_cast<int64_t>(input_arc_count); ++i) {
        unsigned a = cch.input_arc_to_cch_arc[i];
        if (a != invalid_id) {
          AtomicMin(cch.is_input_arc_upward.is_set(i) ? first_forward[a]
                                                      : first_backward[a],
                    i);
        }
      }
    }
    cch.does_cch_arc_have_input_arc_mapper =
        RoutingKit::LocalIDMapper(cch.does_cch_arc_have_input_arc);
    const unsigned with_input =
        cch.does_cch_arc_have_input_arc_mapper.local_id_count();
    ResizeConcurrently({{&cch.forward_input_arc_of_cch, with_input},
                        {&cch.backward_input_arc_of_cch, with_input}},
                       num_threads);
#pragma omp parallel for num_threads(num_threads) schedule(static)
    for (int64_t a = 0; a < static_cast<int64_t>(cch_arc_count); ++a) {
      if (cch.does_cch_arc_have_input_arc.is_set(a)) {
        unsigned l = cch.does_cch_arc_have_input_arc_mapper.to_local(a);
        cch.forward_input_arc_of_cch[l] = first_forward[a];
        cch.backward_input_arc_of_cch[l] = first_backward[a];
      }
    }

    // (CCH arc, input arc) of every surplus input arc, per direction.
    std::vector<std::vector<std::pair<unsigned, unsigned>>> surplus_forward(
        num_threads),
        surplus_backward(num_threads);
    if (has_surplus_input_arc) {
#pragma omp parallel num_threads(num_threads)
      {
        auto& f = surplus_forward[ThreadId()];
        auto& b = surplus_backward[ThreadId()];
#pragma omp for schedule(static)
        for (int64_t i = 0; i < static_cast<int64_t>(input_arc_count); ++i) {
          unsigned a = cch.input_arc_to_cch_arc[i];
          if (a == invalid_id) {
            continue;
          }
          if (cch.is_input_arc_upward.is_set(i)) {
            if (first_forward[a] != static_cast<unsigned>(i)) {
              f.push_back({a, static_cast<unsigned>(i)});
            }
          } else {
            if (first_backward[a] != static_cast<unsigned>(i)) {
              b.push_back({a, static_cast<unsigned>(i)});
            }
          }
        }
      }
    }
    std::vector<std::pair<unsigned, unsigned>> forward, backward;
    for (auto& v : surplus_forward) {
      forward.insert(forward.end(), v.begin(), v.end());
    }
    for (auto& v : surplus_backward) {
      backward.insert(backward.end(), v.begin(), v.end());
    }

    cch.does_cch_arc_have_extra_input_arc.resize(cch_arc_count, false);
    for (auto& e : forward) {
      cch.does_cch_arc_have_extra_input_arc.set(e.first);
    }
    for (auto& e : backward) {
      cch.does_cch_arc_have_extra_input_arc.set(e.first);
    }
    cch.does_cch_arc_have_extra_input_arc_mapper =
        RoutingKit::LocalIDMapper(cch.does_cch_arc_have_extra_input_arc);
    const unsigned with_extra =
        cch.does_cch_arc_have_extra_input_arc_mapper.local_id_count();

    auto build = [&](std::vector<std::pair<unsigned, unsigned>>& surplus,
                     std::vector<unsigned>& first,
                     std::vector<unsigned>& extra) {
      for (auto& e : surplus) {
        e.first =
            cch.does_cch_arc_have_extra_input_arc_mapper.to_local(e.first);
      }
      SortMaybeParallel(surplus.begin(), surplus.end());
      first.assign(with_extra + 1, 0);
      for (auto& e : surplus) {
        ++first[e.first + 1];
      }
      for (unsigned k = 0; k < with_extra; ++k) {
        first[k + 1] += first[k];
      }
      extra.resize(surplus.size());
      for (size_t j = 0; j < surplus.size(); ++j) {
        extra[j] = surplus[j].second;
      }
    };
    build(forward, cch.first_extra_forward_input_arc_of_cch,
          cch.extra_forward_input_arc_of_cch);
    build(backward, cch.first_extra_backward_input_arc_of_cch,
          cch.extra_backward_input_arc_of_cch);
  }

  if (log_message) {
    timer += get_micro_time();
    log_message("Finished computing mapping, needed " + std::to_string(timer) +
                "musec");
    log_message(std::to_string(
                    cch.does_cch_arc_have_input_arc_mapper.local_id_count()) +
                " cch arcs have an input arc");
    log_message(
        std::to_string(
            cch.does_cch_arc_have_extra_input_arc_mapper.local_id_count()) +
        " cch arcs have two or more input arcs");
  }

  return cch;
}

}  // namespace planarcutter
