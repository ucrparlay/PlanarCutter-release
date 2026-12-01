// Builds the drawing of the input graph and classifies its vertices.
//
// BuildEmbedding perturbs the coordinates so that all orientation tests are
// exact and free of ties, builds the adjacency lists and the rotation system
// (the edges around each vertex in counter-clockwise order), and finds all
// proper edge crossings with a uniform grid. ComputeCore peels the pendant
// trees and marks the chain interiors. See embedding.h for the terms.
#include "src/graph/embedding.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <tuple>
#include <utility>
#include <vector>

#include "src/util/params.h"

namespace planarcutter {

Embedding g_graph;
parlay::sequence<uint8_t> g_non_core;
parlay::sequence<uint32_t> g_peel_round;
parlay::sequence<uint32_t> g_vertex_weight;
Polylines g_polylines;

parlay::sequence<uint32_t> IncidenceOffsets(uint32_t n, uint32_t m,
                                            const PodVector<uint32_t>& edge_u,
                                            const PodVector<uint32_t>& edge_v) {
  parlay::sequence<uint32_t> first(n + 1, 0);
  parlay::parallel_for(0, m, [&](size_t e) {
    __atomic_fetch_add(&first[edge_u[e] + 1], 1u, __ATOMIC_RELAXED);
    __atomic_fetch_add(&first[edge_v[e] + 1], 1u, __ATOMIC_RELAXED);
  });
  parlay::scan_inclusive_inplace(first);
  return first;
}

namespace {

// Undirected adjacency lists (CSR) with edge ids. The entries are placed with
// atomic cursors, so the order inside a list depends on the schedule;
// SortAdjacencyAndRotation sorts every list afterwards.
void BuildAdjacency(Embedding& emb) {
  parlay::sequence<uint32_t> cursor =
      IncidenceOffsets(emb.num_vertices, emb.num_edges, emb.edge_u, emb.edge_v);
  emb.adj_first.resize(emb.num_vertices + 1);
  parlay::parallel_for(0, emb.num_vertices + 1,
                       [&](size_t v) { emb.adj_first[v] = cursor[v]; });
  emb.adj.resize(cursor[emb.num_vertices]);
  emb.adj_edge.resize(cursor[emb.num_vertices]);
  parlay::parallel_for(0, emb.num_edges, [&](size_t e) {
    uint32_t u = emb.edge_u[e], v = emb.edge_v[e];
    uint32_t pu = __atomic_fetch_add(&cursor[u], 1u, __ATOMIC_RELAXED);
    emb.adj[pu] = v;
    emb.adj_edge[pu] = static_cast<uint32_t>(e);
    uint32_t pv = __atomic_fetch_add(&cursor[v], 1u, __ATOMIC_RELAXED);
    emb.adj[pv] = u;
    emb.adj_edge[pv] = static_cast<uint32_t>(e);
  });
}

// Sorts every adjacency list by (neighbour, edge id) and fills the rotation
// system: the same edges sorted counter-clockwise by direction. Sorting the
// lists first fixes the order of parallel edges, which have equal directions.
void SortAdjacencyAndRotation(Embedding& emb) {
  using Entry = std::pair<uint32_t, uint32_t>;  // (neighbour, edge id)
  constexpr uint32_t kStackDegree = 32;         // larger lists go to the heap
  ParallelCopy(emb.rot_first, emb.adj_first);
  emb.rot_edge.resize(emb.adj_first[emb.num_vertices]);
  parlay::parallel_for(0, emb.num_vertices, [&](size_t v) {
    uint32_t begin = emb.adj_first[v], end = emb.adj_first[v + 1];
    uint32_t degree = end - begin;
    Entry stack_buf[kStackDegree];
    std::vector<Entry> heap_buf;
    Entry* list = degree <= kStackDegree
                      ? stack_buf
                      : (heap_buf.resize(degree), heap_buf.data());
    for (uint32_t i = begin; i < end; i++) {
      list[i - begin] = {emb.adj[i], emb.adj_edge[i]};
    }
    std::sort(list, list + degree);
    for (uint32_t i = begin; i < end; i++) {
      emb.adj[i] = list[i - begin].first;
      emb.adj_edge[i] = list[i - begin].second;
    }
    Point p = emb.coords[v];
    std::sort(list, list + degree, [&](const Entry& l, const Entry& r) {
      Point a = emb.coords[l.first], c = emb.coords[r.first];
      return AngleLess(a.x - p.x, a.y - p.y, c.x - p.x, c.y - p.y);
    });
    for (uint32_t i = begin; i < end; i++) {
      emb.rot_edge[i] = list[i - begin].second;
    }
  });
}

}  // namespace

// Sorts both ends of every crossing as (edge, parameter, crossing) by (edge,
// parameter) and cuts the result into one list per edge.
void CrossingListsByEdge(uint32_t m, const PodVector<Crossing>& crossings,
                         PodVector<uint32_t>& first,
                         PodVector<uint32_t>& list) {
  using End = std::tuple<uint32_t, double, uint32_t>;
  size_t num_crossings = crossings.size();
  auto ends = parlay::tabulate(2 * num_crossings, [&](size_t i) {
    const Crossing& c = crossings[i / 2];
    return i % 2 == 0 ? End(c.e1, c.t1, static_cast<uint32_t>(i / 2))
                      : End(c.e2, c.t2, static_cast<uint32_t>(i / 2));
  });
  auto sorted = parlay::sort(ends, [](const End& p, const End& q) {
    return std::get<0>(p) != std::get<0>(q) ? std::get<0>(p) < std::get<0>(q)
                                            : std::get<1>(p) < std::get<1>(q);
  });
  parlay::sequence<uint32_t> count(m + 1, 0);
  parlay::parallel_for(0, sorted.size(), [&](size_t i) {
    __atomic_fetch_add(&count[std::get<0>(sorted[i]) + 1], 1u,
                       __ATOMIC_RELAXED);
  });
  parlay::scan_inclusive_inplace(count);
  first.resize(m + 1);
  parlay::parallel_for(0, m + 1, [&](size_t e) { first[e] = count[e]; });
  list.resize(sorted.size());
  parlay::parallel_for(0, sorted.size(),
                       [&](size_t i) { list[i] = std::get<2>(sorted[i]); });
}

namespace {

// Sets the coordinates to the input ones scaled by 2^20 plus a hashed offset
// below 2^20 per axis. No two points may coincide (the offsets are re-rolled
// with a new salt until that holds), and almost surely no three are collinear,
// so the drawing has only proper crossings.
void Perturb(Embedding& emb, const InputGraph& input) {
  const int64_t kScale = 1 << 20;
  emb.coords.resize(input.num_vertices);
  uint64_t salt = 0;
  for (int round = 0;; round++) {
    parlay::parallel_for(0, input.num_vertices, [&](size_t v) {
      uint64_t hx = SplitMix64(v * 2 + salt), hy = SplitMix64(v * 2 + 1 + salt);
      emb.coords[v] = {
          input.x[v] * kScale + static_cast<int64_t>(hx & (kScale - 1)),
          input.y[v] * kScale + static_cast<int64_t>(hy & (kScale - 1))};
    });
    // Count the points that equal an earlier one: sort by x, then compare the
    // y values within the (tiny) runs of equal x.
    const int64_t min_x = parlay::reduce(
        parlay::map(emb.coords, [](const Point& q) { return q.x; }),
        parlay::minm<int64_t>());
    auto by_x = parlay::integer_sort(emb.coords, [&](const Point& q) {
      return static_cast<uint64_t>(q.x - min_x);
    });
    const size_t num_duplicates = parlay::count_if(
        parlay::iota<size_t>(input.num_vertices), [&](size_t i) {
          for (size_t j = i; j-- > 0 && by_x[j].x == by_x[i].x;) {
            if (by_x[j].y == by_x[i].y) {
              return true;
            }
          }
          return false;
        });
    if (num_duplicates == 0) {
      break;
    }
    fprintf(stderr, "perturb round %d: %zu duplicate points, re-rolling\n",
            round, num_duplicates);
    salt += 1000003;
  }
}

// The uniform grid of FindCrossings: square cells of side `cell` over the
// bounding box of the points, cols x rows cells including a margin. The id of
// the cell in column cx and row cy is cy * cols + cx.
struct CrossingGrid {
  // A segment whose bounding box has more cells than this is walked instead.
  static constexpr int64_t kMaxBoxCells = 64;

  int64_t min_x, min_y, cell;
  uint64_t cols, rows;

  explicit CrossingGrid(const Embedding& emb) {
    auto xs = parlay::map(emb.coords, [](Point p) { return p.x; });
    auto ys = parlay::map(emb.coords, [](Point p) { return p.y; });
    min_x = parlay::reduce(xs, parlay::minm<int64_t>());
    min_y = parlay::reduce(ys, parlay::minm<int64_t>());
    int64_t max_x = parlay::reduce(xs, parlay::maxm<int64_t>()),
            max_y = parlay::reduce(ys, parlay::maxm<int64_t>());
    double width = static_cast<double>(max_x - min_x) + 1,
           height = static_cast<double>(max_y - min_y) + 1;
    // The cell side gives about 2 edges per cell on average.
    cell = std::max<int64_t>(1, static_cast<int64_t>(std::sqrt(
                                    width * height / (2.0 * emb.num_edges))));
    cols = static_cast<uint64_t>(width / cell) + 3;
    rows = static_cast<uint64_t>(height / cell) + 3;
    if (cols * rows >= (1ull << 32)) {
      fprintf(stderr, "findCrossings: %llu grid cells do not fit in 32 bits\n",
              static_cast<unsigned long long>(cols * rows));
      exit(1);
    }
  }

  // Calls emit(cell id) once for every cell the segment a-b may touch: the
  // cells of its bounding box if there are few, otherwise the cells along the
  // segment and their neighbours.
  template <class F>
  void ForEachCell(Point a, Point b, F&& emit) const {
    int64_t cx0 = (std::min(a.x, b.x) - min_x) / cell,
            cx1 = (std::max(a.x, b.x) - min_x) / cell;
    int64_t cy0 = (std::min(a.y, b.y) - min_y) / cell,
            cy1 = (std::max(a.y, b.y) - min_y) / cell;
    if ((cx1 - cx0 + 1) * (cy1 - cy0 + 1) <= kMaxBoxCells) {
      for (int64_t cy = cy0; cy <= cy1; cy++) {
        for (int64_t cx = cx0; cx <= cx1; cx++) {
          emit(static_cast<uint64_t>(cy) * cols + cx);
        }
      }
      return;
    }
    // Sample the segment every half cell and take the 3x3 block around each
    // sample.
    std::vector<uint64_t> cells;
    double len = std::hypot(static_cast<double>(b.x - a.x),
                            static_cast<double>(b.y - a.y));
    uint64_t steps = static_cast<uint64_t>(len / (cell / 2.0)) + 1;
    for (uint64_t k = 0; k <= steps; k++) {
      double t = static_cast<double>(k) / steps;
      int64_t px = a.x + static_cast<int64_t>((b.x - a.x) * t),
              py = a.y + static_cast<int64_t>((b.y - a.y) * t);
      int64_t cx = (px - min_x) / cell, cy = (py - min_y) / cell;
      for (int dy = -1; dy <= 1; dy++) {
        for (int dx = -1; dx <= 1; dx++) {
          int64_t x = cx + dx, y = cy + dy;
          if (x < 0 || y < 0 || static_cast<uint64_t>(x) >= cols ||
              static_cast<uint64_t>(y) >= rows) {
            continue;
          }
          cells.push_back(static_cast<uint64_t>(y) * cols + x);
        }
      }
    }
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    for (uint64_t c : cells) {
      emit(c);
    }
  }
};

// Cells with more edges than this test only the pairs whose x ranges overlap.
constexpr size_t kSweepThreshold = 16;

// Granularity of the loops over the edges that list their grid cells.
constexpr size_t kEdgeCellGrain = 1024;

// Exact test of the edges e1 < e2: appends their crossing to out if they cross
// properly, and counts the pair in num_degenerate if they only touch or overlap
// (an endpoint on the other segment, or collinear overlap). Edges with a common
// endpoint are skipped.
void TestEdgePair(const Embedding& emb, uint32_t e1, uint32_t e2,
                  parlay::sequence<Crossing>& out,
                  std::atomic<uint64_t>& num_degenerate) {
  uint32_t a1 = emb.edge_u[e1], b1 = emb.edge_v[e1], a2 = emb.edge_u[e2],
           b2 = emb.edge_v[e2];
  if (a1 == a2 || a1 == b2 || b1 == a2 || b1 == b2) {
    return;
  }
  Point a = emb.coords[a1], b = emb.coords[b1], c = emb.coords[a2],
        d = emb.coords[b2];
  if (std::max(a.x, b.x) < std::min(c.x, d.x) ||
      std::max(c.x, d.x) < std::min(a.x, b.x) ||
      std::max(a.y, b.y) < std::min(c.y, d.y) ||
      std::max(c.y, d.y) < std::min(a.y, b.y)) {
    return;  // disjoint bounding boxes
  }
  Int128 o1 = Orient(a, b, c), o2 = Orient(a, b, d), o3 = Orient(c, d, a),
         o4 = Orient(c, d, b);
  int s1 = Sign(o1), s2 = Sign(o2), s3 = Sign(o3), s4 = Sign(o4);
  if (s1 * s2 < 0 && s3 * s4 < 0) {
    // c and d lie strictly on different sides of a-b, and a and b strictly on
    // different sides of c-d.
    Crossing x;
    x.e1 = e1;
    x.e2 = e2;
    x.t1 = static_cast<double>(static_cast<long double>(o3) /
                               static_cast<long double>(o3 - o4));
    x.t2 = static_cast<double>(static_cast<long double>(o1) /
                               static_cast<long double>(o1 - o2));
    x.ccw = Cross(b.x - a.x, b.y - a.y, d.x - c.x, d.y - c.y) > 0;
    out.push_back(x);
  } else if (s1 * s2 <= 0 && s3 * s4 <= 0) {
    num_degenerate++;
  }
}

// Lists every edge in the grid cells it touches: the keys (cell << 32 | edge),
// unsorted. The cells are counted per edge first, then written at the edge's
// offset.
parlay::sequence<uint64_t> CellEdgeKeys(const Embedding& emb,
                                        const CrossingGrid& grid) {
  const uint32_t m = emb.num_edges;
  auto for_each_cell = [&](uint32_t e, auto&& emit) {
    grid.ForEachCell(emb.coords[emb.edge_u[e]], emb.coords[emb.edge_v[e]],
                     emit);
  };
  parlay::sequence<uint64_t> offset;
  {
    parlay::sequence<uint64_t> count = parlay::tabulate(
        m,
        [&](uint32_t e) {
          uint64_t c = 0;
          for_each_cell(e, [&](uint64_t) { c++; });
          return c;
        },
        kEdgeCellGrain);
    auto [prefix, total] = parlay::scan(count);
    offset = parlay::sequence<uint64_t>(m + 1);
    parlay::parallel_for(0, m, [&](size_t e) { offset[e] = prefix[e]; });
    offset[m] = total;
  }
  parlay::sequence<uint64_t> keys(offset[m]);
  parlay::parallel_for(
      0, m,
      [&](size_t e) {
        uint64_t o = offset[e];
        for_each_cell(static_cast<uint32_t>(e),
                      [&](uint64_t c) { keys[o++] = (c << 32) | e; });
      },
      kEdgeCellGrain);
  return keys;
}

// The crossings among the edges of one cell, keys[lo .. hi). A pair that shares
// several cells is reported in each of them.
parlay::sequence<Crossing> CellCrossings(
    const Embedding& emb, const parlay::sequence<uint64_t>& keys, size_t lo,
    size_t hi, std::atomic<uint64_t>& num_degenerate) {
  parlay::sequence<Crossing> out;
  if (hi - lo <= kSweepThreshold) {
    for (size_t i = lo; i < hi; i++) {
      for (size_t j = i + 1; j < hi; j++) {
        TestEdgePair(emb, static_cast<uint32_t>(keys[i]),
                     static_cast<uint32_t>(keys[j]), out, num_degenerate);
      }
    }
    return out;
  }
  // Crowded cell: sweep over x and test only the pairs whose x ranges overlap.
  // The x range and the id of every edge: (min x, max x, edge).
  std::vector<std::tuple<int64_t, int64_t, uint32_t>> ranges;
  ranges.reserve(hi - lo);
  for (size_t i = lo; i < hi; i++) {
    uint32_t e = static_cast<uint32_t>(keys[i]);
    int64_t x1 = emb.coords[emb.edge_u[e]].x, x2 = emb.coords[emb.edge_v[e]].x;
    ranges.emplace_back(std::min(x1, x2), std::max(x1, x2), e);
  }
  std::sort(ranges.begin(), ranges.end());
  for (size_t p = 0; p < ranges.size(); p++) {
    for (size_t q = p + 1;
         q < ranges.size() && std::get<0>(ranges[q]) <= std::get<1>(ranges[p]);
         q++) {
      uint32_t a = std::get<2>(ranges[p]), b = std::get<2>(ranges[q]);
      TestEdgePair(emb, std::min(a, b), std::max(a, b), out, num_degenerate);
    }
  }
  return out;
}

// -profile only: the number of edge pairs over all cells (what testing every
// pair of a cell would cost) and the size of the largest cell.
std::pair<uint64_t, uint64_t> CellPairStats(
    const parlay::sequence<size_t>& starts, size_t num_keys) {
  auto cell_sizes = parlay::tabulate(starts.size(), [&](size_t ci) {
    size_t lo = starts[ci],
           hi = ci + 1 < starts.size() ? starts[ci + 1] : num_keys;
    return static_cast<uint64_t>(hi - lo);
  });
  uint64_t pairs = parlay::reduce(
      parlay::map(cell_sizes, [](uint64_t k) { return k * (k - 1) / 2; }));
  return {pairs, parlay::reduce(cell_sizes, parlay::maxm<uint64_t>())};
}

// Finds all proper crossings and stores them in emb.crossings sorted by (e1,
// e2): every edge is listed in the grid cells it touches, the pairs of edges
// sharing a cell are tested exactly, and pairs found in several cells are
// deduplicated.
void FindCrossings(Embedding& emb) {
  const double t0 = Now();
  const CrossingGrid grid(emb);
  parlay::sequence<uint64_t> keys = CellEdgeKeys(emb, grid);
  const double t1 = Now();
  parlay::integer_sort_inplace(keys);
  const double t2 = Now();
  const size_t num_keys = keys.size();
  auto cell_of = [&](size_t i) { return keys[i] >> 32; };
  // The first key of every non-empty cell.
  auto starts =
      parlay::pack_index<size_t>(parlay::tabulate(num_keys, [&](size_t i) {
        return i == 0 || cell_of(i) != cell_of(i - 1);
      }));
  std::pair<uint64_t, uint64_t> stats{0, 0};
  if (g_params.profile) {
    stats = CellPairStats(starts, num_keys);
  }
  const double t3 = Now();
  std::atomic<uint64_t> num_degenerate{0};
  auto per_cell = parlay::tabulate(starts.size(), [&](size_t ci) {
    size_t lo = starts[ci],
           hi = ci + 1 < starts.size() ? starts[ci + 1] : num_keys;
    return CellCrossings(emb, keys, lo, hi, num_degenerate);
  });
  const double t4 = Now();
  auto all = parlay::sort(parlay::flatten(per_cell),
                          [](const Crossing& p, const Crossing& q) {
                            return p.e1 != q.e1 ? p.e1 < q.e1 : p.e2 < q.e2;
                          });
  auto unique = parlay::filter(
      parlay::tabulate(all.size(), [](size_t i) { return i; }), [&](size_t i) {
        return i == 0 || all[i].e1 != all[i - 1].e1 ||
               all[i].e2 != all[i - 1].e2;
      });
  emb.crossings.resize(unique.size());
  parlay::parallel_for(0, unique.size(),
                       [&](size_t i) { emb.crossings[i] = all[unique[i]]; });
  emb.degenerate = num_degenerate;
  if (g_params.profile) {
    fprintf(stderr,
            "[prof] crossings: cells+keys %.3fs sort %.3fs pair tests %.3fs "
            "dedup %.3fs | non-empty cells %zu, "
            "all pairs %llu, largest cell %llu edges\n",
            t1 - t0, t2 - t1, t4 - t3, Now() - t4, starts.size(),
            static_cast<unsigned long long>(stats.first),
            static_cast<unsigned long long>(stats.second));
  }
  fprintf(stderr,
          "crossings: grid %llux%llu cell=%lld, listed %zu, proper %zu, "
          "degenerate %llu\n",
          static_cast<unsigned long long>(grid.cols),
          static_cast<unsigned long long>(grid.rows),
          static_cast<long long>(grid.cell), num_keys, emb.crossings.size(),
          static_cast<unsigned long long>(emb.degenerate));
}

}  // namespace

void BuildEmbedding(Embedding& emb, const InputGraph& input) {
  emb.num_vertices = input.num_vertices;
  emb.num_edges = input.edge_u.size();
  const double t_start = Now();
  ParallelCopy(emb.edge_u, input.edge_u);
  ParallelCopy(emb.edge_v, input.edge_v);
  const double t_copied = Now();
  Perturb(emb, input);
  const double t_perturbed = Now();
  BuildAdjacency(emb);
  const double t_adjacency = Now();
  SortAdjacencyAndRotation(emb);
  const double t_rotation = Now();
  if (g_params.profile) {
    fprintf(stderr,
            "[prof] embedding: copy %.3fs perturb %.3fs adjacency %.3fs "
            "sort+rotation %.3fs\n",
            t_copied - t_start, t_perturbed - t_copied,
            t_adjacency - t_perturbed, t_rotation - t_adjacency);
  }
  FindCrossings(emb);
  // The per-edge crossing lists are read only when the root tasks are created
  // (TopLevelTasks). With contraction the nested dissection runs on the
  // contracted graph, which builds its own lists, so the full graph needs them
  // only for -contract 0.
  if (!g_params.contract) {
    CrossingListsByEdge(emb.num_edges, emb.crossings, emb.cross_first,
                        emb.cross_list);
  }
  fprintf(stderr, "[time] perturbation+rotation %.3fs crossings %.3fs\n",
          t_rotation - t_start, Now() - t_rotation);
}

void ComputeCore(const Embedding& emb) {
  uint32_t n = emb.num_vertices;
  g_non_core = parlay::sequence<uint8_t>(n, 0);
  g_peel_round = parlay::sequence<uint32_t>(n, 0);
  // Pendant trees: repeatedly peel the vertices of (remaining) degree <= 1.
  parlay::sequence<uint32_t> degree = parlay::tabulate(
      n, [&](uint32_t v) { return emb.adj_first[v + 1] - emb.adj_first[v]; });
  parlay::sequence<uint32_t> frontier =
      parlay::filter(parlay::tabulate(n, [](uint32_t v) { return v; }),
                     [&](uint32_t v) { return degree[v] <= 1; });
  uint64_t num_tree = 0;
  int rounds = 0;
  while (!frontier.empty()) {
    num_tree += frontier.size();
    rounds++;
    parlay::parallel_for(0, frontier.size(), [&](size_t i) {
      g_non_core[frontier[i]] = 1;
      g_peel_round[frontier[i]] = rounds;
    });
    // The next frontier: the neighbours whose degree drops to 1.
    frontier = ExpandFrontier<uint32_t>(
        frontier, [&](uint32_t v, parlay::sequence<uint32_t>& out) {
          for (uint32_t a = emb.adj_first[v]; a < emb.adj_first[v + 1]; a++) {
            uint32_t w = emb.adj[a];
            if (g_non_core[w]) {
              continue;
            }
            if (__atomic_sub_fetch(&degree[w], 1, __ATOMIC_RELAXED) == 1) {
              out.push_back(w);
            }
          }
        });
  }
  // Chain interiors: the remaining vertices of degree 2.
  parlay::parallel_for(0, n, [&](size_t v) {
    if (!g_non_core[v] && degree[v] == 2) {
      g_non_core[v] = 2;
    }
  });
  uint64_t num_chain = parlay::reduce(parlay::map(
      g_non_core, [](uint8_t c) { return static_cast<uint64_t>(c == 2); }));
  fprintf(stderr,
          "core: %llu pendant tree vertices (%d rounds), %llu chain interiors, "
          "core %llu of %u (%.1f%%)\n",
          static_cast<unsigned long long>(num_tree), rounds,
          static_cast<unsigned long long>(num_chain),
          static_cast<unsigned long long>(n - num_tree - num_chain), n,
          100.0 * (n - num_tree - num_chain) / n);
}

}  // namespace planarcutter
