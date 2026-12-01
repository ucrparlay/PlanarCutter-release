// Reads the road graph (.bin, or DIMACS text parsed in parallel), relabels its
// vertices in Morton order, and reads and writes order files.
#include "src/graph/graph.h"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace planarcutter {

PodVector<uint32_t> g_orig_id;

namespace {

// An edge as (u, v, weight) with u <= v.
using WeightedEdge = std::tuple<uint32_t, uint32_t, uint32_t>;

// Edge weights of a .bin file are clamped to [1, kMaxBinWeight].
constexpr uint32_t kMaxBinWeight = 1000000000u;

// Returns the contents of a text file followed by a terminating NUL, read in
// parallel; exits if the file cannot be read.
PodVector<char> ReadFile(const std::string& file) {
  const int fd = open(file.c_str(), O_RDONLY);
  struct stat st;
  if (fd < 0 || fstat(fd, &st) != 0) {
    perror(file.c_str());
    exit(1);
  }
  const size_t size = st.st_size;
  PodVector<char> contents(size + 1);
  const bool ok = ParallelPread(fd, contents.data(), 1, size, 0);
  close(fd);
  if (!ok) {
    fprintf(stderr, "%s: read error\n", file.c_str());
    exit(1);
  }
  contents[size] = '\0';
  return contents;
}

// Clamps a weight to [1, kMaxBinWeight]; a closed direction stays closed.
inline uint32_t ClampWeight(uint32_t w) {
  return w == kClosedWeight
             ? w
             : std::min<uint32_t>(std::max<uint32_t>(1, w), kMaxBinWeight);
}

// Loads the binary format described in graph.h. Returns false if the file
// cannot be opened or is too short. Orients the edges so that u <= v and
// clamps the weights.
bool LoadBin(const std::string& file, InputGraph& input, bool reverse_weights) {
  const int fd = open(file.c_str(), O_RDONLY);
  struct stat st;
  if (fd < 0 || fstat(fd, &st) != 0) {
    if (fd >= 0) {
      close(fd);
    }
    return false;
  }
  uint64_t header[2];
  if (pread(fd, header, 16, 0) != 16) {
    close(fd);
    return false;
  }
  const uint64_t n = header[0], m = header[1];
  // The reverse weights are there if the file is 4m bytes longer than without.
  const bool has_back = static_cast<uint64_t>(st.st_size) ==
                        16 + 16 * n + 16 * m;
  const bool read_back = reverse_weights && has_back;
  input.num_vertices = n;
  // Byte offsets of the arrays. The OSM ids, which follow the header, are
  // skipped.
  const uint64_t lat_offset = 16 + 8 * n;
  const uint64_t lon_offset = lat_offset + 4 * n;
  const uint64_t u_offset = lon_offset + 4 * n;
  const uint64_t v_offset = u_offset + 4 * m;
  const uint64_t weight_offset = v_offset + 4 * m;
  input.lat.resize(n);
  input.lon.resize(n);
  input.edge_u.resize(m);
  input.edge_v.resize(m);
  input.edge_weight.resize(m);
  if (read_back) {
    input.edge_weight_back.resize(m);
  }
  // The arrays, all of 4-byte elements, are read concurrently.
  struct Array {
    void* dst;
    uint64_t count, offset;
  };
  const Array arrays[] = {
      {input.lat.data(), n, lat_offset},
      {input.lon.data(), n, lon_offset},
      {input.edge_u.data(), m, u_offset},
      {input.edge_v.data(), m, v_offset},
      {input.edge_weight.data(), m, weight_offset},
      {input.edge_weight_back.data(), m, weight_offset + 4 * m}};
  const int num_arrays = read_back ? 6 : 5;
  bool ok[6];
  parlay::parallel_for(
      0, num_arrays,
      [&](size_t i) {
        ok[i] = ParallelPread(fd, arrays[i].dst, 4, arrays[i].count,
                              arrays[i].offset);
      },
      1);
  close(fd);
  for (int i = 0; i < num_arrays; i++) {
    if (!ok[i]) {
      return false;
    }
  }
  input.x.resize(n);
  input.y.resize(n);
  parlay::parallel_for(0, n, [&](size_t v) {
    input.x[v] = llround(static_cast<double>(input.lon[v]) * 1e6);
    input.y[v] = llround(static_cast<double>(input.lat[v]) * 1e6);
  });
  parlay::parallel_for(0, m, [&](size_t e) {
    if (input.edge_u[e] > input.edge_v[e]) {
      std::swap(input.edge_u[e], input.edge_v[e]);
      if (read_back) {
        std::swap(input.edge_weight[e], input.edge_weight_back[e]);
      }
    }
    input.edge_weight[e] = ClampWeight(input.edge_weight[e]);
    if (read_back) {
      input.edge_weight_back[e] = ClampWeight(input.edge_weight_back[e]);
    }
  });
  return true;
}

// Splits text into chunks for parallel parsing. Returns the chunk boundaries
// (one more than the number of chunks); every inner boundary directly follows
// a newline.
std::vector<size_t> LineChunks(const char* text, size_t len) {
  constexpr size_t kMinChunkBytes = 1 << 22, kMaxChunks = 1024;
  const size_t num_chunks =
      std::max<size_t>(1, std::min<size_t>(kMaxChunks, len / kMinChunkBytes));
  std::vector<size_t> bounds(num_chunks + 1, 0);
  bounds[num_chunks] = len;
  for (size_t i = 1; i < num_chunks; i++) {
    size_t pos = len * i / num_chunks;
    while (pos < len && text[pos] != '\n') {
      pos++;
    }
    bounds[i] = std::min(len, pos + 1);
  }
  return bounds;
}

// Parses the integer at p, after any leading spaces, and moves p past it.
long ParseInt(const char*& p) {
  while (*p == ' ') {
    p++;
  }
  return strtol(p, const_cast<char**>(&p), 10);
}

// Moves p to the start of the next line.
void SkipLine(const char*& p, const char* end) {
  while (p < end && *p != '\n') {
    p++;
  }
  p++;
}

// Reads the DIMACS graph file: the problem line "p sp <n> <m>" and the arc
// lines "a <u> <v> <weight>" with 1-based vertices. An edge usually appears as
// two arcs and may be repeated; loops are dropped, and of duplicate edges the
// one with the smallest weight is kept.
void LoadDimacsEdges(const std::string& file, InputGraph& input) {
  const PodVector<char> contents = ReadFile(file);
  const char* base = contents.data();
  const size_t len = contents.size() - 1;
  const char* text_end = base + len;
  {
    const char* p = base;
    while (p < text_end && *p != 'p') {
      SkipLine(p, text_end);
    }
    if (p < text_end) {
      p += 5;  // skips "p sp "
      input.num_vertices = strtol(p, nullptr, 10);
    }
  }
  const std::vector<size_t> bounds = LineChunks(base, len);
  const size_t num_chunks = bounds.size() - 1;
  std::vector<std::vector<WeightedEdge>> chunk_edges(num_chunks);
  parlay::parallel_for(
      0, num_chunks,
      [&](size_t i) {
        const char* p = base + bounds[i];
        const char* end = base + bounds[i + 1];
        while (p < end) {
          if (*p == 'a') {
            p++;
            uint32_t u = ParseInt(p) - 1, v = ParseInt(p) - 1, w = ParseInt(p);
            if (u != v) {
              chunk_edges[i].emplace_back(std::min(u, v), std::max(u, v), w);
            }
          }
          SkipLine(p, end);
        }
      },
      1);
  // After sorting by (u, v, weight), the first edge of each (u, v) run has the
  // smallest weight.
  parlay::sequence<WeightedEdge> edges =
      parlay::sort(parlay::flatten(chunk_edges));
  auto is_first = parlay::tabulate(edges.size(), [&](size_t i) {
    return static_cast<bool>(
        i == 0 || std::get<0>(edges[i - 1]) != std::get<0>(edges[i]) ||
        std::get<1>(edges[i - 1]) != std::get<1>(edges[i]));
  });
  auto unique_edges = parlay::pack(edges, is_first);
  input.edge_u.resize(unique_edges.size());
  input.edge_v.resize(unique_edges.size());
  input.edge_weight.resize(unique_edges.size());
  parlay::parallel_for(0, unique_edges.size(), [&](size_t i) {
    auto [u, v, w] = unique_edges[i];
    input.edge_u[i] = u;
    input.edge_v[i] = v;
    input.edge_weight[i] = std::max(w, 1u);
  });
}

// Reads the DIMACS coordinate file: lines "v <id> <x> <y>" with 1-based ids
// and coordinates in micro-degrees (x = longitude, y = latitude). Vertices
// without a line get (0, 0). Needs input.num_vertices.
void LoadDimacsCoordinates(const std::string& file, InputGraph& input) {
  const PodVector<char> contents = ReadFile(file);
  const char* base = contents.data();
  const size_t len = contents.size() - 1;
  ParallelAssign(input.lat, input.num_vertices, 0.0f);
  ParallelAssign(input.lon, input.num_vertices, 0.0f);
  ParallelAssign(input.x, input.num_vertices, int64_t{0});
  ParallelAssign(input.y, input.num_vertices, int64_t{0});
  const std::vector<size_t> bounds = LineChunks(base, len);
  parlay::parallel_for(
      0, bounds.size() - 1,
      [&](size_t i) {
        const char* p = base + bounds[i];
        const char* end = base + bounds[i + 1];
        while (p < end) {
          if (*p == 'v') {
            p++;
            const uint32_t id = ParseInt(p) - 1;
            long x = ParseInt(p), y = ParseInt(p);
            if (id < input.num_vertices) {
              input.lon[id] = x / 1e6f;
              input.lat[id] = y / 1e6f;
              input.x[id] = x;
              input.y[id] = y;
            }
          }
          SkipLine(p, end);
        }
      },
      1);
}

// Spreads the 16 low bits of v to the even bit positions (bit i -> bit 2i).
inline uint64_t SpreadBits(uint32_t v) {
  uint64_t x = v;
  x = (x | (x << 16)) & 0x0000FFFF0000FFFFull;
  x = (x | (x << 8)) & 0x00FF00FF00FF00FFull;
  x = (x | (x << 4)) & 0x0F0F0F0F0F0F0F0Full;
  x = (x | (x << 2)) & 0x3333333333333333ull;
  x = (x | (x << 1)) & 0x5555555555555555ull;
  return x;
}

}  // namespace

InputGraph LoadGraph(const std::string& prefix, bool reverse_weights) {
  InputGraph input;
  if (LoadBin(prefix + ".bin", input, reverse_weights)) {
    return input;
  }
  LoadDimacsEdges(prefix + ".dist.gr", input);
  LoadDimacsCoordinates(prefix + ".co", input);
  return input;
}

// The Morton key of a vertex interleaves the bits of its coordinates, each
// quantized to 16 bits relative to the longer extent of the bounding box.
// Vertices with equal keys keep their input order.
void MortonRelabel(InputGraph& input) {
  const uint32_t n = input.num_vertices;
  const int64_t min_x = parlay::reduce(input.x, parlay::minm<int64_t>()),
                min_y = parlay::reduce(input.y, parlay::minm<int64_t>());
  const int64_t max_x = parlay::reduce(input.x, parlay::maxm<int64_t>()),
                max_y = parlay::reduce(input.y, parlay::maxm<int64_t>());
  const double scale =
      65535.0 / std::max<int64_t>(1, std::max(max_x - min_x, max_y - min_y));
  auto keyed = parlay::tabulate(n, [&](uint32_t v) {
    const uint32_t qx = static_cast<uint32_t>((input.x[v] - min_x) * scale),
                   qy = static_cast<uint32_t>((input.y[v] - min_y) * scale);
    return std::pair<uint64_t, uint32_t>(SpreadBits(qx) | (SpreadBits(qy) << 1),
                                         v);
  });
  auto sorted = parlay::stable_integer_sort(
      keyed, [](const std::pair<uint64_t, uint32_t>& p) { return p.first; });
  g_orig_id.resize(n);
  PodVector<uint32_t> new_id(n);
  parlay::parallel_for(0, n, [&](size_t i) {
    g_orig_id[i] = sorted[i].second;
    new_id[sorted[i].second] = i;
  });

  InputGraph out;
  out.num_vertices = n;
  out.x.resize(n);
  out.y.resize(n);
  out.lat.resize(n);
  out.lon.resize(n);
  parlay::parallel_for(0, n, [&](size_t i) {
    const uint32_t v = g_orig_id[i];
    out.x[i] = input.x[v];
    out.y[i] = input.y[v];
    out.lat[i] = input.lat[v];
    out.lon[i] = input.lon[v];
  });

  // Rename the edges and sort them by (u, v) again.
  const size_t m = input.edge_u.size();
  if (input.edge_weight_back.empty()) {
    auto renamed = parlay::tabulate(m, [&](size_t e) {
      const uint32_t a = new_id[input.edge_u[e]], b = new_id[input.edge_v[e]];
      return WeightedEdge(std::min(a, b), std::max(a, b), input.edge_weight[e]);
    });
    auto edges =
        parlay::sort(renamed, [](const WeightedEdge& p, const WeightedEdge& q) {
          return std::get<0>(p) != std::get<0>(q)
                     ? std::get<0>(p) < std::get<0>(q)
                     : std::get<1>(p) < std::get<1>(q);
        });
    out.edge_u.resize(m);
    out.edge_v.resize(m);
    out.edge_weight.resize(m);
    parlay::parallel_for(0, m, [&](size_t i) {
      out.edge_u[i] = std::get<0>(edges[i]);
      out.edge_v[i] = std::get<1>(edges[i]);
      out.edge_weight[i] = std::get<2>(edges[i]);
    });
  } else {
    // The same with the reverse weights, which swap with the endpoints.
    using DirectedEdge = std::tuple<uint32_t, uint32_t, uint32_t, uint32_t>;
    auto renamed = parlay::tabulate(m, [&](size_t e) {
      const uint32_t a = new_id[input.edge_u[e]], b = new_id[input.edge_v[e]];
      const uint32_t w = input.edge_weight[e];
      const uint32_t w_back = input.edge_weight_back[e];
      return a <= b ? DirectedEdge(a, b, w, w_back)
                    : DirectedEdge(b, a, w_back, w);
    });
    auto edges =
        parlay::sort(renamed, [](const DirectedEdge& p, const DirectedEdge& q) {
          return std::get<0>(p) != std::get<0>(q)
                     ? std::get<0>(p) < std::get<0>(q)
                     : std::get<1>(p) < std::get<1>(q);
        });
    out.edge_u.resize(m);
    out.edge_v.resize(m);
    out.edge_weight.resize(m);
    out.edge_weight_back.resize(m);
    parlay::parallel_for(0, m, [&](size_t i) {
      out.edge_u[i] = std::get<0>(edges[i]);
      out.edge_v[i] = std::get<1>(edges[i]);
      out.edge_weight[i] = std::get<2>(edges[i]);
      out.edge_weight_back[i] = std::get<3>(edges[i]);
    });
  }
  input = std::move(out);
}

void SaveOrder(const std::string& file, const PodVector<unsigned>& order) {
  std::vector<unsigned> input_ids(order.size());
  parlay::parallel_for(0, order.size(),
                       [&](size_t i) { input_ids[i] = g_orig_id[order[i]]; });
  FILE* fp = fopen(file.c_str(), "wb");
  if (!fp) {
    perror(file.c_str());
    exit(1);
  }
  fwrite(input_ids.data(), 4, input_ids.size(), fp);
  fclose(fp);
}

bool LoadOrder(const std::string& file, std::vector<unsigned>& order,
               uint32_t n) {
  const int fd = open(file.c_str(), O_RDONLY);
  if (fd < 0) {
    return false;
  }
  order.resize(n);
  const bool ok = ParallelPread(fd, order.data(), 4, n, 0);
  close(fd);
  return ok;
}

}  // namespace planarcutter
