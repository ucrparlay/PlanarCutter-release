// graph2bin: converts the DIMACS road graphs to the .bin format of
// planarcutter.
//
//   graph2bin dimacs GRAPH.gr COORDS.co OUT.bin    9th DIMACS Challenge
//   graph2bin metis GRAPH.graph COORDS.xyz OUT.bin 10th DIMACS Challenge
//   graph2bin mtx GRAPH.mtx COORDS.mtx OUT.bin     10th DIMACS Challenge, as
//                                                  mirrored by SuiteSparse
//
// The output is the graph the paper used (scripts/get_graphs.sh checks the
// MD5 sums):
//   dimacs  the arcs "a u v w" as undirected edges, the coordinates "v id x y"
//           in micro-degrees;
//   metis   the unweighted METIS graph with the coordinates "x y z" in units
//           of 1e-5 degrees; the weight of an edge is its length in meters,
//           rounded, from the equirectangular approximation;
//   mtx     the same graph as metis, read from the Matrix Market files of the
//           SuiteSparse collection (lower triangle of the adjacency matrix,
//           and an n x 2 array with the x and then the y coordinates).
// Loops are dropped, of parallel edges the one with the smallest weight is
// kept, and weights are clamped to 1e9. The edges are sorted by (u, v), u < v,
// and the vertex ids of the .bin header are 0 .. n-1.
//
// .bin layout: uint64_t n, m; uint64_t id[n]; float lat[n], lon[n];
// uint32_t edge_u[m], edge_v[m], weight[m].
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

namespace {

constexpr uint64_t kMaxWeight = 1000000000;

struct Graph {
  uint64_t num_vertices = 0;
  // Coordinates in micro-degrees.
  std::vector<int64_t> x, y;
  // Edges as (u << 32 | v) with u < v, and their weights.
  std::vector<uint64_t> key;
  std::vector<uint32_t> weight;
};

[[noreturn]] void Fail(const std::string& message) {
  fprintf(stderr, "graph2bin: %s\n", message.c_str());
  exit(1);
}

// Returns the contents of a file followed by a terminating NUL.
std::vector<char> ReadFile(const std::string& file) {
  FILE* fp = fopen(file.c_str(), "rb");
  if (!fp) {
    perror(file.c_str());
    exit(1);
  }
  fseek(fp, 0, SEEK_END);
  const size_t size = ftell(fp);
  fseek(fp, 0, SEEK_SET);
  std::vector<char> contents(size + 1);
  if (fread(contents.data(), 1, size, fp) != size) {
    Fail(file + ": read error");
  }
  contents[size] = '\0';
  fclose(fp);
  return contents;
}

const char* NextLine(const char* p) {
  while (*p && *p != '\n') {
    p++;
  }
  return *p ? p + 1 : p;
}

void AddEdge(Graph& g, uint64_t u, uint64_t v, uint64_t weight) {
  if (u == v) {
    return;
  }
  if (u > v) {
    std::swap(u, v);
  }
  if (v >= g.num_vertices) {
    Fail("edge to vertex " + std::to_string(v + 1) + " of " +
         std::to_string(g.num_vertices));
  }
  g.key.push_back(u << 32 | v);
  g.weight.push_back(std::min(weight, kMaxWeight));
}

// The length in meters of every edge, for the unweighted DIMACS10 graphs.
void SetLengths(Graph& g) {
  g.weight.resize(g.key.size());
  for (size_t e = 0; e < g.key.size(); e++) {
    const uint64_t u = g.key[e] >> 32, v = g.key[e] & 0xFFFFFFFFu;
    const double lat = (g.y[u] + g.y[v]) * 0.5e-6 * M_PI / 180.0;
    const double dx = (g.x[u] - g.x[v]) * 1e-6 * 111320.0 * cos(lat);
    const double dy = (g.y[u] - g.y[v]) * 1e-6 * 110574.0;
    g.weight[e] = static_cast<uint32_t>(std::min<double>(
        kMaxWeight, std::max(1.0, round(sqrt(dx * dx + dy * dy)))));
  }
}

// 9th DIMACS Challenge: "p sp n m", "a u v w"; "v id x y".
void ReadDimacs(const std::string& gr, const std::string& co, Graph& g) {
  {
    const std::vector<char> text = ReadFile(gr);
    for (const char* p = text.data(); *p; p = NextLine(p)) {
      if (*p == 'p') {
        const char* q = p + 1;
        while (*q == ' ') {
          q++;
        }
        while (*q && *q != ' ') {  // the problem type, "sp"
          q++;
        }
        g.num_vertices = strtoull(q, nullptr, 10);
      } else if (*p == 'a') {
        char* q;
        const uint64_t u = strtoull(p + 1, &q, 10) - 1;
        const uint64_t v = strtoull(q, &q, 10) - 1;
        AddEdge(g, u, v, strtoull(q, &q, 10));
      }
    }
  }
  g.x.assign(g.num_vertices, 0);
  g.y.assign(g.num_vertices, 0);
  const std::vector<char> text = ReadFile(co);
  for (const char* p = text.data(); *p; p = NextLine(p)) {
    if (*p == 'v') {
      char* q;
      const uint64_t id = strtoull(p + 1, &q, 10) - 1;
      const int64_t x = strtoll(q, &q, 10), y = strtoll(q, &q, 10);
      if (id < g.num_vertices) {
        g.x[id] = x;
        g.y[id] = y;
      }
    }
  }
}

// 10th DIMACS Challenge: METIS adjacency lists and "x y z" lines.
void ReadMetis(const std::string& graph, const std::string& xyz, Graph& g) {
  {
    const std::vector<char> text = ReadFile(xyz);
    const char* p = text.data();
    const char* end = p + text.size() - 1;
    while (p < end) {
      while (p < end && (*p == ' ' || *p == '\n' || *p == '\r')) {
        p++;
      }
      if (p >= end) {
        break;
      }
      char* q;
      const long x = strtol(p, &q, 10), y = strtol(q, &q, 10);
      strtod(q, &q);  // z
      p = q;
      g.x.push_back(x * 10);
      g.y.push_back(y * 10);
    }
  }
  const std::vector<char> text = ReadFile(graph);
  const char* p = text.data();
  const char* end = p + text.size() - 1;
  while (*p == '%') {
    p = NextLine(p);
  }
  char* q;
  g.num_vertices = strtoull(p, &q, 10);
  p = NextLine(q);
  if (g.x.size() != g.num_vertices) {
    Fail(xyz + ": " + std::to_string(g.x.size()) + " coordinates for " +
         std::to_string(g.num_vertices) + " vertices");
  }
  for (uint64_t u = 0; u < g.num_vertices && p < end; u++) {
    while (*p == ' ') {
      p++;
    }
    while (p < end && *p != '\n') {
      const uint64_t v = strtoull(p, &q, 10) - 1;
      p = q;
      if (v > u) {
        AddEdge(g, u, v, 0);
      }
      while (*p == ' ' || *p == '\r') {
        p++;
      }
    }
    p++;
  }
  SetLengths(g);
}

// The SuiteSparse copy of a 10th DIMACS Challenge graph: a symmetric pattern
// matrix "i j" (1-based) and a dense n x 2 array, column-major.
void ReadMtx(const std::string& graph, const std::string& coords, Graph& g) {
  {
    const std::vector<char> text = ReadFile(coords);
    const char* p = text.data();
    while (*p == '%') {
      p = NextLine(p);
    }
    char* q;
    g.num_vertices = strtoull(p, &q, 10);
    if (strtoull(q, &q, 10) != 2) {
      Fail(coords + ": not an n x 2 array");
    }
    p = NextLine(q);
    std::vector<int64_t> values;
    values.reserve(2 * g.num_vertices);
    while (values.size() < 2 * g.num_vertices) {
      const double value = strtod(p, &q);
      if (q == p) {
        Fail(coords + ": too few coordinates");
      }
      values.push_back(llround(value) * 10);
      p = q;
    }
    g.x.assign(values.begin(), values.begin() + g.num_vertices);
    g.y.assign(values.begin() + g.num_vertices, values.end());
  }
  const std::vector<char> text = ReadFile(graph);
  const char* p = text.data();
  while (*p == '%') {
    p = NextLine(p);
  }
  char* q;
  if (strtoull(p, &q, 10) != g.num_vertices) {
    Fail(graph + ": the matrix does not match the coordinates");
  }
  strtoull(q, &q, 10);
  const uint64_t entries = strtoull(q, &q, 10);
  p = NextLine(q);
  for (uint64_t k = 0; k < entries && *p; k++, p = NextLine(p)) {
    const uint64_t i = strtoull(p, &q, 10) - 1;
    const uint64_t j = strtoull(q, &q, 10) - 1;
    AddEdge(g, i, j, 0);
  }
  SetLengths(g);
}

void WriteBin(const Graph& g, const std::string& file) {
  // Sorting by (key, weight) puts the lightest copy of an edge first.
  std::vector<uint64_t> idx(g.key.size());
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](uint64_t a, uint64_t b) {
    return g.key[a] != g.key[b] ? g.key[a] < g.key[b]
                                : g.weight[a] < g.weight[b];
  });
  std::vector<uint32_t> edge_u, edge_v, weight;
  for (size_t i = 0; i < idx.size(); i++) {
    if (i > 0 && g.key[idx[i]] == g.key[idx[i - 1]]) {
      continue;
    }
    edge_u.push_back(g.key[idx[i]] >> 32);
    edge_v.push_back(static_cast<uint32_t>(g.key[idx[i]]));
    weight.push_back(g.weight[idx[i]]);
  }
  const uint64_t n = g.num_vertices, m = edge_u.size();
  std::vector<float> lat(n), lon(n);
  std::vector<uint64_t> id(n);
  for (uint64_t v = 0; v < n; v++) {
    lat[v] = g.y[v] / 1e6;
    lon[v] = g.x[v] / 1e6;
    id[v] = v;
  }
  FILE* fp = fopen(file.c_str(), "wb");
  if (!fp) {
    perror(file.c_str());
    exit(1);
  }
  fwrite(&n, 8, 1, fp);
  fwrite(&m, 8, 1, fp);
  fwrite(id.data(), 8, n, fp);
  fwrite(lat.data(), 4, n, fp);
  fwrite(lon.data(), 4, n, fp);
  fwrite(edge_u.data(), 4, m, fp);
  fwrite(edge_v.data(), 4, m, fp);
  if (fwrite(weight.data(), 4, m, fp) != m || fclose(fp) != 0) {
    Fail(file + ": write error");
  }
  printf("%s: n=%llu m=%llu\n", file.c_str(),
         static_cast<unsigned long long>(n),
         static_cast<unsigned long long>(m));
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 5) {
    fprintf(stderr,
            "usage: graph2bin dimacs GRAPH.gr COORDS.co OUT.bin\n"
            "       graph2bin metis GRAPH.graph COORDS.xyz OUT.bin\n"
            "       graph2bin mtx GRAPH.mtx COORDS.mtx OUT.bin\n");
    return 2;
  }
  const std::string mode = argv[1];
  Graph g;
  if (mode == "dimacs") {
    ReadDimacs(argv[2], argv[3], g);
  } else if (mode == "metis") {
    ReadMetis(argv[2], argv[3], g);
  } else if (mode == "mtx") {
    ReadMtx(argv[2], argv[3], g);
  } else {
    Fail("unknown input format '" + mode + "'");
  }
  WriteBin(g, argv[4]);
  return 0;
}
