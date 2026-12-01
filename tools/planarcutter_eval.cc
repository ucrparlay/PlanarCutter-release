// planarcutter_eval: quality of nested-dissection orders for customizable
// contraction hierarchies (CCH). Every order is evaluated with the same
// RoutingKit code.
//
//   planarcutter_eval <graph prefix> [options] ORDER NAME [ORDER NAME ...]
//     -ss-only          only the CCH structure (no customization, no queries)
//     -seq-only         structure, sequential customization and queries
//     -par-only         structure and parallel customization
//     -seq-build        build the CCH with RoutingKit's sequential constructor
//                       instead of planarcutter::BuildCchInParallel (same CCH,
//                       only the "cch build" time changes)
//     -deep             also print where the elimination-tree paths come from
//     -cust-reps R      customization runs, the median is reported (default 5)
//     -cust-threads T   threads of the parallel customization (default 112)
//     -queries Q        random s-t queries (default 1000000)
//
// ORDER is a file with one uint32_t per rank: the input vertex id eliminated
// at that rank, as written by `planarcutter -o`. NAME labels its output lines.
// The graph is loaded with PARLAY_NUM_THREADS threads and relabeled in Morton
// order exactly as in planarcutter, so the random sources and queries are the
// same for every order of a graph.
//
// Reported per order:
//   CCH arcs       upward arcs of the CCH
//   search space   upward arcs on the elimination-tree path of a vertex:
//                  average over 4000 random sources and over all vertices
//   [eval-ss]      over all vertices: the search space in arcs and in nodes
//                  (path length; its maximum is the elimination-tree height)
//   customize      sequential RoutingKit customization
//   par customize  parallel customization after one warm-up run that starts
//                  the OpenMP threads; every run is checked to produce the
//                  metric of the sequential customization
//   query          average time of Q random s-t queries
//
// For timings, evaluate one order per process and fix the memory placement
// with numactl (see scripts/run_experiments.sh), so that it does not depend on
// what the process did before.
#include <routingkit/customizable_contraction_hierarchy.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "src/cch/parallel_cch_build.h"
#include "src/graph/graph.h"
#include "src/util/common.h"
#include "tools/tool_util.h"

using planarcutter::Arcs;
using planarcutter::BuildArcs;
using planarcutter::g_orig_id;
using planarcutter::InputGraph;
using planarcutter::LoadGraph;
using planarcutter::LoadOrder;
using planarcutter::Median;
using planarcutter::MortonRelabel;
using planarcutter::Now;
using Cch = RoutingKit::CustomizableContractionHierarchy;
using CchMetric = RoutingKit::CustomizableContractionHierarchyMetric;

namespace {

constexpr int kNumSampledSources = 4000;
constexpr uint64_t kSourceSeed = 5;
constexpr uint64_t kQuerySeed = 7;

// Classes of a vertex in the input graph, for -deep.
constexpr uint8_t kCoreVertex = 0;
constexpr uint8_t kTreeVertex = 1;   // in a pendant tree
constexpr uint8_t kChainVertex = 2;  // degree 2 once the trees are removed
constexpr int kNumVertexClasses = 3;

enum class Mode { kAll, kStructureOnly, kSequentialOnly, kParallelOnly };

struct Options {
  Mode mode = Mode::kAll;
  bool seq_build = false;
  bool deep = false;
  int cust_reps = 5;
  uint32_t cust_threads = 112;
  size_t num_queries = 1000000;
  // (order file, name) pairs.
  std::vector<std::pair<std::string, std::string>> orders;
};

void PrintRuns(const char* name, const char* what,
               const std::vector<double>& runs) {
  printf("[eval] %-10s %s runs (s):", name, what);
  for (double seconds : runs) {
    printf(" %.4f", seconds);
  }
  printf("\n");
}

uint64_t UpDegree(const Cch& cch, uint32_t rank) {
  return cch.up_first_out[rank + 1] - cch.up_first_out[rank];
}

// Search spaces and elimination-tree height. Vertices are identified by rank
// here; a parent has a higher rank than its children, so one pass from the
// highest rank down gives, for every vertex, the length of its path to the
// root and the upward arcs on it.
void StructureStats(const char* name, const Cch& cch, uint32_t n,
                    double build_seconds) {
  std::vector<uint64_t> path_arcs(n);
  std::vector<uint32_t> depth(n);
  uint64_t sum_arcs = 0, sum_depth = 0, max_arcs = 0;
  uint32_t height = 0;
  for (uint32_t x = n; x-- > 0;) {
    const uint32_t parent = cch.elimination_tree_parent[x];
    const bool is_root = parent == RoutingKit::invalid_id;
    path_arcs[x] = UpDegree(cch, x) + (is_root ? 0 : path_arcs[parent]);
    depth[x] = is_root ? 1 : depth[parent] + 1;
    sum_arcs += path_arcs[x];
    sum_depth += depth[x];
    max_arcs = std::max(max_arcs, path_arcs[x]);
    height = std::max(height, depth[x]);
  }
  std::mt19937_64 rng(kSourceSeed);
  double sampled_arcs = 0;
  uint32_t sampled_height = 0;
  for (int i = 0; i < kNumSampledSources; i++) {
    const uint32_t x = cch.rank[rng() % n];
    sampled_arcs += path_arcs[x];
    sampled_height = std::max(sampled_height, depth[x]);
  }
  sampled_arcs /= kNumSampledSources;
  const double avg_arcs = static_cast<double>(sum_arcs) / n;
  printf(
      "[eval] %-10s CCH arcs %zu | search space %.1f (4000 sources) | exact "
      "search space %.1f | etree height %u (max over sources %u) | cch build "
      "%.2fs\n",
      name, cch.up_head.size(), sampled_arcs, avg_arcs, height, sampled_height,
      build_seconds);
  printf("[eval-ss] %-10s arcs avg %.1f max %llu | nodes avg %.1f max %u\n",
         name, avg_arcs, static_cast<unsigned long long>(max_arcs),
         static_cast<double>(sum_depth) / n, height);
  fflush(stdout);
}

// Times the sequential customization and the random s-t queries.
void SequentialTiming(const char* name, CchMetric& metric, uint32_t n,
                      const Options& options) {
  std::vector<double> runs;
  for (int rep = 0; rep < options.cust_reps; rep++) {
    const double start = Now();
    metric.customize();
    runs.push_back(Now() - start);
  }
  RoutingKit::CustomizableContractionHierarchyQuery query(metric);
  std::mt19937_64 rng(kQuerySeed);
  std::vector<std::pair<uint32_t, uint32_t>> pairs(options.num_queries);
  for (auto& [source, target] : pairs) {
    source = rng() % n;
    target = rng() % n;
  }
  const double start = Now();
  uint64_t checksum = 0;
  for (const auto& [source, target] : pairs) {
    query.reset().add_source(source).add_target(target).run();
    checksum += query.get_distance();
  }
  const double query_micros = (Now() - start) / pairs.size() * 1e6;
  printf(
      "[eval] %-10s customize %.4fs (median of %d runs) | query %.2fus (%zu "
      "queries, checksum %llu)\n",
      name, Median(runs), options.cust_reps, query_micros, pairs.size(),
      static_cast<unsigned long long>(checksum));
  PrintRuns(name, "customize", runs);
}

// Times the parallel customization. `metric` must already be customized; every
// run is checked to reproduce it.
void ParallelTiming(const char* name, const Cch& cch, CchMetric& metric,
                    const Options& options) {
  const std::vector<unsigned> forward = metric.forward;
  const std::vector<unsigned> backward = metric.backward;
  double start = Now();
  RoutingKit::CustomizableContractionHierarchyParallelization parallel(cch);
  const double schedule_seconds = Now() - start;
  const uint32_t num_levels = parallel.first_arc_of_level.size() - 1;
  std::vector<double> runs;
  bool same = true;
  // rep -1 is the warm-up that starts the OpenMP threads.
  for (int rep = -1; rep < options.cust_reps; rep++) {
    start = Now();
    parallel.customize(metric, options.cust_threads);
    const double seconds = Now() - start;
    if (rep >= 0) {
      runs.push_back(seconds);
    }
    same = same && metric.forward == forward && metric.backward == backward;
  }
  printf(
      "[eval] %-10s par customize %.4fs (median of %d runs, %u threads, %u "
      "levels, schedule %.2fs, %s)\n",
      name, Median(runs), options.cust_reps, options.cust_threads, num_levels,
      schedule_seconds, same ? "same metric" : "METRIC MISMATCH");
  PrintRuns(name, "par customize", runs);
}

// Classifies the vertices of the input graph: pendant trees are peeled off
// leaf by leaf, what is left with degree 2 is the interior of a chain, the
// rest is the core.
std::vector<uint8_t> ClassifyVertices(const InputGraph& input) {
  const uint32_t n = input.num_vertices;
  std::vector<uint32_t> degree(n, 0);
  std::vector<std::vector<uint32_t>> adj(n);
  for (size_t e = 0; e < input.edge_u.size(); e++) {
    degree[input.edge_u[e]]++;
    degree[input.edge_v[e]]++;
    adj[input.edge_u[e]].push_back(input.edge_v[e]);
    adj[input.edge_v[e]].push_back(input.edge_u[e]);
  }
  std::vector<uint8_t> vertex_class(n, kCoreVertex);
  std::vector<uint32_t> queue;
  for (uint32_t v = 0; v < n; v++) {
    if (degree[v] <= 1) {
      queue.push_back(v);
    }
  }
  for (size_t i = 0; i < queue.size(); i++) {
    const uint32_t v = queue[i];
    if (vertex_class[v] != kCoreVertex) {
      continue;
    }
    vertex_class[v] = kTreeVertex;
    for (uint32_t w : adj[v]) {
      if (vertex_class[w] == kCoreVertex && --degree[w] == 1) {
        queue.push_back(w);
      }
    }
  }
  for (uint32_t v = 0; v < n; v++) {
    if (vertex_class[v] == kCoreVertex && degree[v] == 2) {
      vertex_class[v] = kChainVertex;
    }
  }
  return vertex_class;
}

// -deep: where the elimination-tree paths come from. An ancestor y lies on the
// path of every vertex of its subtree, so it contributes subtree(y) / n nodes
// to the average path. The average path and the deepest path are both broken
// down by the subtree size of the path vertex (decimal buckets; big subtrees
// are near the root) and by its class in the input graph. Vertices are
// identified by rank; order[rank] is the vertex.
void DeepStats(const char* name, const Cch& cch,
               const std::vector<unsigned>& order,
               const std::vector<uint8_t>& vertex_class, uint32_t n) {
  constexpr int kNumBuckets = 9;
  static const char* const kBucketNames[kNumBuckets] = {
      "1-9",     "10-99",  "100-999",  "1k-10k", "10k-100k",
      "100k-1M", "1M-10M", "10M-100M", ">=100M"};
  const uint32_t kInvalidId = RoutingKit::invalid_id;
  std::vector<uint32_t> depth(n), subtree(n, 1);
  for (uint32_t x = n; x-- > 0;) {
    const uint32_t parent = cch.elimination_tree_parent[x];
    depth[x] = parent == kInvalidId ? 1 : depth[parent] + 1;
  }
  for (uint32_t x = 0; x < n; x++) {
    const uint32_t parent = cch.elimination_tree_parent[x];
    if (parent != kInvalidId) {
      subtree[parent] += subtree[x];
    }
  }
  auto bucket_of = [](uint32_t size) {
    int bucket = 0;
    while (size >= 10 && bucket < kNumBuckets - 1) {
      size /= 10;
      bucket++;
    }
    return bucket;
  };

  std::vector<uint32_t> sorted_depth(depth);
  std::sort(sorted_depth.begin(), sorted_depth.end());
  auto percentile = [&](double q) {
    return sorted_depth[std::min<size_t>(n - 1, static_cast<size_t>(q * n))];
  };
  printf("[deep] %-10s depth p50 %u p90 %u p99 %u p99.9 %u p99.99 %u max %u\n",
         name, percentile(0.5), percentile(0.9), percentile(0.99),
         percentile(0.999), percentile(0.9999), sorted_depth[n - 1]);

  // Average path: sums over all vertices, divided by n when printed.
  double avg_nodes[kNumBuckets] = {}, avg_arcs[kNumBuckets] = {};
  double avg_by_class[kNumVertexClasses] = {};
  for (uint32_t y = 0; y < n; y++) {
    const int bucket = bucket_of(subtree[y]);
    avg_nodes[bucket] += subtree[y];
    avg_arcs[bucket] += static_cast<double>(subtree[y]) * UpDegree(cch, y);
    avg_by_class[vertex_class[order[y]]] += subtree[y];
  }
  double avg_nodes_total = 0;
  for (double nodes : avg_nodes) {
    avg_nodes_total += nodes;
  }

  // Deepest path: from the first rank of maximum depth up to the root.
  uint32_t deepest = 0;
  for (uint32_t x = 1; x < n; x++) {
    if (depth[x] > depth[deepest]) {
      deepest = x;
    }
  }
  uint64_t deep_nodes[kNumBuckets] = {}, deep_arcs[kNumBuckets] = {};
  uint64_t deep_by_class[kNumVertexClasses] = {}, deep_arcs_total = 0;
  for (uint32_t x = deepest; x != kInvalidId;
       x = cch.elimination_tree_parent[x]) {
    const int bucket = bucket_of(subtree[x]);
    deep_nodes[bucket]++;
    deep_arcs[bucket] += UpDegree(cch, x);
    deep_by_class[vertex_class[order[x]]]++;
    deep_arcs_total += UpDegree(cch, x);
  }

  printf(
      "[deep] %-10s avg path: nodes %.1f (core %.1f chain %.1f tree %.1f) | "
      "deepest path: nodes %u (core %llu chain %llu tree %llu) arcs %llu\n",
      name, avg_nodes_total / n, avg_by_class[kCoreVertex] / n,
      avg_by_class[kChainVertex] / n, avg_by_class[kTreeVertex] / n,
      depth[deepest],
      static_cast<unsigned long long>(deep_by_class[kCoreVertex]),
      static_cast<unsigned long long>(deep_by_class[kChainVertex]),
      static_cast<unsigned long long>(deep_by_class[kTreeVertex]),
      static_cast<unsigned long long>(deep_arcs_total));
  for (int b = 0; b < kNumBuckets; b++) {
    if (avg_nodes[b] > 0 || deep_nodes[b] > 0) {
      printf(
          "[deep] %-10s subtree %-9s avg path nodes %7.1f arcs %9.1f | deepest "
          "path nodes %5llu arcs %8llu\n",
          name, kBucketNames[b], avg_nodes[b] / n, avg_arcs[b] / n,
          static_cast<unsigned long long>(deep_nodes[b]),
          static_cast<unsigned long long>(deep_arcs[b]));
    }
  }
  fflush(stdout);
}

// Evaluates one order, given as order[rank] = vertex in the relabeled ids.
// `vertex_class` is only read with -deep.
void Evaluate(const std::string& order_name, const std::vector<unsigned>& order,
              uint32_t n, const Arcs& arcs,
              const std::vector<uint8_t>& vertex_class,
              const Options& options) {
  const char* name = order_name.c_str();
  const double start = Now();
  Cch cch = options.seq_build
                ? Cch(order, arcs.tail, arcs.head)
                : planarcutter::BuildCchInParallel(order, arcs.tail, arcs.head);
  StructureStats(name, cch, n, Now() - start);
  if (options.deep) {
    DeepStats(name, cch, order, vertex_class, n);
  }
  if (options.mode == Mode::kStructureOnly) {
    return;
  }
  CchMetric metric(cch, arcs.weight);
  if (options.mode != Mode::kParallelOnly) {
    SequentialTiming(name, metric, n, options);
  } else {
    // Untimed: the reference the parallel runs are checked against.
    metric.customize();
  }
  if (options.mode != Mode::kSequentialOnly) {
    ParallelTiming(name, cch, metric, options);
  }
  fflush(stdout);
}

[[noreturn]] void Usage() {
  fprintf(stderr,
          "usage: planarcutter_eval <graph prefix>\n"
          "           [-ss-only | -seq-only | -par-only] [-seq-build]\n"
          "           [-cust-reps R] [-cust-threads T] [-queries Q]\n"
          "           ORDER NAME [ORDER NAME ...]\n");
  exit(2);
}

// Parses everything after the graph prefix.
Options ParseOptions(int argc, char** argv) {
  Options options;
  for (int i = 2; i < argc; i++) {
    const std::string arg = argv[i];
    const bool has_value = i + 1 < argc;
    if (arg == "-ss-only") {
      options.mode = Mode::kStructureOnly;
    } else if (arg == "-deep") {
      options.deep = true;
    } else if (arg == "-seq-build") {
      options.seq_build = true;
    } else if (arg == "-seq-only") {
      options.mode = Mode::kSequentialOnly;
    } else if (arg == "-par-only") {
      options.mode = Mode::kParallelOnly;
    } else if (arg == "-cust-reps" && has_value) {
      options.cust_reps = std::max(1, atoi(argv[++i]));
    } else if (arg == "-cust-threads" && has_value) {
      options.cust_threads = atoi(argv[++i]);
    } else if (arg == "-queries" && has_value) {
      options.num_queries =
          std::max<size_t>(1, strtoull(argv[++i], nullptr, 10));
    } else if (arg[0] != '-' && has_value) {
      options.orders.push_back({arg, argv[i + 1]});
      i++;
    } else {
      Usage();
    }
  }
  if (options.orders.empty()) {
    Usage();
  }
  return options;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2 || argv[1][0] == '-') {
    Usage();
  }
  const Options options = ParseOptions(argc, argv);
  const double start = Now();
  InputGraph input = LoadGraph(argv[1], /*reverse_weights=*/true);
  MortonRelabel(input);
  const uint32_t n = input.num_vertices;
  const Arcs arcs = BuildArcs(input);
  fprintf(stderr, "loaded n=%u m=%zu, relabeled, arcs sorted %.1fs\n", n,
          input.edge_u.size(), Now() - start);
  std::vector<uint8_t> vertex_class;
  if (options.deep) {
    vertex_class = ClassifyVertices(input);
  }
  // Order files use the ids of the input file.
  std::vector<uint32_t> new_id(n);
  parlay::parallel_for(0, n, [&](size_t v) { new_id[g_orig_id[v]] = v; });
  for (const auto& [file, name] : options.orders) {
    std::vector<unsigned> order;
    if (!LoadOrder(file, order, n)) {
      printf("[eval] %-10s cannot load %s\n", name.c_str(), file.c_str());
      continue;
    }
    for (auto& v : order) {
      v = new_id[v];
    }
    Evaluate(name, order, n, arcs, vertex_class, options);
  }
  return 0;
}
