// rank_query: CCH query time by Dijkstra rank (local queries), with the
// RoutingKit code planarcutter_eval uses.
//
//   rank_query <graph prefix> -gen FILE [-sources S] [-seed X]
//     Generates the queries. S sources (default 1000) are drawn uniformly from
//     the largest connected component and one full Dijkstra search runs per
//     source (in parallel, PARLAY_NUM_THREADS). The vertex settled at rank 2^r
//     (r = 1, 2, ...) is the target of a rank-2^r query. FILE gets one line
//     "source target r distance" per query.
//
//   rank_query <graph prefix> -rk FILE [-warmup W] [-times OUT]
//              ORDER NAME [ORDER NAME ...]
//     Measures the queries of FILE. Per order: the CCH is built and customized,
//     W uniform random queries (default 100000, the pairs of planarcutter_eval)
//     run untimed, then every rank query runs once, each timed on its own, and
//     its distance is checked against the one in FILE. Prints per rank: count,
//     mean, quartiles, minimum and maximum in microseconds. With -times, OUT
//     gets one line "name r microseconds" per query.
//
// The graph is loaded and relabeled in Morton order exactly as in planarcutter
// and planarcutter_eval; the vertex ids in FILE are the relabeled ids. The rank
// queries run in a shuffled order after the uniform warm-up: in rank order, the
// smallest ranks would absorb the warm-up of the process (caches, page faults).
#include <routingkit/customizable_contraction_hierarchy.h>
#include <routingkit/dijkstra.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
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
using planarcutter::MortonRelabel;
using planarcutter::Now;

namespace {

constexpr uint64_t kWarmupSeed = 7;  // the query pairs of planarcutter_eval
constexpr uint64_t kShuffleSeed = 13;

// A query whose target is the 2^log_rank-th vertex settled by Dijkstra's
// algorithm from the source.
struct RankQuery {
  uint32_t source, target, log_rank;
  unsigned distance;
};

// The vertices of the largest connected component (the first one found on
// ties), in increasing order.
std::vector<uint32_t> LargestComponent(uint32_t n,
                                       const std::vector<unsigned>& first_out,
                                       const std::vector<unsigned>& head,
                                       uint32_t* num_components) {
  std::vector<uint32_t> component(n, UINT32_MAX);
  uint32_t largest = 0, largest_size = 0, count = 0;
  std::vector<uint32_t> queue;
  for (uint32_t start = 0; start < n; start++) {
    if (component[start] != UINT32_MAX) {
      continue;
    }
    queue.clear();
    queue.push_back(start);
    component[start] = count;
    for (size_t i = 0; i < queue.size(); i++) {
      const uint32_t v = queue[i];
      for (unsigned arc = first_out[v]; arc < first_out[v + 1]; arc++) {
        const uint32_t w = head[arc];
        if (component[w] == UINT32_MAX) {
          component[w] = count;
          queue.push_back(w);
        }
      }
    }
    if (queue.size() > largest_size) {
      largest_size = queue.size();
      largest = count;
    }
    count++;
  }
  std::vector<uint32_t> vertices;
  for (uint32_t v = 0; v < n; v++) {
    if (component[v] == largest) {
      vertices.push_back(v);
    }
  }
  *num_components = count;
  return vertices;
}

void Generate(uint32_t n, const Arcs& arcs, size_t num_sources, uint64_t seed,
              const std::string& file) {
  std::vector<unsigned> first_out(n + 1, 0);
  for (unsigned tail : arcs.tail) {
    first_out[tail + 1]++;
  }
  for (uint32_t v = 0; v < n; v++) {
    first_out[v + 1] += first_out[v];
  }
  uint32_t num_components = 0;
  const std::vector<uint32_t> pool =
      LargestComponent(n, first_out, arcs.head, &num_components);
  std::mt19937_64 rng(seed);
  std::vector<uint32_t> sources(num_sources);
  for (auto& source : sources) {
    source = pool[rng() % pool.size()];
  }
  fprintf(stderr,
          "[rank] largest component %u of n=%u (%u components); %zu sources\n",
          static_cast<uint32_t>(pool.size()), n, num_components, num_sources);

  const RoutingKit::ScalarGetWeight get_weight(arcs.weight);
  std::vector<std::vector<RankQuery>> queries(num_sources);
  // One Dijkstra object per worker, created on first use.
  std::vector<std::unique_ptr<RoutingKit::Dijkstra>> searches(
      parlay::num_workers());
  const double start = Now();
  parlay::parallel_for(
      0, num_sources,
      [&](size_t i) {
        auto& search = searches[parlay::worker_id()];
        if (!search) {
          search = std::make_unique<RoutingKit::Dijkstra>(first_out, arcs.tail,
                                                          arcs.head);
        }
        search->reset().add_source(sources[i]);
        uint64_t num_settled = 0;
        uint64_t next_rank = 2;
        uint32_t log_rank = 1;
        while (!search->is_finished()) {
          const auto settled = search->settle(get_weight);
          num_settled++;
          if (num_settled == next_rank) {
            queries[i].push_back(
                {sources[i], settled.node, log_rank, settled.distance});
            next_rank <<= 1;
            log_rank++;
          }
        }
      },
      1);
  FILE* out = fopen(file.c_str(), "w");
  size_t total = 0;
  for (const auto& of_source : queries) {
    for (const RankQuery& q : of_source) {
      fprintf(out, "%u %u %u %u\n", q.source, q.target, q.log_rank, q.distance);
      total++;
    }
  }
  fclose(out);
  fprintf(stderr, "[rank] %zu rank queries -> %s (%.1fs)\n", total,
          file.c_str(), Now() - start);
}

// Prints the statistics of one rank; `micros` holds the times of its queries.
void PrintRankStats(const char* name, uint32_t log_rank,
                    std::vector<double> micros) {
  std::sort(micros.begin(), micros.end());
  double sum = 0;
  for (double x : micros) {
    sum += x;
  }
  auto quantile = [&](double p) {
    return micros[std::min(micros.size() - 1,
                           static_cast<size_t>(p * (micros.size() - 1) + 0.5))];
  };
  printf(
      "[rank] %-10s r=%2u (2^%u) n=%5zu mean %8.2f q1 %8.2f median %8.2f q3 "
      "%8.2f min %8.2f max %8.2f us\n",
      name, log_rank, log_rank, micros.size(), sum / micros.size(),
      quantile(0.25), quantile(0.5), quantile(0.75), micros.front(),
      micros.back());
}

// Measures the rank queries on the CCH of one order (order[rank] = vertex in
// the relabeled ids). If `times` is not null, every query time is written to
// it.
void Measure(const std::string& order_name, const std::vector<unsigned>& order,
             uint32_t n, const Arcs& arcs,
             const std::vector<RankQuery>& queries, size_t num_warmup,
             FILE* times) {
  const char* name = order_name.c_str();
  RoutingKit::CustomizableContractionHierarchy cch =
      planarcutter::BuildCchInParallel(order, arcs.tail, arcs.head);
  RoutingKit::CustomizableContractionHierarchyMetric metric(cch, arcs.weight);
  metric.customize();
  RoutingKit::CustomizableContractionHierarchyQuery query(metric);
  {
    std::mt19937_64 rng(kWarmupSeed);
    uint64_t checksum = 0;
    for (size_t i = 0; i < num_warmup; i++) {
      const uint32_t source = rng() % n;
      const uint32_t target = rng() % n;
      query.reset().add_source(source).add_target(target).run();
      checksum += query.get_distance();
    }
    fprintf(stderr, "[rank] %s warm-up %zu queries (checksum %llu)\n", name,
            num_warmup, static_cast<unsigned long long>(checksum));
  }

  std::vector<size_t> shuffled(queries.size());
  for (size_t i = 0; i < shuffled.size(); i++) {
    shuffled[i] = i;
  }
  std::mt19937_64 rng(kShuffleSeed);
  std::shuffle(shuffled.begin(), shuffled.end(), rng);
  std::vector<double> micros(queries.size());
  size_t num_wrong = 0;
  for (size_t i : shuffled) {
    const double start = Now();
    query.reset()
        .add_source(queries[i].source)
        .add_target(queries[i].target)
        .run();
    const unsigned distance = query.get_distance();
    micros[i] = (Now() - start) * 1e6;
    num_wrong += distance != queries[i].distance;
  }

  uint32_t max_log_rank = 0;
  for (const RankQuery& q : queries) {
    max_log_rank = std::max(max_log_rank, q.log_rank);
  }
  for (uint32_t r = 1; r <= max_log_rank; r++) {
    std::vector<double> of_rank;
    for (size_t i = 0; i < queries.size(); i++) {
      if (queries[i].log_rank == r) {
        of_rank.push_back(micros[i]);
      }
    }
    if (!of_rank.empty()) {
      PrintRankStats(name, r, std::move(of_rank));
    }
  }
  double sum = 0;
  for (double x : micros) {
    sum += x;
  }
  printf(
      "[rank] %-10s all %zu queries mean %.2f us | %zu distances differ from "
      "Dijkstra\n",
      name, queries.size(), sum / queries.size(), num_wrong);
  if (times) {
    for (size_t i = 0; i < queries.size(); i++) {
      fprintf(times, "%s %u %.3f\n", name, queries[i].log_rank, micros[i]);
    }
  }
  fflush(stdout);
}

[[noreturn]] void Usage() {
  fprintf(stderr,
          "usage: rank_query <graph prefix> -gen FILE [-sources S] [-seed X] "
          "| -rk FILE [-warmup W] [-times OUT] ORDER NAME [...]\n");
  exit(2);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3 || argv[1][0] == '-') {
    Usage();
  }
  std::string gen_file, rank_file, times_file;
  size_t num_sources = 1000, num_warmup = 100000;
  uint64_t seed = 11;
  std::vector<std::pair<std::string, std::string>> orders;
  for (int i = 2; i < argc; i++) {
    const std::string arg = argv[i];
    const bool has_value = i + 1 < argc;
    if (arg == "-gen" && has_value) {
      gen_file = argv[++i];
    } else if (arg == "-rk" && has_value) {
      rank_file = argv[++i];
    } else if (arg == "-sources" && has_value) {
      num_sources = strtoull(argv[++i], nullptr, 10);
    } else if (arg == "-seed" && has_value) {
      seed = strtoull(argv[++i], nullptr, 10);
    } else if (arg == "-warmup" && has_value) {
      num_warmup = strtoull(argv[++i], nullptr, 10);
    } else if (arg == "-times" && has_value) {
      times_file = argv[++i];
    } else if (arg[0] != '-' && has_value) {
      orders.push_back({arg, argv[i + 1]});
      i++;
    } else {
      Usage();
    }
  }
  // Exactly one of -gen and -rk.
  if (gen_file.empty() == rank_file.empty()) {
    Usage();
  }

  const double start = Now();
  InputGraph input = LoadGraph(argv[1], /*reverse_weights=*/true);
  MortonRelabel(input);
  const uint32_t n = input.num_vertices;
  const Arcs arcs = BuildArcs(input);
  fprintf(stderr, "loaded n=%u m=%zu, relabeled, arcs sorted %.1fs\n", n,
          input.edge_u.size(), Now() - start);
  if (!gen_file.empty()) {
    input = InputGraph();
    Generate(n, arcs, num_sources, seed, gen_file);
    return 0;
  }

  std::vector<RankQuery> queries;
  {
    FILE* f = fopen(rank_file.c_str(), "r");
    if (!f) {
      fprintf(stderr, "cannot read %s\n", rank_file.c_str());
      return 1;
    }
    RankQuery q;
    while (fscanf(f, "%u %u %u %u", &q.source, &q.target, &q.log_rank,
                  &q.distance) == 4) {
      queries.push_back(q);
    }
    fclose(f);
  }
  fprintf(stderr, "[rank] %zu rank queries from %s\n", queries.size(),
          rank_file.c_str());
  // Order files use the ids of the input file.
  std::vector<uint32_t> new_id(n);
  parlay::parallel_for(0, n, [&](size_t v) { new_id[g_orig_id[v]] = v; });
  input = InputGraph();
  FILE* times = times_file.empty() ? nullptr : fopen(times_file.c_str(), "w");
  for (const auto& [file, name] : orders) {
    std::vector<unsigned> order;
    if (!LoadOrder(file, order, n)) {
      printf("[rank] %-10s cannot load %s\n", name.c_str(), file.c_str());
      continue;
    }
    for (auto& v : order) {
      v = new_id[v];
    }
    Measure(name, order, n, arcs, queries, num_warmup, times);
  }
  if (times) {
    fclose(times);
  }
  return 0;
}
