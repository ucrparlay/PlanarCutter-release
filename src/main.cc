// planarcutter: computes a nested-dissection order of a road graph.
//
// Loads the graph and relabels it in Morton order (neither is timed), then
// times the ordering: the planar embedding, core detection, and the nested
// dissection including contraction and expansion. Prints the hash of the order
// (identical orders have identical hashes) and statistics.
//
//   planarcutter <graph prefix> [options]      threads: PARLAY_NUM_THREADS
//     -o FILE            write the order: one uint32 per rank, the input id of
//                        the vertex eliminated at that rank
//     -contract 0|1      chain / tree contraction (default 1)
//     -tunnel 0|1        tunneling BFS on large pieces (default 1); 0 uses the
//                        plain BFS everywhere
//     -refine 0|1        band max-flow refinement (default 1)
//     -band-small H      refinement band width in hops, 0..255, of the pieces
//                        below big_weight (default 20)
//     -band-big H        the same for the pieces of at least big_weight
//                        (default 40)
//     -wide-dirs D       number of directions of the wide candidate set, 1..8
//                        (default 8; the first 4 are the standard ones)
//     -wide-fractions F  slab fractions of the wide candidate set, separated
//                        by commas (default 0.15,0.25,0.35)
//     -if-fallback 0|1   what to do with a piece whose walls all fail: 1 runs
//                        RoutingKit's inertial flow, 0 (default) applies the
//                        fallback-free rules
//     -profile           per-stage timers
//
// The ablations are: plain = -tunnel 0 -refine 0 -if-fallback 1; tunneling
// without refinement = -refine 0; no contraction = -contract 0.
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "src/graph/contraction.h"
#include "src/graph/embedding.h"
#include "src/graph/graph.h"
#include "src/nd/nd.h"
#include "src/separator/candidates.h"
#include "src/separator/refine.h"
#include "src/separator/separator.h"
#include "src/separator/tunneling.h"
#include "src/util/common.h"
#include "src/util/params.h"
#include "src/util/profile.h"

namespace planarcutter {

Params g_params;

namespace {

// Band layers are stored in bytes (refine.cc).
constexpr int kMaxBandWidth = 255;
// PrintStats lists the separator sizes of this many top levels.
constexpr int kStatDepths = 12;

[[noreturn]] void Usage() {
  fprintf(stderr,
          "usage: planarcutter <graph prefix> [-o FILE] [-contract 0|1]\n"
          "           [-tunnel 0|1] [-refine 0|1] [-band-small H]\n"
          "           [-band-big H] [-wide-dirs D] [-wide-fractions F]\n"
          "           [-if-fallback 0|1] [-profile]\n");
  exit(2);
}

// Parses the value of -band-small / -band-big.
int ParseBandWidth(const char* arg) {
  const int hops = atoi(arg);
  if (hops < 0 || hops > kMaxBandWidth) {
    fprintf(stderr, "planarcutter: band widths must be 0..255\n");
    Usage();
  }
  return hops;
}

// Parses a comma-separated list of numbers (-wide-fractions).
std::vector<double> ParseFractions(const char* arg) {
  std::vector<double> fractions;
  for (const char* p = arg; *p;) {
    char* end;
    fractions.push_back(strtod(p, &end));
    if (end == p) {
      Usage();
    }
    p = *end == ',' ? end + 1 : end;
  }
  if (fractions.empty()) {
    Usage();
  }
  return fractions;
}

// Parses the options that follow the graph prefix into g_params. Returns the
// file name given with -o, or an empty string.
std::string ParseArgs(int argc, char** argv) {
  std::string order_file;
  for (int i = 2; i < argc; i++) {
    const std::string arg = argv[i];
    auto value = [&]() -> const char* {
      if (i + 1 >= argc) {
        Usage();
      }
      return argv[++i];
    };
    if (arg == "-o") {
      order_file = value();
    } else if (arg == "-contract") {
      g_params.contract = atoi(value());
    } else if (arg == "-tunnel") {
      g_params.tunnel = atoi(value());
    } else if (arg == "-refine") {
      g_params.refine = atoi(value());
    } else if (arg == "-band-small") {
      g_params.band_small = ParseBandWidth(value());
    } else if (arg == "-band-big") {
      g_params.band_big = ParseBandWidth(value());
    } else if (arg == "-wide-dirs") {
      g_params.wide_dirs = atoi(value());
      if (g_params.wide_dirs < 1 || g_params.wide_dirs > kNumDirs) {
        Usage();
      }
    } else if (arg == "-wide-fractions") {
      g_params.wide_fractions = ParseFractions(value());
    } else if (arg == "-if-fallback") {
      g_params.if_fallback = atoi(value());
    } else if (arg == "-profile") {
      g_params.profile = true;
    } else {
      fprintf(stderr, "planarcutter: unknown argument '%s'\n", arg.c_str());
      Usage();
    }
  }
  return order_file;
}

void PrintConfig() {
  fprintf(stderr,
          "[cfg] contract %d tunnel %d refine %d band %d / %d if-fallback %d "
          "threads %zu\n",
          g_params.contract, g_params.tunnel, g_params.refine,
          g_params.band_small, g_params.band_big, g_params.if_fallback,
          static_cast<size_t>(parlay::num_workers()));
  fprintf(stderr, "[cfg] wide candidate set %d directions x",
          g_params.wide_dirs);
  for (double fraction : g_params.wide_fractions) {
    fprintf(stderr, " %.3f", fraction);
  }
  fprintf(stderr, "\n");
}

// Prints the hash of the order, computed over the Morton-relabeled ids.
// Returns false, and flags the printed line, if the order is not a permutation
// of 0 .. n-1.
bool CheckOrder(const PodVector<unsigned>& order, uint32_t n) {
  const uint64_t hash =
      parlay::reduce(parlay::tabulate(order.size(), [&](size_t i) {
        return static_cast<uint64_t>(order[i]) *
               (2 * static_cast<uint64_t>(i) + 1) * 0x9E3779B97F4A7C15ull;
      }));
  parlay::sequence<uint8_t> seen(n, 0);
  size_t bad = 0;
  for (uint32_t v : order) {
    if (v >= n || seen[v]) {
      bad++;
    } else {
      seen[v] = 1;
    }
  }
  if (order.size() != n) {
    bad++;
  }
  printf("[order] hash %016llx%s\n", static_cast<unsigned long long>(hash),
         bad ? " NOT A PERMUTATION" : "");
  return bad == 0;
}

// Prints the statistics of the nested dissection, and the profile with
// -profile.
void PrintStats() {
  auto count = [](const StatCounter& c) -> unsigned long long {
    return c.load();
  };
  printf(
      "[nd] separator calls %llu, fallbacks %llu (vertices %llu); tunneling "
      "pieces %llu (with a wall %llu); "
      "refinement %llu calls, %llu improved (k gain %llu)\n",
      count(g_nd_stats.calls), count(g_nd_stats.fallbacks),
      count(g_nd_stats.fallback_vertices), count(g_tunnel_pieces),
      count(g_tunnel_pieces_solved), count(g_refine_calls),
      count(g_refine_improved), count(g_refine_gain));
  printf("[nd] refinement targets: %llu repeated walls skipped\n",
         count(g_refine_duplicates));
  printf(
      "[nd] parity repair: %llu walls with odd edges, %llu non-bipartite "
      "components (covered greedily)\n",
      count(g_repair_walls), count(g_repair_non_bipartite));
  if (!g_params.if_fallback) {
    printf(
        "[nd] fallback-free rules: precut %llu walls (%llu found), outer "
        "terminals %llu, unbalanced walls %llu, "
        "contact separators %llu, generic separators %llu (pieces of %llu "
        "vertices)\n",
        count(g_no_fallback_stats.precut), count(g_no_fallback_stats.precut_ok),
        count(g_no_fallback_stats.outer), count(g_no_fallback_stats.unbalanced),
        count(g_no_fallback_stats.contact), count(g_no_fallback_stats.generic),
        count(g_no_fallback_stats.generic_vertices));
  }
  if (g_params.profile) {
    printf(
        "[prof] split components: reused %llu, recomputed %llu (sequential "
        "path) | tunnel prep: lifted graph %.2f s, "
        "job terminals %.2f s (summed) | refinements on the parallel path %llu "
        "calls %.2f s (summed)\n",
        count(g_split_reused), count(g_split_recomputed),
        g_tunnel_graph_us / 1e6, g_tunnel_terminal_us / 1e6,
        count(g_refine_parallel_calls), g_refine_parallel_micros / 1e6);
  }
  printf("[nd] separator vertices by depth:");
  for (int d = 0; d < kStatDepths; d++) {
    printf(" %llu", count(g_nd_stats.sep_by_depth[d]));
  }
  printf("\n");
  PrintProfile();
}

int Main(int argc, char** argv) {
  if (argc < 2 || argv[1][0] == '-') {
    Usage();
  }
  const std::string prefix = argv[1];
  const std::string order_file = ParseArgs(argc, argv);
  PrintConfig();

  double t0 = Now();
  InputGraph input = LoadGraph(prefix);
  const std::string name = prefix.substr(prefix.find_last_of('/') + 1);
  fprintf(stderr, "loaded %s n=%u m=%zu %.1fs\n", name.c_str(),
          input.num_vertices, input.edge_u.size(), Now() - t0);
  t0 = Now();
  MortonRelabel(input);
  fprintf(stderr, "morton relabel %.2fs\n", Now() - t0);
  // The threshold depends on the size of the input graph, not of the
  // contracted one.
  SetParallelThreshold(input.num_vertices);

  // The timed part starts here.
  const double embedding_start = Now();
  BuildEmbedding(g_graph, input);
  const double embedding_time = Now() - embedding_start;
  PoolClear();

  const double core_start = Now();
  ComputeCore(g_graph);
  const double core_time = Now() - core_start;
  printf("[graph] %s n=%u m=%u crossings=%zu degenerate=%llu\n", name.c_str(),
         g_graph.num_vertices, g_graph.num_edges, g_graph.crossings.size(),
         static_cast<unsigned long long>(g_graph.degenerate));
  fflush(stdout);

  const double nd_start = Now();
  // The ordering no longer reads the input arrays, so they are released to
  // save memory: by ContractedND itself, or here without contraction. Only
  // the inertial-flow fallback still needs the coordinates.
  if (!g_params.contract) {
    ReleaseInput(input, g_params.if_fallback);
  }
  PodVector<unsigned> order = g_params.contract
                                  ? ContractedND(input, NestedDissection)
                                  : NestedDissection(input);
  const double nd_time = Now() - nd_start;
  printf(
      "[time] ordering %.2fs = embedding %.2fs + core %.2fs + ND %.2fs "
      "(threads %zu)\n",
      embedding_time + core_time + nd_time, embedding_time, core_time, nd_time,
      static_cast<size_t>(parlay::num_workers()));

  if (!CheckOrder(order, input.num_vertices)) {
    return 1;
  }
  PrintStats();
  fflush(stdout);
  if (!order_file.empty()) {
    SaveOrder(order_file, order);
  }
  return 0;
}

}  // namespace
}  // namespace planarcutter

int main(int argc, char** argv) { return planarcutter::Main(argc, argv); }
