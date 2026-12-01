// cch_mem: memory used by building a RoutingKit CCH for a given order.
//
//   cch_mem graph.bin order1 [order2 ...]
//
// An order file holds one uint32_t per rank, the .bin vertex id eliminated at
// that rank. The graph is the one planarcutter works on (loops and multi-edges
// removed), as arcs in both directions sorted by (tail, head). Printed per
// order: the resident memory before the build (arcs and order), its peak during
// the build, the resident memory with the finished CCH, the build time and the
// number of CCH arcs. The CCH is destroyed before the next order is read.
#include <parlay/parallel.h>
#include <parlay/sequence.h>
#include <routingkit/customizable_contraction_hierarchy.h>

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "tools/tool_util.h"

namespace {

constexpr double kKbPerGb = 1048576.0;

double SecondsSince(std::chrono::steady_clock::time_point start) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
      .count();
}

// Value in kB of a field of /proc/self/status ("VmRSS": resident memory,
// "VmHWM": its peak).
long StatusKb(const char* key) {
  FILE* status = fopen("/proc/self/status", "r");
  char line[256];
  long value = -1;
  const size_t key_length = strlen(key);
  while (fgets(line, sizeof line, status)) {
    if (!strncmp(line, key, key_length) && line[key_length] == ':') {
      value = atol(line + key_length + 1);
      break;
    }
  }
  fclose(status);
  return value;
}

// Resets the peak resident memory (VmHWM) of the process to the current one.
void ResetPeakMemory() {
  FILE* clear_refs = fopen("/proc/self/clear_refs", "w");
  if (clear_refs) {
    fputs("5", clear_refs);
    fclose(clear_refs);
  }
}

// Reads the graph and returns its arcs (both directions of every edge, no
// loops, no duplicates) sorted by (tail, head). Temporaries are released as
// soon as possible so that they do not count as memory of the CCH build.
bool LoadArcs(const char* file, uint64_t* num_vertices,
              std::vector<unsigned>* tail, std::vector<unsigned>* head) {
  uint64_t n, m;
  parlay::sequence<uint64_t> edges;
  if (!planarcutter::LoadSimpleEdges(file, &n, &m, &edges)) {
    return false;
  }
  auto arcs = planarcutter::SortedArcKeys(edges);
  parlay::sequence<uint64_t>().swap(edges);
  tail->resize(arcs.size());
  head->resize(arcs.size());
  parlay::parallel_for(0, arcs.size(), [&](size_t i) {
    (*tail)[i] = static_cast<unsigned>(arcs[i] >> 32);
    (*head)[i] = static_cast<unsigned>(arcs[i]);
  });
  *num_vertices = n;
  return true;
}

// Number of entries of `order` that are out of range or repeat an earlier one
// (0: a permutation).
size_t CountBadEntries(const std::vector<unsigned>& order) {
  const size_t n = order.size();
  std::vector<char> seen(n, 0);
  size_t bad = 0;
  for (uint32_t v : order) {
    if (v >= n || seen[v]) {
      bad++;
    } else {
      seen[v] = 1;
    }
  }
  return bad;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: cch_mem graph.bin order1 [order2 ...]\n");
    return 1;
  }
  const auto load_start = std::chrono::steady_clock::now();
  uint64_t n;
  std::vector<unsigned> tail, head;
  if (!LoadArcs(argv[1], &n, &tail, &head)) {
    return 2;
  }
  printf("[cch_mem] graph n=%llu, %zu arcs, load %.1fs, RSS %.2f GB\n",
         static_cast<unsigned long long>(n), tail.size(),
         SecondsSince(load_start), StatusKb("VmRSS") / kKbPerGb);

  for (int arg = 2; arg < argc; arg++) {
    const char* file = argv[arg];
    std::vector<unsigned> order(n);
    FILE* in = fopen(file, "rb");
    if (!in || fread(order.data(), 4, n, in) != n) {
      printf("[cch_mem] %s: cannot read %llu ranks\n", file,
             static_cast<unsigned long long>(n));
      if (in) {
        fclose(in);
      }
      continue;
    }
    fclose(in);
    if (const size_t bad = CountBadEntries(order)) {
      printf("[cch_mem] %s: not a permutation (%zu bad)\n", file, bad);
      continue;
    }
    const long before = StatusKb("VmRSS");
    ResetPeakMemory();
    const auto build_start = std::chrono::steady_clock::now();
    {
      RoutingKit::CustomizableContractionHierarchy cch(order, tail, head);
      const double build_seconds = SecondsSince(build_start);
      const long peak = StatusKb("VmHWM"), after = StatusKb("VmRSS");
      printf(
          "[cch_mem] %s | CCH arcs %zu | build %.2fs | RSS before %.2f GB | "
          "peak during build %.2f GB (+%.2f GB) | RSS with CCH %.2f GB (CCH "
          "%.2f GB)\n",
          file, cch.up_head.size(), build_seconds, before / kKbPerGb,
          peak / kKbPerGb, (peak - before) / kKbPerGb, after / kKbPerGb,
          (after - before) / kKbPerGb);
    }
    fflush(stdout);
  }
  return 0;
}
