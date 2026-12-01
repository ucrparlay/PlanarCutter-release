// cch_build: time of building a CCH for a given order, with RoutingKit's
// sequential constructor or with the parallel construction of this project
// (planarcutter::BuildCchInParallel, src/cch/parallel_cch_build.h).
//
//   cch_build <graph prefix> serial [-reps R] ORDER NAME
//   cch_build <graph prefix> parallel [-reps R] [-threads T] [-check]
//             ORDER NAME
//     serial     R runs of the sequential constructor (default 5)
//     parallel   one warm-up run, then R runs with T threads (default 112)
//     -check     afterwards compare every member of the parallel CCH against
//                a sequentially built one (not timed)
//
// The median of the R runs is reported. The graph is loaded and relabeled in
// Morton order exactly as in planarcutter and planarcutter_eval, and the arcs
// are sorted by (tail, head), so the input is the one planarcutter_eval
// customizes. Only the construction is timed.
#include <routingkit/customizable_contraction_hierarchy.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include "src/cch/parallel_cch_build.h"
#include "src/graph/graph.h"
#include "src/util/common.h"
#include "tools/tool_util.h"

using planarcutter::BuildArcs;
using planarcutter::g_orig_id;
using planarcutter::InputGraph;
using planarcutter::LoadGraph;
using planarcutter::LoadOrder;
using planarcutter::Median;
using planarcutter::MortonRelabel;
using planarcutter::Now;
using Cch = RoutingKit::CustomizableContractionHierarchy;

namespace {

bool SameBits(const RoutingKit::BitVector& a, const RoutingKit::BitVector& b) {
  if (a.size() != b.size()) {
    return false;
  }
  for (uint64_t i = 0; i < a.size(); ++i) {
    if (a.is_set(i) != b.is_set(i)) {
      return false;
    }
  }
  return true;
}

// Whether two mappers over the set bits of `bits` map every global id to the
// same local id.
bool SameMapper(const RoutingKit::LocalIDMapper& a,
                const RoutingKit::LocalIDMapper& b,
                const RoutingKit::BitVector& bits) {
  if (a.local_id_count() != b.local_id_count() ||
      a.global_id_count() != b.global_id_count()) {
    return false;
  }
  for (uint64_t i = 0; i < bits.size(); ++i) {
    if (bits.is_set(i) && a.to_local(i) != b.to_local(i)) {
      return false;
    }
  }
  return true;
}

// Compares every member of two CCHs. Returns the names of the members that
// differ, each preceded by a space (empty: the CCHs are identical).
std::string Compare(const Cch& a, const Cch& b) {
  std::string differing;
  auto check = [&](const char* member, bool same) {
    if (!same) {
      differing += std::string(" ") + member;
    }
  };
  check("order", a.order == b.order);
  check("rank", a.rank == b.rank);
  check("elimination_tree_parent",
        a.elimination_tree_parent == b.elimination_tree_parent);
  check("up_first_out", a.up_first_out == b.up_first_out);
  check("up_head", a.up_head == b.up_head);
  check("up_tail", a.up_tail == b.up_tail);
  check("down_first_out", a.down_first_out == b.down_first_out);
  check("down_head", a.down_head == b.down_head);
  check("down_to_up", a.down_to_up == b.down_to_up);
  check("input_arc_to_cch_arc",
        a.input_arc_to_cch_arc == b.input_arc_to_cch_arc);
  check("is_input_arc_upward",
        SameBits(a.is_input_arc_upward, b.is_input_arc_upward));
  check("does_cch_arc_have_input_arc",
        SameBits(a.does_cch_arc_have_input_arc, b.does_cch_arc_have_input_arc));
  check("does_cch_arc_have_input_arc_mapper",
        SameMapper(a.does_cch_arc_have_input_arc_mapper,
                   b.does_cch_arc_have_input_arc_mapper,
                   a.does_cch_arc_have_input_arc));
  check("forward_input_arc_of_cch",
        a.forward_input_arc_of_cch == b.forward_input_arc_of_cch);
  check("backward_input_arc_of_cch",
        a.backward_input_arc_of_cch == b.backward_input_arc_of_cch);
  check("does_cch_arc_have_extra_input_arc",
        SameBits(a.does_cch_arc_have_extra_input_arc,
                 b.does_cch_arc_have_extra_input_arc));
  check("does_cch_arc_have_extra_input_arc_mapper",
        SameMapper(a.does_cch_arc_have_extra_input_arc_mapper,
                   b.does_cch_arc_have_extra_input_arc_mapper,
                   a.does_cch_arc_have_extra_input_arc));
  check("first_extra_forward_input_arc_of_cch",
        a.first_extra_forward_input_arc_of_cch ==
            b.first_extra_forward_input_arc_of_cch);
  check("first_extra_backward_input_arc_of_cch",
        a.first_extra_backward_input_arc_of_cch ==
            b.first_extra_backward_input_arc_of_cch);
  check("extra_forward_input_arc_of_cch",
        a.extra_forward_input_arc_of_cch == b.extra_forward_input_arc_of_cch);
  check("extra_backward_input_arc_of_cch",
        a.extra_backward_input_arc_of_cch == b.extra_backward_input_arc_of_cch);
  return differing;
}

[[noreturn]] void Usage() {
  fprintf(stderr,
          "usage: cch_build <graph prefix> serial|parallel [-reps R] "
          "[-threads T] [-check] ORDER NAME\n");
  exit(2);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 5) {
    Usage();
  }
  const std::string mode = argv[2];
  if (mode != "serial" && mode != "parallel") {
    Usage();
  }
  int reps = 5;
  unsigned threads = 112;
  bool check = false;
  std::string file, name;
  for (int i = 3; i < argc; i++) {
    const std::string arg = argv[i];
    if (arg == "-reps" && i + 1 < argc) {
      reps = std::max(1, atoi(argv[++i]));
    } else if (arg == "-threads" && i + 1 < argc) {
      threads = atoi(argv[++i]);
    } else if (arg == "-check") {
      check = true;
    } else if (arg[0] != '-' && i + 1 < argc && file.empty()) {
      file = arg;
      name = argv[++i];
    } else {
      Usage();
    }
  }
  if (file.empty()) {
    Usage();
  }

  InputGraph input = LoadGraph(argv[1]);
  MortonRelabel(input);
  std::vector<unsigned> tail, head;
  {
    // The construction does not read the weights.
    planarcutter::Arcs arcs = BuildArcs(input);
    tail = std::move(arcs.tail);
    head = std::move(arcs.head);
  }
  std::vector<unsigned> order;
  if (!LoadOrder(file, order, input.num_vertices)) {
    fprintf(stderr, "cannot load %s\n", file.c_str());
    return 2;
  }
  {
    // Order files use the ids of the input file.
    std::vector<uint32_t> new_id(input.num_vertices);
    parlay::parallel_for(0, input.num_vertices,
                         [&](size_t v) { new_id[g_orig_id[v]] = v; });
    for (auto& v : order) {
      v = new_id[v];
    }
  }
  input =
      InputGraph();  // not needed any more: release it before the timed runs

  std::vector<double> runs;
  size_t num_cch_arcs = 0;
  if (mode == "serial") {
    for (int rep = 0; rep < reps; rep++) {
      const double start = Now();
      Cch cch(order, tail, head);
      runs.push_back(Now() - start);
      num_cch_arcs = cch.cch_arc_count();
    }
    printf("[build] %-10s serial %.4fs (median of %d runs) | CCH arcs %zu\n",
           name.c_str(), Median(runs), reps, num_cch_arcs);
  } else {
    // rep -1 is the warm-up that starts the OpenMP threads.
    for (int rep = -1; rep < reps; rep++) {
      const double start = Now();
      auto cch = planarcutter::BuildCchInParallel(order, tail, head, {}, false,
                                                  threads);
      const double seconds = Now() - start;
      num_cch_arcs = cch.cch_arc_count();
      if (rep >= 0) {
        runs.push_back(seconds);
      }
    }
    printf(
        "[build] %-10s parallel %.4fs (median of %d runs, %u threads) | CCH "
        "arcs %zu\n",
        name.c_str(), Median(runs), reps, threads, num_cch_arcs);
  }
  printf("[build] %-10s %s runs (s):", name.c_str(), mode.c_str());
  for (double seconds : runs) {
    printf(" %.4f", seconds);
  }
  printf("\n");
  fflush(stdout);

  if (check && mode == "parallel") {
    auto parallel =
        planarcutter::BuildCchInParallel(order, tail, head, {}, false, threads);
    Cch sequential(order, tail, head);
    const std::string differing = Compare(sequential, parallel);
    printf("[build] %-10s check against the sequential constructor: %s\n",
           name.c_str(),
           differing.empty() ? "all members identical"
                             : ("MISMATCH" + differing).c_str());
  }
  return 0;
}
