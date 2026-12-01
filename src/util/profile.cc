// The -profile timers. Every thread adds into accumulators of its own;
// PrintProfile sums them over the threads.
#include "src/util/profile.h"

#include <cstdio>
#include <mutex>
#include <vector>

namespace planarcutter {

namespace {

// Pieces of the parallel path are reported in three size classes, by vertex
// count.
constexpr int kNumSizeClasses = 3;
constexpr uint32_t kHugePieceVertices = 4000000;
constexpr uint32_t kMediumPieceVertices = 1000000;
const char* const kSizeClassName[kNumSizeClasses] = {">=4M", "1M-4M", "<1M"};

int SizeClass(uint32_t n) {
  return n >= kHugePieceVertices ? 0 : n >= kMediumPieceVertices ? 1 : 2;
}

// Refinements are reported in two classes: [0] pieces of weight >= big_weight,
// [1] the others.
constexpr int kNumRefineClasses = 2;

int RefineClass(bool big) { return big ? 0 : 1; }

// Indices into ThreadCounters::refine_count.
enum { kRefineCalls, kRefineBandSize, kRefineAugmentations, kRefineCountKinds };

// The accumulators of one thread: times in nanoseconds, and counts. Each
// thread owns one, aligned so that it shares no cache line with another.
struct alignas(64) ThreadCounters {
  // Parallel path: time per size class and phase, and number of pieces.
  uint64_t piece[kNumSizeClasses][kPhaseCount] = {};
  uint64_t pieces[kNumSizeClasses] = {};
  // BuildPlanarPiece steps per size class.
  uint64_t build[kNumSizeClasses][kBuildPhaseCount] = {};
  // Sequential path.
  uint64_t seq_phase[kSeqPhaseCount] = {};
  // Refinement steps and counts per refinement class.
  uint64_t refine[kNumRefineClasses][kRefinePhaseCount] = {};
  uint64_t refine_count[kNumRefineClasses][kRefineCountKinds] = {};
};

// The accumulators of all threads that recorded something; guarded by
// g_counters_mutex.
std::mutex g_counters_mutex;
std::vector<ThreadCounters*> g_counters;

// The calling thread's accumulators, created and registered on first use.
ThreadCounters& Counters() {
  static thread_local ThreadCounters* counters = nullptr;
  if (!counters) {
    counters = new ThreadCounters();
    std::lock_guard<std::mutex> lock(g_counters_mutex);
    g_counters.push_back(counters);
  }
  return *counters;
}

// The value returned by ProfileSeqSum.
thread_local double g_seq_sum = 0;

uint64_t ToNanos(double sec) { return static_cast<uint64_t>(sec * 1e9); }
double ToSeconds(uint64_t nanos) { return nanos / 1e9; }

const char* const kPhaseName[kPhaseCount] = {
    "build",       "sort",       "bfs",         "validate",
    "tunnel-prep", "tunnel-bfs", "tunnel-post", "tunnel-validate",
    "refine",      "split",      "total"};
const char* const kSeqPhaseName[kSeqPhaseCount] = {"build",
                                                   "sort",
                                                   "bfs",
                                                   "validate",
                                                   "tunnel-prep",
                                                   "tunnel-bfs",
                                                   "tunnel-validate",
                                                   "refine",
                                                   "split",
                                                   "trivial",
                                                   "select",
                                                   "splitPieceSeq-calls",
                                                   "total"};
const char* const kBuildPhaseName[kBuildPhaseCount] = {
    "segments", "rotation", "next", "faces", "outer", "adjacency"};
const char* const kRefinePhaseName[kRefinePhaseCount] = {"region", "network",
                                                         "flow", "cut"};

void AddInto(ThreadCounters& sum, const ThreadCounters& c) {
  for (int s = 0; s < kNumSizeClasses; s++) {
    sum.pieces[s] += c.pieces[s];
    for (int p = 0; p < kPhaseCount; p++) {
      sum.piece[s][p] += c.piece[s][p];
    }
    for (int p = 0; p < kBuildPhaseCount; p++) {
      sum.build[s][p] += c.build[s][p];
    }
  }
  for (int p = 0; p < kSeqPhaseCount; p++) {
    sum.seq_phase[p] += c.seq_phase[p];
  }
  for (int r = 0; r < kNumRefineClasses; r++) {
    for (int p = 0; p < kRefinePhaseCount; p++) {
      sum.refine[r][p] += c.refine[r][p];
    }
    for (int k = 0; k < kRefineCountKinds; k++) {
      sum.refine_count[r][k] += c.refine_count[r][k];
    }
  }
}

void PrintParallelPath(const ThreadCounters& sum) {
  printf("[prof] parallel path, summed wall time per piece (s):\n");
  for (int s = 0; s < kNumSizeClasses; s++) {
    printf("[prof]   %-6s pieces %6llu:", kSizeClassName[s],
           static_cast<unsigned long long>(sum.pieces[s]));
    for (int p = 0; p < kPhaseCount; p++) {
      printf(" %s %.2f", kPhaseName[p], ToSeconds(sum.piece[s][p]));
    }
    printf("\n");
  }
  for (int s = 0; s < kNumSizeClasses; s++) {
    printf("[prof]   %-6s build:", kSizeClassName[s]);
    for (int p = 0; p < kBuildPhaseCount; p++) {
      printf(" %s %.2f", kBuildPhaseName[p], ToSeconds(sum.build[s][p]));
    }
    printf("\n");
  }
}

void PrintRefinement(const ThreadCounters& sum) {
  for (int r = 0; r < kNumRefineClasses; r++) {
    const uint64_t* count = sum.refine_count[r];
    const uint64_t calls = count[kRefineCalls];
    printf(
        "[prof] refinement internals, pieces %s (thread-s): calls %llu avg "
        "region %.0f augmentations %llu |",
        r == 0 ? ">= bigW" : "< bigW", static_cast<unsigned long long>(calls),
        calls ? static_cast<double>(count[kRefineBandSize]) / calls : 0.0,
        static_cast<unsigned long long>(count[kRefineAugmentations]));
    for (int p = 0; p < kRefinePhaseCount; p++) {
      printf(" %s %.2f", kRefinePhaseName[p], ToSeconds(sum.refine[r][p]));
    }
    printf("\n");
  }
}

void PrintSequentialPath(const ThreadCounters& sum) {
  printf("[prof] sequential path (thread-s):");
  for (int p = 0; p < kSeqPhaseCount; p++) {
    printf(" %s %.2f", kSeqPhaseName[p], ToSeconds(sum.seq_phase[p]));
  }
  printf("\n");
  // A second line that accounts for the whole total: the time not covered by
  // any phase (freeing the locals when a split returns, recursing into the
  // children) is added to the split phase.
  double covered = 0;
  for (int p = 0; p < kSeqCall; p++) {
    covered += ToSeconds(sum.seq_phase[p]);
  }
  const double total = ToSeconds(sum.seq_phase[kSeqTotal]);
  const double rest = total - covered;
  printf("[prof] sequential path attributed (thread-s):");
  for (int p = 0; p < kSeqCall; p++) {
    printf(" %s %.2f", kSeqPhaseName[p],
           ToSeconds(sum.seq_phase[p]) + (p == kSeqSplit ? rest : 0));
  }
  printf(" | total %.2f (split includes %.2f of returns / recursion)\n", total,
         rest);
}

}  // namespace

void ProfilePhase(uint32_t n, int phase, double sec) {
  if (g_params.profile) {
    Counters().piece[SizeClass(n)][phase] += ToNanos(sec);
  }
}

void ProfilePieceDone(uint32_t n) {
  if (g_params.profile) {
    Counters().pieces[SizeClass(n)]++;
  }
}

void ProfileSeq(int phase, double sec) {
  if (!g_params.profile) {
    return;
  }
  Counters().seq_phase[phase] += ToNanos(sec);
  if (phase != kSeqCall && phase != kSeqTotal) {
    g_seq_sum += sec;
  }
}

double ProfileSeqSum() { return g_seq_sum; }

void ProfileBuild(uint32_t n, int phase, double sec) {
  if (g_params.profile) {
    Counters().build[SizeClass(n)][phase] += ToNanos(sec);
  }
}

void ProfileRefine(bool big, int phase, double sec) {
  if (g_params.profile) {
    Counters().refine[RefineClass(big)][phase] += ToNanos(sec);
  }
}

void ProfileRefineCounts(bool big, uint64_t band_size, uint64_t augmentations) {
  if (!g_params.profile) {
    return;
  }
  uint64_t* count = Counters().refine_count[RefineClass(big)];
  count[kRefineCalls]++;
  count[kRefineBandSize] += band_size;
  count[kRefineAugmentations] += augmentations;
}

void PrintProfile() {
  if (!g_params.profile) {
    return;
  }
  ThreadCounters sum;
  {
    std::lock_guard<std::mutex> lock(g_counters_mutex);
    for (const ThreadCounters* c : g_counters) {
      AddInto(sum, *c);
    }
  }
  PrintParallelPath(sum);
  PrintRefinement(sum);
  PrintSequentialPath(sum);
  fflush(stdout);
}

}  // namespace planarcutter
