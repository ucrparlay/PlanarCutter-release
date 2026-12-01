// bin2metis: converts a .bin road graph to the METIS / KaHIP text format.
//
//   bin2metis graph.bin out.graph
//
// The output is the unweighted simple undirected graph that planarcutter works
// on (loops and multi-edges removed). Vertex ids are the ids of the .bin plus
// one (the format is 1-based), so an order computed on the output can be
// evaluated directly with planarcutter_eval.
//
// .bin layout: uint64_t n, m; 8n bytes of vertex ids; float lat[n], lon[n];
// uint32_t edge_u[m], edge_v[m], weight[m].
#include <parlay/sequence.h>

#include <cstdint>
#include <cstdio>
#include <vector>

#include "tools/tool_util.h"

int main(int argc, char** argv) {
  if (argc != 3) {
    fprintf(stderr, "usage: bin2metis graph.bin out.graph\n");
    return 1;
  }
  uint64_t n, m;
  parlay::sequence<uint64_t> edges;
  if (!planarcutter::LoadSimpleEdges(argv[1], &n, &m, &edges)) {
    return 2;
  }
  const uint64_t num_edges = edges.size();

  // Both directions of every edge, sorted by tail: the adjacency lists.
  const parlay::sequence<uint64_t> arcs = planarcutter::SortedArcKeys(edges);
  std::vector<uint64_t> first_out(n + 1, 0);
  for (uint64_t arc : arcs) {
    first_out[(arc >> 32) + 1]++;
  }
  for (uint64_t v = 0; v < n; v++) {
    first_out[v + 1] += first_out[v];
  }

  FILE* out = fopen(argv[2], "w");
  if (!out) {
    perror(argv[2]);
    return 2;
  }
  std::vector<char> buffer(1 << 24);
  setvbuf(out, buffer.data(), _IOFBF, buffer.size());
  fprintf(out, "%llu %llu\n", static_cast<unsigned long long>(n),
          static_cast<unsigned long long>(num_edges));
  char text[64];
  for (uint64_t v = 0; v < n; v++) {
    for (uint64_t i = first_out[v]; i < first_out[v + 1]; i++) {
      const uint32_t head = static_cast<uint32_t>(arcs[i]);
      const int length = snprintf(text, sizeof text,
                                  i == first_out[v] ? "%u" : " %u", head + 1);
      fwrite(text, 1, length, out);
    }
    fputc('\n', out);
  }
  fclose(out);
  fprintf(stderr,
          "bin2metis: n=%llu, %llu input edges, %llu simple undirected edges\n",
          static_cast<unsigned long long>(n),
          static_cast<unsigned long long>(m),
          static_cast<unsigned long long>(num_edges));
  return 0;
}
