// Helpers shared by planarcutter_eval and the tools: the arc lists RoutingKit
// expects, the median of repeated timings, and a reader for the tools that work
// on the vertex ids of a .bin file rather than on the relabeled graph of
// planarcutter.
#ifndef PLANARCUTTER_TOOLS_TOOL_UTIL_H_
#define PLANARCUTTER_TOOLS_TOOL_UTIL_H_

#include <fcntl.h>
#include <parlay/parallel.h>
#include <parlay/primitives.h>
#include <parlay/sequence.h>
#include <unistd.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <utility>
#include <vector>

#include <routingkit/constants.h>

#include "src/graph/graph.h"

namespace planarcutter {

struct Arcs {
  std::vector<unsigned> tail, head, weight;
};

// Both directions of every edge of the graph, sorted by (tail, head) as
// RoutingKit expects. The arc edge_v -> edge_u weighs edge_weight_back[e] if
// the graph has reverse weights, otherwise edge_weight[e]. A closed direction
// gets RoutingKit's inf_weight, which its searches and customization skip, so
// the CCH has the same structure as with two open directions.
inline Arcs BuildArcs(const InputGraph& input) {
  const size_t num_arcs = 2 * input.edge_u.size();
  const bool has_back = !input.edge_weight_back.empty();
  auto keyed = parlay::tabulate(num_arcs, [&](size_t i) {
    const size_t e = i / 2;
    const uint64_t tail = (i & 1) ? input.edge_v[e] : input.edge_u[e];
    const uint64_t head = (i & 1) ? input.edge_u[e] : input.edge_v[e];
    uint32_t w = (i & 1) && has_back ? input.edge_weight_back[e]
                                     : input.edge_weight[e];
    if (w == kClosedWeight) {
      w = RoutingKit::inf_weight;
    }
    return std::pair<uint64_t, uint32_t>((tail << 32) | head, w);
  });
  auto sorted = parlay::sort(keyed);
  Arcs arcs;
  arcs.tail.resize(num_arcs);
  arcs.head.resize(num_arcs);
  arcs.weight.resize(num_arcs);
  parlay::parallel_for(0, num_arcs, [&](size_t i) {
    arcs.tail[i] = sorted[i].first >> 32;
    arcs.head[i] = static_cast<uint32_t>(sorted[i].first);
    arcs.weight[i] = sorted[i].second;
  });
  return arcs;
}

inline double Median(std::vector<double> values) {
  std::sort(values.begin(), values.end());
  const size_t k = values.size();
  return k % 2 ? values[k / 2] : (values[k / 2 - 1] + values[k / 2]) / 2;
}

// Reads the edges of a .bin file (layout: see LoadGraph in src/graph/graph.h)
// and returns the simple undirected graph planarcutter works on, without loops
// and duplicate edges: edge {u, v} with u < v is the key (u << 32) | v, and the
// keys are sorted. The vertex ids are those of the file. Sets *num_vertices
// and *num_input_edges to the counts in the file header. Returns false, after
// printing a message if the file cannot be opened, on a read error.
inline bool LoadSimpleEdges(const char* file, uint64_t* num_vertices,
                            uint64_t* num_input_edges,
                            parlay::sequence<uint64_t>* simple_edges) {
  const int fd = open(file, O_RDONLY);
  if (fd < 0) {
    perror(file);
    return false;
  }
  uint64_t header[2];
  if (pread(fd, header, 16, 0) != 16) {
    close(fd);
    return false;
  }
  const uint64_t n = header[0], m = header[1];
  // The edge arrays follow the header, the vertex ids, lat and lon.
  const uint64_t edges_offset = 16 + 16 * n;
  std::vector<uint32_t> edge_u(m), edge_v(m);
  const bool ok = ParallelPread(fd, edge_u.data(), 4, m, edges_offset) &&
                  ParallelPread(fd, edge_v.data(), 4, m, edges_offset + 4 * m);
  close(fd);
  if (!ok) {
    return false;
  }
  auto edges = parlay::tabulate(m, [&](size_t e) {
    uint32_t u = edge_u[e], v = edge_v[e];
    if (u > v) {
      std::swap(u, v);
    }
    return (static_cast<uint64_t>(u) << 32) | v;
  });
  // The temporaries are released as soon as possible: cch_mem measures the
  // memory of what follows.
  std::vector<uint32_t>().swap(edge_u);
  std::vector<uint32_t>().swap(edge_v);
  edges = parlay::filter(edges, [](uint64_t key) {
    return static_cast<uint32_t>(key >> 32) != static_cast<uint32_t>(key);
  });
  edges = parlay::remove_duplicates_ordered(edges, std::less<uint64_t>());
  *num_vertices = n;
  *num_input_edges = m;
  *simple_edges = std::move(edges);
  return true;
}

// Both directions of the edges returned by LoadSimpleEdges, as keys
// (tail << 32) | head sorted by (tail, head).
inline parlay::sequence<uint64_t> SortedArcKeys(
    const parlay::sequence<uint64_t>& simple_edges) {
  return parlay::sort(
      parlay::flatten(parlay::map(simple_edges, [](uint64_t key) {
        return parlay::sequence<uint64_t>{key, (key << 32) | (key >> 32)};
      })));
}

}  // namespace planarcutter

#endif  // PLANARCUTTER_TOOLS_TOOL_UTIL_H_
