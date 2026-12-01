// Reading the road graph and reading / writing vertex orders.
//
// The input is an undirected graph with one coordinate (latitude, longitude)
// per vertex. After loading, the vertices are relabeled in Morton (Z) order of
// their coordinates, so that vertices close in the plane get close ids; all
// later stages benefit from the memory locality. Loading and relabeling are
// not part of the timed ordering.
//
// Order files always use the vertex ids of the input file.
#ifndef PLANARCUTTER_SRC_GRAPH_GRAPH_H_
#define PLANARCUTTER_SRC_GRAPH_GRAPH_H_

#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "src/util/common.h"

namespace planarcutter {

// The weight of a closed direction (a one-way road) in a .bin file.
constexpr uint32_t kClosedWeight = 0xFFFFFFFFu;

// An undirected graph with coordinates. Edge e joins edge_u[e] <= edge_v[e].
struct InputGraph {
  uint32_t num_vertices = 0;
  PodVector<uint32_t> edge_u, edge_v;
  // Travel time or distance of the direction edge_u -> edge_v, and of
  // edge_v -> edge_u if it differs (otherwise edge_weight_back is empty);
  // kClosedWeight for a closed direction. Only the evaluation reads them.
  PodVector<uint32_t> edge_weight, edge_weight_back;
  // Coordinates in degrees.
  PodVector<float> lat, lon;
  // Integer coordinates: x = lon * 1e6, y = lat * 1e6.
  PodVector<int64_t> x, y;
};

// Loads the graph <prefix>.bin if that file can be read, otherwise the DIMACS
// files <prefix>.dist.gr and <prefix>.co. With reverse_weights, also the
// weights of the directions v -> u, if the .bin file has them.
//
// The .bin layout is: uint64 n, m; uint64 osm_id[n]; float lat[n], lon[n];
// uint32 u[m], v[m], weight[m] (u -> v), and optionally weight_back[m]
// (v -> u; without it, both directions have weight[m]). The file is trusted to
// describe a simple graph. The DIMACS reader drops loops and duplicate edges
// and gives both directions of an edge the smallest weight of its arcs.
InputGraph LoadGraph(const std::string& prefix, bool reverse_weights = false);

// g_orig_id[v] is the input-file id of vertex v after MortonRelabel.
extern PodVector<uint32_t> g_orig_id;

// Relabels the vertices of input in Morton order of their coordinates and
// fills g_orig_id.
void MortonRelabel(InputGraph& input);

// An order file holds one uint32 per rank: the input-file id of the vertex
// eliminated at that rank.

// Reads count elements of elem_size bytes at byte offset `offset` of fd into
// dst, with one pread loop per block running in parallel. Returns false on a
// read error or a short file.
inline bool ParallelPread(int fd, void* dst, size_t elem_size, size_t count,
                          uint64_t offset) {
  constexpr size_t kBlock = 1 << 26;
  const size_t bytes = elem_size * count;
  const size_t num_blocks = (bytes + kBlock - 1) / kBlock;
  std::atomic<bool> ok{true};
  parlay::parallel_for(
      0, num_blocks,
      [&](size_t b) {
        size_t pos = b * kBlock, len = std::min(kBlock, bytes - pos);
        char* p = static_cast<char*>(dst) + pos;
        while (len > 0) {
          const ssize_t got = pread(fd, p, len, offset + pos);
          if (got <= 0) {
            ok = false;
            return;
          }
          p += got;
          pos += got;
          len -= got;
        }
      },
      1);
  return ok;
}

// Writes order, given in relabeled ids, to file.
void SaveOrder(const std::string& file, const PodVector<unsigned>& order);

// Reads the order of an n-vertex graph from file as stored, i.e. in input-file
// ids. Returns false if the file is missing or too short.
bool LoadOrder(const std::string& file, std::vector<unsigned>& order,
               uint32_t n);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_GRAPH_GRAPH_H_
