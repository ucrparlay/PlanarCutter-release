// osm2bin: extracts the car road graph of an OpenStreetMap extract (.osm.pbf)
// in the .bin format of planarcutter, with RoutingKit's OSM loader and car
// profile.
//
//   osm2bin IN.osm.pbf OUT.bin
//
// Vertices are the OSM nodes RoutingKit keeps for car routing (the .bin header
// stores their OSM ids). Vertices u < v are joined by an edge if a way usable
// by cars runs between them in at least one direction. weight[e] is the travel
// time of the direction edge_u -> edge_v and weight_back[e] that of
// edge_v -> edge_u, in milliseconds: geo distance (m) * 3600 / speed (km/h),
// the smallest over the ways between the two vertices. A direction that no way
// allows (one-way roads) has the weight 0xFFFFFFFF. Ferries of more than about
// 1000 km take more than 1e9 ms; the programs of planarcutter clamp the weights
// to 1e9.
//
// .bin layout: uint64_t n, m; uint64_t osm_id[n]; float lat[n], lon[n];
// uint32_t edge_u[m], edge_v[m], weight[m], weight_back[m].
#include <routingkit/id_mapper.h>
#include <routingkit/osm_graph_builder.h>
#include <routingkit/osm_profile.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace {

constexpr uint32_t kClosed = 0xFFFFFFFFu;

// An arc of the routing graph as an edge u < v with the travel times of its two
// directions, one of them closed.
struct Arc {
  uint32_t u, v, forward, backward;
};

}  // namespace

int main(int argc, char** argv) {
  using namespace RoutingKit;
  if (argc != 3) {
    fprintf(stderr, "usage: osm2bin IN.osm.pbf OUT.bin\n");
    return 2;
  }
  const std::string pbf = argv[1];
  const OSMRoutingIDMapping mapping = load_osm_id_mapping_from_pbf(
      pbf, nullptr,
      [&](uint64_t id, const TagMap& tags) {
        return is_osm_way_used_by_cars(id, tags, nullptr);
      },
      nullptr);
  std::vector<unsigned> way_speed(mapping.is_routing_way.population_count());
  const OSMRoutingGraph graph = load_osm_routing_graph_from_pbf(
      pbf, mapping,
      [&](uint64_t id, unsigned routing_way, const TagMap& tags) {
        way_speed[routing_way] = get_osm_way_speed(id, tags, nullptr);
        return get_osm_car_direction_category(id, tags, nullptr);
      },
      nullptr, nullptr);
  const IDMapper node_map(mapping.is_routing_node);
  const uint64_t n = graph.node_count();

  std::vector<Arc> arcs;
  for (uint32_t u = 0; u < n; u++) {
    for (unsigned a = graph.first_out[u]; a < graph.first_out[u + 1]; a++) {
      const uint32_t v = graph.head[a];
      if (u == v) {
        continue;
      }
      const uint64_t ms = static_cast<uint64_t>(graph.geo_distance[a]) * 3600 /
                          std::max(1u, way_speed[graph.way[a]]);
      const uint32_t time = static_cast<uint32_t>(
          std::min<uint64_t>(kClosed - 1, std::max<uint64_t>(1, ms)));
      arcs.push_back(u < v ? Arc{u, v, time, kClosed}
                           : Arc{v, u, kClosed, time});
    }
  }
  std::sort(arcs.begin(), arcs.end(), [](const Arc& p, const Arc& q) {
    return p.u != q.u ? p.u < q.u : p.v < q.v;
  });
  // One edge per pair of vertices, with the fastest arc of each direction.
  std::vector<uint32_t> edge_u, edge_v, weight, weight_back;
  uint64_t one_way = 0;
  for (size_t i = 0; i < arcs.size();) {
    const uint32_t u = arcs[i].u, v = arcs[i].v;
    uint32_t forward = kClosed, backward = kClosed;
    for (; i < arcs.size() && arcs[i].u == u && arcs[i].v == v; i++) {
      forward = std::min(forward, arcs[i].forward);
      backward = std::min(backward, arcs[i].backward);
    }
    edge_u.push_back(u);
    edge_v.push_back(v);
    weight.push_back(forward);
    weight_back.push_back(backward);
    one_way += forward == kClosed || backward == kClosed;
  }
  const uint64_t m = edge_u.size();

  std::vector<uint64_t> osm_id(n);
  for (uint64_t i = 0; i < n; i++) {
    osm_id[i] = node_map.to_global(i);
  }
  FILE* fp = fopen(argv[2], "wb");
  if (!fp) {
    perror(argv[2]);
    return 1;
  }
  fwrite(&n, 8, 1, fp);
  fwrite(&m, 8, 1, fp);
  fwrite(osm_id.data(), 8, n, fp);
  fwrite(graph.latitude.data(), 4, n, fp);
  fwrite(graph.longitude.data(), 4, n, fp);
  fwrite(edge_u.data(), 4, m, fp);
  fwrite(edge_v.data(), 4, m, fp);
  fwrite(weight.data(), 4, m, fp);
  if (fwrite(weight_back.data(), 4, m, fp) != m || fclose(fp) != 0) {
    fprintf(stderr, "osm2bin: %s: write error\n", argv[2]);
    return 1;
  }
  printf("%s: n=%llu m=%llu (%llu one-way edges)\n", argv[2],
         static_cast<unsigned long long>(n), static_cast<unsigned long long>(m),
         static_cast<unsigned long long>(one_way));
  return 0;
}
