// Centroid decomposition of a tree, used to order tree-shaped pieces and tall
// pendant trees with an elimination tree of logarithmic height.
#ifndef PLANARCUTTER_SRC_ND_TREE_ORDER_H_
#define PLANARCUTTER_SRC_ND_TREE_ORDER_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "src/util/common.h"

namespace planarcutter {

// Orders a forest, given as CSR adjacency lists (adj_first: offsets, adj:
// neighbours), by centroid decomposition. Compute(s) takes the tree of s among
// the vertices not yet removed, orders the components left by removing its
// centroid (recursively), then the centroid; the elimination tree of a tree of
// n vertices has height at most log2(n) + 1. The ordered vertices are appended
// to `order` and marked in `removed`. Callers can set `removed` beforehand to
// cut the forest.
struct CentroidOrder {
  const std::vector<uint32_t>& adj_first;
  const std::vector<uint32_t>& adj;
  std::vector<uint8_t>& removed;
  std::vector<uint32_t>& order;
  // Working state of one Compute call, valid for the vertices of comp.
  std::vector<uint32_t> subtree_size;
  // Parent in the BFS tree rooted at s; parent[s] = s.
  std::vector<uint32_t> parent;
  std::vector<uint32_t> comp;  // the tree of s in BFS order

  CentroidOrder(const std::vector<uint32_t>& adj_first,
                const std::vector<uint32_t>& adj, std::vector<uint8_t>& removed,
                std::vector<uint32_t>& order)
      : adj_first(adj_first),
        adj(adj),
        removed(removed),
        order(order),
        subtree_size(removed.size(), 0),
        parent(removed.size(), kNone) {}

  void Compute(uint32_t s) {
    // BFS. In a tree the only visited neighbour of a vertex is its parent.
    comp.clear();
    comp.push_back(s);
    parent[s] = s;
    for (size_t i = 0; i < comp.size(); i++) {
      const uint32_t v = comp[i];
      for (uint32_t a = adj_first[v]; a < adj_first[v + 1]; a++) {
        const uint32_t w = adj[a];
        if (!removed[w] && w != parent[v]) {
          parent[w] = v;
          comp.push_back(w);
        }
      }
    }
    // Subtree sizes, in reverse BFS order so that children come first.
    const uint32_t total = comp.size();
    for (size_t i = comp.size(); i-- > 0;) {
      const uint32_t v = comp[i];
      subtree_size[v] = 1;
      for (uint32_t a = adj_first[v]; a < adj_first[v + 1]; a++) {
        const uint32_t w = adj[a];
        if (!removed[w] && parent[w] == v) {
          subtree_size[v] += subtree_size[w];
        }
      }
    }
    // The centroid: the first vertex in BFS order whose removal leaves no
    // part of more than total / 2 vertices.
    uint32_t centroid = s;
    for (uint32_t v : comp) {
      uint32_t largest = total - subtree_size[v];
      for (uint32_t a = adj_first[v]; a < adj_first[v + 1]; a++) {
        const uint32_t w = adj[a];
        if (!removed[w] && parent[w] == v) {
          largest = std::max(largest, subtree_size[w]);
        }
      }
      if (largest <= total / 2) {
        centroid = v;
        break;
      }
    }
    removed[centroid] = 1;
    // The recursion overwrites comp, so the neighbours are collected first.
    std::vector<uint32_t> neighbors;
    for (uint32_t a = adj_first[centroid]; a < adj_first[centroid + 1]; a++) {
      if (!removed[adj[a]]) {
        neighbors.push_back(adj[a]);
      }
    }
    for (uint32_t w : neighbors) {
      Compute(w);
    }
    order.push_back(centroid);
  }
};

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_ND_TREE_ORDER_H_
