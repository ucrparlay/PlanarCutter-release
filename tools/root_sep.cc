// root_sep: the root separator of a nested-dissection order, read off its
// elimination tree.
//
//   root_sep graph.bin order label out.csv [tau]
//
// Starting at the root of the largest elimination-tree component, the tool
// walks down the heaviest child while the second-heaviest child subtree holds
// less than tau (default 0.05) of the component: separator vertices may carry
// small pendant subtrees that must not end the walk. It stops at the first
// vertex whose two largest child subtrees are both heavy, which is where the
// component splits. The vertices visited are the separator; they are appended
// to out.csv as "label,vertex,lat,lon" lines.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

constexpr uint32_t kNone = 0xFFFFFFFFu;

// Undirected graph as adjacency arrays: the neighbors of v are
// adj[first[v]] .. adj[first[v + 1] - 1].
struct Graph {
  uint64_t n = 0;
  std::vector<float> lat, lon;
  std::vector<uint64_t> first;
  std::vector<uint32_t> adj;
};

bool ReadGraph(const char* file, Graph* graph) {
  FILE* in = fopen(file, "rb");
  uint64_t n, m;
  if (!in || fread(&n, 8, 1, in) != 1 || fread(&m, 8, 1, in) != 1) {
    perror(file);
    return false;
  }
  fseek(in, 8 * n, SEEK_CUR);  // vertex ids
  graph->n = n;
  graph->lat.resize(n);
  graph->lon.resize(n);
  if (fread(graph->lat.data(), 4, n, in) != n ||
      fread(graph->lon.data(), 4, n, in) != n) {
    return false;
  }
  std::vector<uint32_t> edge_u(m), edge_v(m);
  if (fread(edge_u.data(), 4, m, in) != m ||
      fread(edge_v.data(), 4, m, in) != m) {
    return false;
  }
  fclose(in);
  std::vector<uint64_t>& first = graph->first;
  first.assign(n + 1, 0);
  for (uint64_t e = 0; e < m; e++) {
    first[edge_u[e] + 1]++;
    first[edge_v[e] + 1]++;
  }
  for (uint64_t v = 0; v < n; v++) {
    first[v + 1] += first[v];
  }
  graph->adj.resize(first[n]);
  std::vector<uint64_t> next(first.begin(), first.end() - 1);
  for (uint64_t e = 0; e < m; e++) {
    graph->adj[next[edge_u[e]]++] = edge_v[e];
    graph->adj[next[edge_v[e]]++] = edge_u[e];
  }
  return true;
}

// Elimination-tree parent of every vertex (kNone for roots), by Liu's
// algorithm with path compression.
std::vector<uint32_t> EliminationTree(const Graph& graph,
                                      const std::vector<uint32_t>& order) {
  const uint64_t n = graph.n;
  std::vector<uint32_t> rank(n);
  for (uint64_t r = 0; r < n; r++) {
    rank[order[r]] = static_cast<uint32_t>(r);
  }
  // ancestor[x]: some ancestor of x among the vertices eliminated so far, a
  // shortcut towards the root of its current tree.
  std::vector<uint32_t> parent(n, kNone), ancestor(n, kNone);
  for (uint64_t r = 0; r < n; r++) {
    const uint32_t v = order[r];
    for (uint64_t i = graph.first[v]; i < graph.first[v + 1]; i++) {
      uint32_t x = graph.adj[i];
      if (rank[x] >= r) {
        continue;
      }
      while (ancestor[x] != kNone && ancestor[x] != v) {
        const uint32_t next = ancestor[x];
        ancestor[x] = v;
        x = next;
      }
      if (ancestor[x] == kNone) {
        ancestor[x] = v;
        parent[x] = v;
      }
    }
  }
  return parent;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 5) {
    fprintf(stderr, "usage: root_sep graph.bin order label out.csv [tau]\n");
    return 1;
  }
  const char* label = argv[3];
  const double tau = argc > 5 ? atof(argv[5]) : 0.05;
  Graph graph;
  if (!ReadGraph(argv[1], &graph)) {
    return 2;
  }
  const uint64_t n = graph.n;
  FILE* order_file = fopen(argv[2], "rb");
  std::vector<uint32_t> order(n);
  if (!order_file || fread(order.data(), 4, n, order_file) != n) {
    fprintf(stderr, "bad order %s\n", argv[2]);
    return 2;
  }
  fclose(order_file);

  const std::vector<uint32_t> parent = EliminationTree(graph, order);
  // Children are eliminated before their parents.
  std::vector<uint64_t> subtree_size(n, 1);
  for (uint64_t r = 0; r < n; r++) {
    const uint32_t v = order[r];
    if (parent[v] != kNone) {
      subtree_size[parent[v]] += subtree_size[v];
    }
  }
  // The children of v are children[first_child[v]] ..
  // children[first_child[v + 1] - 1].
  std::vector<uint64_t> first_child(n + 1, 0);
  for (uint64_t v = 0; v < n; v++) {
    if (parent[v] != kNone) {
      first_child[parent[v] + 1]++;
    }
  }
  for (uint64_t v = 0; v < n; v++) {
    first_child[v + 1] += first_child[v];
  }
  std::vector<uint32_t> children(first_child[n]);
  {
    std::vector<uint64_t> next(first_child.begin(), first_child.end() - 1);
    for (uint64_t v = 0; v < n; v++) {
      if (parent[v] != kNone) {
        children[next[parent[v]]++] = static_cast<uint32_t>(v);
      }
    }
  }

  uint32_t root = kNone;
  for (uint64_t v = 0; v < n; v++) {
    if (parent[v] == kNone &&
        (root == kNone || subtree_size[v] > subtree_size[root])) {
      root = static_cast<uint32_t>(v);
    }
  }
  const uint64_t component_size = subtree_size[root];
  std::vector<uint32_t> separator;
  uint32_t x = root;
  while (true) {
    separator.push_back(x);
    uint32_t heaviest = kNone, second = kNone;
    for (uint64_t i = first_child[x]; i < first_child[x + 1]; i++) {
      const uint32_t child = children[i];
      if (heaviest == kNone || subtree_size[child] > subtree_size[heaviest]) {
        second = heaviest;
        heaviest = child;
      } else if (second == kNone ||
                 subtree_size[child] > subtree_size[second]) {
        second = child;
      }
    }
    if (heaviest == kNone) {
      break;
    }
    if (second != kNone && subtree_size[second] >= tau * component_size) {
      const uint64_t rest = component_size - separator.size() -
                            subtree_size[heaviest] - subtree_size[second];
      printf(
          "%s: component %llu vertices, root separator %zu vertices, split "
          "into %llu / %llu (+ %llu in smaller pieces)\n",
          label, static_cast<unsigned long long>(component_size),
          separator.size(),
          static_cast<unsigned long long>(subtree_size[heaviest]),
          static_cast<unsigned long long>(subtree_size[second]),
          static_cast<unsigned long long>(rest));
      break;
    }
    x = heaviest;
  }

  FILE* out = fopen(argv[4], "a");
  if (!out) {
    perror(argv[4]);
    return 2;
  }
  for (uint32_t v : separator) {
    fprintf(out, "%s,%u,%.6f,%.6f\n", label, v, graph.lat[v], graph.lon[v]);
  }
  fclose(out);
  return 0;
}
