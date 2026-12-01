// ranks2order: converts a rank text file (line v holds the rank of vertex v, as
// written by InertialFlowCutter, METIS or ParMETIS) to a binary order file
// (uint32_t order[rank] = vertex), the format planarcutter_eval reads.
//
//   ranks2order ranks.txt out.order
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char** argv) {
  if (argc != 3) {
    fprintf(stderr, "usage: ranks2order ranks.txt out.order\n");
    return 1;
  }
  FILE* in = fopen(argv[1], "rb");
  if (!in) {
    perror(argv[1]);
    return 1;
  }
  fseek(in, 0, SEEK_END);
  const size_t file_size = ftell(in);
  fseek(in, 0, SEEK_SET);
  std::vector<char> text(file_size + 1);
  if (fread(text.data(), 1, file_size, in) != file_size) {
    return 2;
  }
  text[file_size] = 0;
  fclose(in);

  std::vector<uint32_t> rank;
  rank.reserve(file_size / 8);
  for (const char* p = text.data(); *p;) {
    while (*p == '\n' || *p == '\r' || *p == ' ') {
      p++;
    }
    if (!*p) {
      break;
    }
    char* end;
    rank.push_back(static_cast<uint32_t>(strtoul(p, &end, 10)));
    p = end;
  }

  constexpr uint32_t kUnset = 0xFFFFFFFFu;
  const size_t n = rank.size();
  std::vector<uint32_t> order(n, kUnset);
  for (size_t v = 0; v < n; v++) {
    if (rank[v] >= n || order[rank[v]] != kUnset) {
      fprintf(stderr, "not a permutation at line %zu\n", v);
      return 3;
    }
    order[rank[v]] = static_cast<uint32_t>(v);
  }
  FILE* out = fopen(argv[2], "wb");
  if (!out) {
    perror(argv[2]);
    return 1;
  }
  fwrite(order.data(), 4, n, out);
  fclose(out);
  printf("%s: %zu vertices\n", argv[2], n);
  return 0;
}
