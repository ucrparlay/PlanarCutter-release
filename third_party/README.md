# Vendored dependencies

Both libraries are included under their own licenses (`parlaylib/LICENSE`, `RoutingKit/LICENSE`).

## parlaylib/

ParlayLib (https://github.com/cmuparlay/parlaylib, MIT license), headers of commit `36459f4`, with one change to the
block allocator (`parlay/alloc.h`, `parlay/internal/pool_allocator.h`; the changed lines are marked `planarcutter`):

- the largest pooled block size is capped at 128 MB (the environment variable `PARLAY_MAX_POOL_LOG=k` sets 2^k bytes).
  Upstream pools blocks up to 1/64 of the machine's memory and never returns them, so the per-level allocations of
  the nested dissection would grow the pools without bound;
- `memory_clear_above(bytes)` frees the pooled free blocks larger than `bytes`; PlanarCutter calls it between the levels
  of the nested dissection.
- the two counters `large_allocated` / `large_used` of `pool_allocator` sit on cache lines of their own: every large
  allocation writes them, and the fields next to them are read by every allocation (false sharing cost a few percent of
  the ordering time, depending on where the linker placed the allocator).

One change to `parlay/parallel.h` (marked `planarcutter`): `conservative` defaults to `true` in `parallel_for` /
`par_do` / `parallel_do` / `blocked_for` / `par_do_if`. A join then waits for its stolen half instead of running other
jobs meanwhile, which keeps a large piece of the recursion from waiting for a small one. The level loop of the nested
dissection passes `false` explicitly.

## RoutingKit/

RoutingKit (https://github.com/RoutingKit/RoutingKit, BSD 2-clause license), commit `03bbbf5`: the headers, the sources
needed for the CCH (`planarcutter_eval` and the CCH tools) and for the inertial-flow separator (`planarcutter
-if-fallback 1`), built with OpenMP for the parallel customization, and the OpenStreetMap loader (`src/osm_*.cpp`),
which only `build/osm2bin` links (`make osm`, needs zlib).

Changes:

- `#include` lines: the headers include each other with quotes (`"routingkit/..."` instead of `<routingkit/...>`), and
  `src/buffered_asynchronous_reader.cpp` additionally includes `<stdexcept>`, which newer compilers need.
- `src/osm_decoder.cpp`: `std::memory_order::memory_order_seq_cst` is written `std::memory_order_seq_cst`, the
  spelling C++20 accepts.
- `src/osm_graph_builder.cpp` (marked `PlanarCutter`): the length of a way is summed by a copy of `geo_dist` in which
  - the cosine of two (almost) equal points, which can round to slightly above 1, gives the distance 0; upstream takes
    its `acos`, which is NaN, and converts the length to `unsigned`, which is undefined;
  - the two multiply-adds are written as `std::fma`. With them, `-ffp-contract=off` and no `-ffast-math` for the OSM
    sources (see the Makefile), `osm2bin` extracts the same graph, bit for bit, independently of the CPU and of how the
    compiler would fuse multiply-adds.
