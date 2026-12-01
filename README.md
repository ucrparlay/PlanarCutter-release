# PlanarCutter

PlanarCutter computes nested-dissection orders of road networks in parallel. Such an order is the preprocessing step of
Customizable Contraction Hierarchies (CCH): the smaller its separators, the faster customization and queries.
PlanarCutter uses the geometry of the network: it draws the graph in the plane, finds short separators as *walls* in
that drawing, and does so with ParlayLib on all cores. The order it returns does not depend on the number of threads.

## Requirements

- Linux, x86-64
- GCC 12 or newer (C++20) with OpenMP, GNU make
- optional: [jemalloc](https://jemalloc.net) (recommended, used for all measurements of the paper)
- for getting the graphs (`scripts/get_graphs.sh`): `curl`, `md5sum` and `xz`; to convert the original data instead,
  also `gzip`, `tar` and, for the OpenStreetMap graphs, zlib (development headers)
- for the experiment scripts: `numactl` and GNU time (`/usr/bin/time`)
- for the figure script: Python 3 with numpy and matplotlib

ParlayLib and RoutingKit are bundled in `third_party/`; nothing else has to be installed to build and run
`planarcutter`.

## Build

```
make -j      # everything in build/ except osm2bin
make osm     # build/osm2bin, the converter of OpenStreetMap extracts (needs zlib)
```

This builds into `build/`. On RHEL-like systems the Makefile picks `gcc-toolset-14` when it is installed;
otherwise set the compiler with `make CXX=g++-13`.

## Graphs

The 16 road networks of the paper are not part of the repository. `scripts/get_graphs.sh` downloads them as
`data/<graph>.bin` from their Zenodo record ([doi:10.5281/zenodo.24706525](https://doi.org/10.5281/zenodo.24706525)),
7 GB compressed with xz:

```
scripts/get_graphs.sh              # all 16 graphs
scripts/get_graphs.sh NY USA       # some of them
```

Every file is checked against the MD5 sum of the file the paper used; a graph that is already there and correct is
skipped. The graphs come from these sources:

| Graphs | Source | Converted by |
|---|---|---|
| NY, FLA, CAL, E, W, CTR, USA | [9th DIMACS Implementation Challenge](https://www.diag.uniroma1.it/challenge9/), distance graphs (`USA-road-d.*`) | `graph2bin dimacs` |
| germany, asia, europe | [10th DIMACS Implementation Challenge](https://sites.cc.gatech.edu/dimacs10/), street graphs (`*.osm`), from the [SuiteSparse Matrix Collection](https://sparse.tamu.edu/DIMACS10) | `graph2bin mtx` |
| australia, south-america, africa | OpenStreetMap, [Geofabrik](https://download.geofabrik.de) extracts of 2026-10-01 | `osm2bin` |
| north-america, europe-osm | OpenStreetMap, Geofabrik extracts of 2026-09-14 and 2026-10-08 | `osm2bin` |
| planet | OpenStreetMap, [planet file](https://planet.openstreetmap.org/pbf/) of 2026-10-05 | `osm2bin` |

With `GRAPH_SOURCE=original`, the script downloads these sources instead and converts them; the result is the same
files, bit for bit. Geofabrik no longer offers the extracts of north-america and europe that the paper used: for these
two graphs, put the `.osm.pbf` files into `PBF_DIR` or take them from Zenodo. The original OpenStreetMap data is large
(planet 95 GB, europe 35 GB, north-america 19 GB), and so are the time and memory of its conversion (africa, an 8 GB
extract: 5 minutes and 10 GB; planet: 50 minutes and 52 GB).

Further settings: `GRAPH_DIR` (target, default `data/`), `GRAPH_URL` (a directory with the `<graph>.bin.xz` files,
default the Zenodo record), `DOWNLOAD_DIR` (downloads, default `$GRAPH_DIR/download`, deleted after a successful
conversion unless `KEEP_DOWNLOADS=1`), `PBF_DIR`, and the locations of the original data `DIMACS9_URL`,
`SUITESPARSE_URL`, `GEOFABRIK_URL`, `PLANET_URL`. The 16 `.bin` files take 23 GB.

**Other graphs.** A graph in the format of the 9th DIMACS Challenge can be used directly (`P.dist.gr` and `P.co`, see
below) or converted, as can the other formats:

```
build/graph2bin dimacs GRAPH.gr COORDS.co OUT.bin      # 9th DIMACS Challenge
build/graph2bin metis GRAPH.graph COORDS.xyz OUT.bin   # 10th DIMACS Challenge (METIS, coordinates in 1e-5 degrees)
build/graph2bin mtx GRAPH.mtx COORDS.mtx OUT.bin       # the same graphs as Matrix Market files of SuiteSparse
build/osm2bin EXTRACT.osm.pbf OUT.bin                  # car road graph of an OpenStreetMap extract
```

The edge weights are the given ones (`dimacs`), the edge lengths in meters (`metis`, `mtx`: these graphs are
unweighted), or the travel times by car in milliseconds (`osm2bin`, RoutingKit's car profile). The converters compute
the same file on every machine; the comments at the top of `tools/graph2bin.cc` and `tools/osm2bin.cc` give the
details.

## Quick start

```
# get the graph data/USA.bin (see Graphs)
scripts/get_graphs.sh USA

# order it with 16 threads
PARLAY_NUM_THREADS=16 build/planarcutter data/USA -o USA.order

# CCH quality of the order: arcs, search space, customization and query time
build/planarcutter_eval data/USA USA.order planarcutter

# compare several orders of the same graph
build/planarcutter_eval data/USA -ss-only USA.order planarcutter other.order other
```

`planarcutter` prints, among other statistics, the ordering time (`[time] ordering ...`) and a hash of the order
(`[order] hash ...`; equal orders have equal hashes). To use jemalloc, start the programs with
`LD_PRELOAD=/path/to/libjemalloc.so.2`.

## File formats

**Graph.** The programs take a path prefix `P` and read `P.bin` if it exists, otherwise the DIMACS files `P.dist.gr`
and `P.co` (9th DIMACS Implementation Challenge format). The ordering treats the graph as undirected; loops and
parallel edges are removed. The edge weights, which only the evaluation reads, can differ by direction. `P.bin` is
binary, little-endian:

```
uint64  n, m
uint64  id[n]           original vertex ids (not read)
float32 lat[n], lon[n]  degrees
uint32  eu[m], ev[m]    edge endpoints, 0-based
uint32  weight[m]       weight of the direction eu -> ev
uint32  weight_back[m]  optional: weight of the direction ev -> eu (without it, both directions have weight[m])
```

A weight of `0xFFFFFFFF` marks a closed direction (a one-way road); the other weights are clamped to [1, 10^9]. In the
DIMACS files, an edge gets the smallest weight of its arcs in both directions.

**Order.** Binary, `n` values of type `uint32`: entry `r` is the vertex (0-based index of the input graph) eliminated
at rank `r`.

## Programs

| Binary | Purpose |
|---|---|
| `build/planarcutter` | computes the order; threads from `PARLAY_NUM_THREADS` (default: all) |
| `build/planarcutter_seq` | the same code without the scheduler (`-DPARLAY_SEQUENTIAL`), for one-thread measurements |
| `build/planarcutter_eval` | CCH quality of orders, measured with RoutingKit: CCH arcs, search space, elimination-tree height, customization and query time |
| `build/cch_build` | time of building the CCH of an order: RoutingKit's sequential constructor or the parallel construction of this project |
| `build/cch_mem` | memory of building the CCH of an order |
| `build/rank_query` | CCH query time by Dijkstra rank |
| `build/root_sep` | the top-level separator of an order, as CSV (drawn by `tools/plot_graph_seps.py`) |
| `build/bin2metis` | `.bin` graph to METIS / KaHIP graph format |
| `build/graph2bin` | graphs of the 9th and 10th DIMACS Challenges (DIMACS, METIS or Matrix Market files) to `.bin` |
| `build/osm2bin` | car road graph of an OpenStreetMap extract (`.osm.pbf`) to `.bin`; built by `make osm` |
| `build/ranks2order` | text file with the rank of every vertex (one per line) to a binary order |

Each tool documents its arguments at the top of its source file. `tools/parmetis_nd.c` (a timed ParMETIS nested
dissection) is not built by `make`; `scripts/run_parmetis.sh` builds it against a ParMETIS source tree.

### planarcutter

```
planarcutter <graph prefix> [options]
  -o FILE             write the order
  -contract 0|1       chain / tree contraction (default 1)
  -tunnel 0|1         tunneling BFS on pieces of weight >= 10k (default 1; 0: plain BFS everywhere)
  -refine 0|1         band max-flow refinement (default 1)
  -band-small H       refinement band of pieces of weight below 4M, in hops (default 20; 0..255)
  -band-big H         refinement band of pieces of weight at least 4M, in hops (default 40; 0..255)
  -wide-dirs D        number of directions tried on pieces of weight >= 10k, 1..8 (default 8)
  -wide-fractions F   slab fractions tried on those pieces, comma-separated (default 0.15,0.25,0.35)
  -if-fallback 0|1    1: use RoutingKit's inertial flow on a piece where every wall fails (default 0: the piece
                      is cut by a single vertex and the search continues below it)
  -profile            per-stage timers
```

The *weight* of a piece is the number of input vertices it stands for (contracted trees and chains included).

The defaults are the configuration of the paper. Its ablations: *plain* = `-tunnel 0 -refine 0 -if-fallback 1`,
*lift* (tunneling only) = `-refine 0`, no contraction = `-contract 0`.

### planarcutter_eval

```
planarcutter_eval <graph prefix> [options] ORDER NAME [ORDER NAME ...]
  -ss-only            only the CCH structure: arcs, search spaces, elimination-tree heights
  -seq-only           structure, sequential customization and queries
  -par-only           structure and parallel customization
  -seq-build          build the CCH with RoutingKit's sequential constructor (default: the parallel construction)
  -cust-reps R        customization runs; the median is reported (default 5)
  -cust-threads T     threads of the parallel customization (default 112)
  -queries Q          number of random s-t queries (default 1000000)
```

`NAME` labels the order in the output lines (`[eval] NAME ...`). The search space is the average number of upward arcs
on the elimination-tree path of a vertex, once over 4000 random sources and once exactly over all vertices.

### Parallel CCH construction

Besides the order, this project parallelizes the step that follows it: `planarcutter::BuildCchInParallel`
(`src/cch/parallel_cch_build.h`) builds the CCH of a graph for a given order with OpenMP threads. It contracts the
vertices bottom-up along the elimination tree, with one compare-and-swap per vertex and no rounds, and produces exactly
the members of RoutingKit's sequential constructor, so the result is customized and queried with the unchanged
RoutingKit code. `build/cch_build` measures it against the sequential constructor and, with `-check`, compares every
member of the two (usage at the top of `tools/cch_build.cc`); `planarcutter_eval` and `rank_query` build their CCHs with
it.

## Reproducing the experiments

The scripts in `scripts/` run the experiments of the paper and turn their logs into tables. They pin every run to cpus
with `numactl` and measure it with `/usr/bin/time`. All settings are in `scripts/env.sh` and can be overridden from the
environment:

| Variable | Default | Meaning |
|---|---|---|
| `GRAPH_DIR` | `data/` | the input graphs, `<graph>.bin` |
| `GRAPHS` | the 16 graphs of the paper | names of the graphs to run |
| `ORDER_DIR` | `results/orders/` | orders written by the scripts |
| `BASELINE_ORDER_DIR` | `$ORDER_DIR` | InertialFlowCutter orders: `<graph>.ifc.order`, `<graph>.if.order`, `<graph>.fc3.order` |
| `LOG_DIR` | `results/logs/` | logs |
| `THREADS` | the number of cores (112 on the paper's machine) | thread count of the main runs |
| `SCALE_THREADS` | see below | thread counts of the scaling runs |
| `JEMALLOC` | `/usr/lib64/libjemalloc.so.2` | preloaded if the file exists |
| `DROP_CACHES_CMD` | empty | command that drops the page cache before timed runs (needs root); empty: not dropped |

**Machine.** The paper's machine has 4 sockets with 28 cores each and two hyperthreads per core (224 logical cpus).
`env.sh` reads the topology of the machine it runs on from sysfs (NUMA nodes, cores and hyperthreads, restricted to the
cpus the process may use), and `cpus()` pins a run with `t` threads to one hyperthread per core, filling the first NUMA
node first, then the second, and so on. The thread counts of the scaling runs (`SCALE_THREADS`) default to all
hyperthreads, half and a quarter of the cores, and 16, 8, 4, 2, 1 below the number of cores: `224 56 28 16 8 4 2 1` on
the paper's machine. The headings written by `make_tables.py` refer to the paper's machine.

**Graphs.** The scripts read the graphs from `GRAPH_DIR` (see [Graphs](#graphs)). The InertialFlowCutter console
additionally needs `<graph>.dist.gr` and `<graph>.co`.

**Scripts.** Every script first checks that the programs and graphs it needs are there, and stops with a list of what
is missing. Every script is resumable: a run whose log is complete is skipped. A run that fails is reported at once,
with the last line of its log; the script goes on and exits with status 1 at the end.

| Script | What it runs |
|---|---|
| `scripts/get_graphs.sh [GRAPH ...]` | downloads and converts the graphs (see [Graphs](#graphs)) |
| `scripts/run_experiments.sh [STAGES]` | the main experiments, stages A to I: ordering time (A), quality (B), ablations (C), no contraction (D), band widths (E), profile (F), CCH memory (G), root separators and figure (H), thread scaling (I) |
| `scripts/run_order_times.sh` | ordering time of `planarcutter` and its variants, one run each |
| `scripts/run_nd_baselines.sh` | METIS and KaHIP nested dissection on one core |
| `scripts/run_parmetis.sh` | ParMETIS nested dissection and the evaluation of its orders |
| `scripts/run_scaling_baselines.sh` | thread scaling of `planarcutter` and of the InertialFlowCutter console |
| `scripts/run_cch_build.sh` | CCH construction time, sequential and parallel |
| `scripts/baselines.py [RUN_DIR ...]` | collects the running times of the InertialFlowCutter console from its logs into `results/baselines/` |
| `scripts/make_tables.py` | writes `results/tables.md` from all logs |

A full run of `scripts/run_experiments.sh` takes many hours; start it inside `tmux` or with `nohup`.

**Baselines.** The competitors are not bundled and must be built separately. Only the scripts that use them need the
corresponding variables:

| Baseline | Needed by | Variables |
|---|---|---|
| [InertialFlowCutter](https://github.com/kit-algo/InertialFlowCutter) console (IFC, IF-CCH, FlowCutter-3) | `run_scaling_baselines.sh` | `IFC_CONSOLE` (the console binary), optional `CACHETMPDIR` |
| [METIS](https://github.com/KarypisLab/METIS) `ndmetis`, [KaHIP](https://github.com/KaHIP/KaHIP) `fast_node_ordering` | `run_nd_baselines.sh` | `METIS`, `KAHIP` (the executables; default: looked up on `PATH`) |
| [ParMETIS](https://github.com/KarypisLab/ParMETIS), MPI | `run_parmetis.sh` | `PARMETIS_SRC` (source tree), `METIS_PREFIX` (install prefix of METIS and GKlib), optional `MPI_HOME`, `PARMETIS_BUILD`, `PARMETIS_RANKS` |

Without `IFC_CONSOLE`, `run_scaling_baselines.sh` times only PlanarCutter; `run_nd_baselines.sh` skips METIS or KaHIP if
its program is missing. `run_nd_baselines.sh` and `run_parmetis.sh` write their orders to `ORDER_DIR`. The scripts do
not write the orders of the InertialFlowCutter console (their console runs only measure time). To evaluate those orders,
save the console's permutation with the commands shown in `run_scaling_baselines.sh`, convert it with
`build/ranks2order`, and store it as `$BASELINE_ORDER_DIR/<graph>.<method>.order` with method `ifc`, `if` or `fc3`.
Stages B, G and H of `run_experiments.sh` include every baseline order they find and skip the others.

## Repository layout

```
src/          the ordering algorithm (planarcutter); main.cc is the program
  util/         shared types and helpers, parameters (params.h), profiling
  graph/        input graph, planar embedding (crossings, core detection), chain / tree contraction
  separator/    one separator step: planarized piece, wall search (plain and tunneling BFS),
                band max-flow refinement, choice of the separator
  nd/           the nested-dissection recursion, direct orders of trees
  cch/          parallel construction of the CCH for a given order; used by the evaluation tools
tools/        planarcutter_eval and the other evaluation tools, the graph converters graph2bin and osm2bin,
              plot_graph_seps.py, parmetis_nd.c
scripts/      graph download, experiment drivers and table generation
third_party/  ParlayLib (patched) and RoutingKit (subset, small changes)
```

`build/`, `data/` and `results/` are generated or local and ignored by git.

## Third-party code

`third_party/` contains [ParlayLib](https://github.com/cmuparlay/parlaylib) (MIT license) and parts of
[RoutingKit](https://github.com/RoutingKit/RoutingKit) (BSD 2-clause license), each with its license file.
[third_party/README.md](third_party/README.md) lists the versions and the changes made to them.

## Code style

The C++ code follows the Google C++ Style Guide and is formatted with `clang-format` (`.clang-format`):
`clang-format -i src/*.cc src/*/*.cc src/*/*.h tools/*.cc tools/*.h`.

## License

PlanarCutter is released under the [MIT License](LICENSE). The code in `third_party/` keeps its own licenses (see
above).
