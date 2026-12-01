// parmetis_nd: ParMETIS_V3_NodeND with default options, timed (ParMETIS's own
// programs/pometis.c does not time the call).
//
//   mpirun -np P parmetis_nd GRAPH.graph
//
// GRAPH.graph is a METIS graph as written by build/bin2metis; it is read with
// ParMETIS's ParallelReadGraph, which gives every process a block of
// consecutive vertices. The order is written to GRAPH.graph.order.P, where
// line v holds the rank of vertex v (the input of build/ranks2order). Reading
// and writing the files are not timed.
//
// ParMETIS dissects floor(log2 P) levels in parallel; each of the resulting
// 2^floor(log2 P) leaves is then ordered sequentially by METIS.
//
// Built by scripts/run_parmetis.sh against a ParMETIS build tree: it needs
// ParMETIS's internal headers and programs/io.c.
#include <parmetisbin.h>

// Number of top-level separator sizes printed with the time.
#define NUM_SEPARATORS_PRINTED 7

int main(int argc, char* argv[]) {
  idx_t npes, mype, numflag = 0;
  idx_t options[3] = {0, 0, 0};  // options[0] = 0: default options
  idx_t *order, *sizes;
  graph_t graph;
  MPI_Comm comm;

  MPI_Init(&argc, &argv);
  MPI_Comm_dup(MPI_COMM_WORLD, &comm);
  gkMPI_Comm_size(comm, &npes);
  gkMPI_Comm_rank(comm, &mype);
  if (argc != 2) {
    if (mype == 0) {
      printf("usage: mpirun -np P %s GRAPH.graph\n", argv[0]);
    }
    MPI_Finalize();
    return 2;
  }

  ParallelReadGraph(&graph, argv[1], comm);
  order = ismalloc(graph.nvtxs, mype, "main: order");
  sizes = imalloc(2 * npes, "main: sizes");

  MPI_Barrier(comm);
  const double start = MPI_Wtime();
  ParMETIS_V3_NodeND(graph.vtxdist, graph.xadj, graph.adjncy, &numflag, options,
                     order, sizes, &comm);
  MPI_Barrier(comm);
  const double seconds = MPI_Wtime() - start;
  if (mype == 0) {
    printf("[parmetis] ordering %.3f s (%" PRIDX " ranks, n=%" PRIDX
           ", top separators:",
           seconds, npes, graph.vtxdist[npes]);
    // sizes[] lists the nparts leaves first, then the separators level by
    // level; the root separator is the last entry.
    const idx_t nparts = (idx_t)1 << log2Int(npes);
    for (idx_t i = 2 * nparts - 2;
         i >= nparts && i > 2 * nparts - 2 - NUM_SEPARATORS_PRINTED; i--) {
      printf(" %" PRIDX, sizes[i]);
    }
    printf(")\n");
    fflush(stdout);
  }

  WriteOVector(argv[1], graph.vtxdist, order, comm);

  gk_free((void**)&order, &sizes, &graph.vtxdist, &graph.xadj, &graph.adjncy,
          &graph.vwgt, &graph.adjwgt, LTERM);
  MPI_Comm_free(&comm);
  MPI_Finalize();
  return 0;
}
