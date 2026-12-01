// Chain and tree contraction.
//
// The nested dissection runs on the core graph. Pendant trees are removed, and
// every chain of degree-2 vertices between two core vertices becomes one edge
// that is drawn as a polyline, so that the crossings of its original segments
// survive. The removed vertices become weights of the core vertices.
//
// The final order lists the pendant trees first (children before parents, or
// centroid order for trees taller than g_params.tree_height), then the chain
// interiors (balanced path order per chain), then the core vertices in their
// nested-dissection order.
#ifndef PLANARCUTTER_SRC_GRAPH_CONTRACTION_H_
#define PLANARCUTTER_SRC_GRAPH_CONTRACTION_H_

#include "src/graph/graph.h"
#include "src/util/common.h"

namespace planarcutter {

// Returns the order of all vertices of g_graph. nd computes the order of the
// contracted graph, which replaces the full graph in the globals while nd
// runs. The arrays of input are released before nd is called (see
// ReleaseInput); on return g_graph is empty.
PodVector<unsigned> ContractedND(InputGraph& input,
                                 PodVector<unsigned> (*nd)(const InputGraph&));

// Frees the arrays of input, which nothing reads once the ordering has
// started; input.num_vertices stays. With keep_coords, lat and lon are kept
// for the inertial-flow fallback.
void ReleaseInput(InputGraph& input, bool keep_coords);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_GRAPH_CONTRACTION_H_
