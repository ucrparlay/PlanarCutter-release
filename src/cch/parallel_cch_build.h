// Parallel construction of a customizable contraction hierarchy (CCH) for a
// given vertex order.
#ifndef PLANARCUTTER_SRC_CCH_PARALLEL_CCH_BUILD_H_
#define PLANARCUTTER_SRC_CCH_PARALLEL_CCH_BUILD_H_

#include <routingkit/customizable_contraction_hierarchy.h>

#include <functional>
#include <string>
#include <vector>

namespace planarcutter {

// Builds the CCH of the graph with the arcs (tail[i], head[i]) for `order`
// (order[r] is the node of rank r), like the constructor of
// RoutingKit::CustomizableContractionHierarchy with the same arguments: every
// member of the result is identical to the constructor's, so it is customized
// and queried as usual.
//
// Runs on `thread_count` OpenMP threads (0: OpenMP's default); compiled
// without OpenMP, on one thread. `log_message` receives progress messages
// like the constructor's. With `filter_always_inf_arcs`, falls back to the
// sequential constructor.
RoutingKit::CustomizableContractionHierarchy BuildCchInParallel(
    const std::vector<unsigned>& order, const std::vector<unsigned>& tail,
    const std::vector<unsigned>& head,
    std::function<void(const std::string&)> log_message =
        [](const std::string&) {},
    bool filter_always_inf_arcs = false, unsigned thread_count = 0);

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_CCH_PARALLEL_CCH_BUILD_H_
