// Tunneling walls, used for the large pieces.
//
// A plain wall must pay a vertex at every place where it crosses an edge of
// the piece. Where two edges cross each other (a bridge or a tunnel in a road
// network) that is often wasteful, so the tunneling BFS may instead pass under
// an edge that takes part in a crossing (a "lifted" edge). A passage costs one
// BFS level, the same as a vertex, because an edge that the wall passes an odd
// number of times has its ends on opposite sides and one of them has to join
// the separator afterwards (the parity repair).
#ifndef PLANARCUTTER_SRC_SEPARATOR_TUNNELING_H_
#define PLANARCUTTER_SRC_SEPARATOR_TUNNELING_H_

#include <vector>

#include "src/separator/candidates.h"
#include "src/separator/piece.h"
#include "src/util/common.h"

namespace planarcutter {

// Computes the tunneling walls of `piece` and returns the valid ones. Job i is
// the candidate with direction job_dir[i] and slab fraction job_alpha[i];
// orders[d] is the projection order of direction d. Only the most promising
// walls are validated (at most g_params.tunnel_validate_top), and a wall whose
// smaller side is below g_params.tunnel_min_balance is rejected. `seq_path`
// selects the profile counters of the sequential path and keeps the setup of
// small slabs on one thread.
std::vector<Candidate> TunnelCandidates(
    const PlanarPiece& piece, const std::vector<int>& job_dir,
    const std::vector<double>& job_alpha,
    const std::vector<ProjectionOrder>& orders, bool allow_all, bool seq_path);

// Statistics: pieces that got tunneling walls (they get no plain walls), and
// those of them that ended up with a valid separator.
extern StatCounter g_tunnel_pieces, g_tunnel_pieces_solved;

// Statistics: walls that needed a parity repair, and components of their odd
// edges that were not bipartite and were covered greedily.
extern StatCounter g_repair_walls, g_repair_non_bipartite;

// With -profile: time spent building the lifted graph and the job terminals,
// in microseconds.
extern StatCounter g_tunnel_graph_us, g_tunnel_terminal_us;

}  // namespace planarcutter

#endif  // PLANARCUTTER_SRC_SEPARATOR_TUNNELING_H_
