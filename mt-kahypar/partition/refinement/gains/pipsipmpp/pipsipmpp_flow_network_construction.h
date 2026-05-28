/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Stub implementation for the pipsipmpp flow network construction.
 * Currently delegates to the km1 flow network construction as a safe
 * placeholder.  Replace with a proper pipsipmpp-aware implementation once the
 * flow-based refinement layer is developed.
 *
 * Design note for the full implementation:
 *
 *   capacity(phg, he, block_0, block_1):
 *     The capacity should reflect the reduction in objective value achievable
 *     by the min-cut separating block_0 and block_1.
 *
 *     For a hyperedge he that currently spans exactly {block_0, block_1} (λ=2):
 *       capacity = w(he)   [removing it from the cut saves w(he)]
 *
 *     For a hyperedge he that spans block_0, block_1, and additional blocks
 *     (λ>2, penalty active):
 *       capacity = (1+k)*w(he)   [moving all pins of block_0 or block_1 into
 *                                  the other saves the full penalised cost]
 *       In practice, we can use w(he) as a lower bound since the flow network
 *       only models the local bipartition.
 *
 *   dropHyperedge(phg, he, block_0, block_1):
 *     Drop hyperedges that are internal to blocks other than block_0/block_1
 *     and are not in the cut between them — the flow algorithm cannot improve
 *     their objective contribution.
 ******************************************************************************/

#pragma once

#include "mt-kahypar/partition/refinement/gains/km1/km1_flow_network_construction.h"

namespace mt_kahypar {

// TODO(pipsipmpp): Replace with a proper flow network construction policy.
using PipsipmppFlowNetworkConstruction = Km1FlowNetworkConstruction;

}  // namespace mt_kahypar
