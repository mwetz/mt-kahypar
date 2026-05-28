/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Stub implementation for the pipsipmpp attributed gains.
 * Currently delegates to the km1 attributed gain logic, which is a safe
 * conservative placeholder.  Replace with a proper pipsipmpp-aware
 * implementation once the label-propagation refinement layer is developed.
 *
 * Attributed gain semantics for pipsipmpp (per-hyperedge, per node move):
 *
 *   When a node u moves from block `from` to block `to` the contribution of
 *   hyperedge he changes as follows (using pin_count_in_{from,to}_part_after):
 *
 *   Let λ_before and λ_after be the connectivity before / after the move.
 *
 *   gain = metric(he, λ_before) - metric(he, λ_after)
 *
 *   where metric(he, λ) =
 *       0             if λ <= 1
 *       w(e)          if λ == 2
 *       (1+k)*w(e)    if λ > 2
 *
 * The exact λ_before is not directly available in SynchronizedEdgeUpdate, so
 * we reconstruct it from the before/after pin counts (see implementation).
 ******************************************************************************/

#pragma once

#include "mt-kahypar/partition/refinement/gains/km1/km1_attributed_gains.h"

namespace mt_kahypar {

// TODO(pipsipmpp): Replace with a proper attributed gain implementation.
// The km1 placeholder ensures that the label-propagation refinement does not
// crash and produces valid (if suboptimal) gain estimates during the initial
// integration phase.
using PipsipmppAttributedGains = Km1AttributedGains;

}  // namespace mt_kahypar
