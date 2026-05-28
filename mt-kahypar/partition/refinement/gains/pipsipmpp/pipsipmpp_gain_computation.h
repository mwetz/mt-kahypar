/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Stub implementation for the pipsipmpp gain computation.
 * Currently delegates to the km1 gain computation, which is a safe
 * conservative placeholder.  Replace with a proper pipsipmpp-aware
 * implementation once the label-propagation refinement layer is developed.
 *
 * Design note for the full implementation:
 *
 *   precomputeGains() should iterate over incident hyperedges of node u and
 *   classify each as:
 *     - internal (λ=1): no contribution
 *     - 2-link   (λ=2): moving u out may increase λ to 3+, gaining a penalty
 *     - multi-link (λ>2): moving u into the right block may reduce λ to 2,
 *                         saving (1+k-1)*w(e) = k*w(e)
 *
 *   The benefit/penalty decomposition should reflect these transitions so that
 *   the FM algorithm can correctly rank moves.
 ******************************************************************************/

#pragma once

#include "mt-kahypar/partition/refinement/gains/km1/km1_gain_computation.h"

namespace mt_kahypar {

// TODO(pipsipmpp): Replace with a proper gain computation implementation.
using PipsipmppGainComputation = Km1GainComputation;

}  // namespace mt_kahypar
