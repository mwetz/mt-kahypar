/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Stub implementation for the pipsipmpp rollback.
 * Currently delegates to the km1 rollback, which disables parallel rollback
 * (supports_parallel_rollback = false) and falls back to the sequential
 * alternative.  Replace with a proper pipsipmpp-aware implementation once the
 * FM refinement layer is developed.
 *
 * Design note for the full implementation:
 *
 *   The rollback algorithm must recompute gain values for the global move
 *   sequence.  For pipsipmpp, the key challenge is that the penalty transition
 *   (λ=2 → λ=3 and back) is non-linear: the gain of a move depends on whether
 *   earlier moves in the sequence have already changed λ for a given hyperedge.
 *   The two-pass per-hyperedge approach used by the km1 rollback can be adapted
 *   by tracking the number of blocks touched (0/1/2/>2) after each move rather
 *   than just the pin counts in source and target blocks.
 ******************************************************************************/

#pragma once

#include "mt-kahypar/partition/refinement/gains/km1/km1_rollback.h"

namespace mt_kahypar {

// TODO(pipsipmpp): Replace with a proper rollback implementation.
using PipsipmppRollback = Km1Rollback;

}  // namespace mt_kahypar
