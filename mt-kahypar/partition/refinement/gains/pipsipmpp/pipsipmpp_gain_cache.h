/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Stub implementation for the pipsipmpp gain cache.
 * Currently delegates to the km1 gain cache, which is a safe conservative
 * placeholder.  Replace with a proper pipsipmpp-aware implementation once the
 * FM refinement layer is developed.
 *
 * Design note for the full implementation:
 *
 *   The gain cache needs to track, for every node u in block V_i:
 *     p(u)      = penalty of removing u from V_i
 *                 (how much does the objective increase if u leaves V_i?)
 *     b(u, V_j) = benefit of adding u to block V_j
 *                 (how much does the objective decrease?)
 *
 *   For pipsipmpp, the critical transitions per hyperedge he are:
 *     λ: 1→2  (adding u to a new block)  cost delta = +w(e)
 *     λ: 2→3  (adding u to a third block) cost delta = +k*w(e)  [penalty kicks in]
 *     λ: 3→2  (u was the sole pin in its block) cost delta = -k*w(e)
 *     λ: 2→1  (u was the sole pin in the cut)   cost delta = -w(e)
 *
 *   The TYPE constant must be set to GainPolicy::pipsipmpp so that
 *   GainCachePtr::cast<>() works correctly.
 ******************************************************************************/

#pragma once

#include "mt-kahypar/partition/refinement/gains/km1/km1_gain_cache.h"
#include "mt-kahypar/partition/context_enum_classes.h"

namespace mt_kahypar {

// TODO(pipsipmpp): Replace with a proper gain cache implementation.
// The km1 gain cache is used as a structural placeholder so that the rest of
// the infrastructure compiles.  The TYPE override below ensures the
// GainCachePtr dispatch works correctly at runtime.
struct PipsipmppGainCache : public Km1GainCache {
  static constexpr GainPolicy TYPE = GainPolicy::pipsipmpp;

  explicit PipsipmppGainCache(const Context& context)
      : Km1GainCache(context) {}
};

struct DeltaPipsipmppGainCache : public DeltaKm1GainCache {
  // Inherits all delta-gain logic from km1 as a placeholder.
  using DeltaKm1GainCache::DeltaKm1GainCache;
};

}  // namespace mt_kahypar
