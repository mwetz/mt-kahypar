/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Copyright (C) 2019 Lars Gottesbüren <lars.gottesbueren@kit.edu>
 * Copyright (C) 2019 Tobias Heuer <tobias.heuer@kit.edu>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include "mt-kahypar/partition/metrics.h"

#include <cmath>
#include <algorithm>

#include "mt-kahypar/definitions.h"
#include "mt-kahypar/partition/mapping/target_graph.h"
#include "mt-kahypar/utils/exception.h"

namespace mt_kahypar::metrics {

namespace {

template<typename PartitionedHypergraph, Objective objective>
struct ObjectiveFunction { };

template<typename PartitionedHypergraph>
struct ObjectiveFunction<PartitionedHypergraph, Objective::cut> {
  HyperedgeWeight operator()(const PartitionedHypergraph& phg, const HyperedgeID& he) const {
    return phg.connectivity(he) > 1 ? phg.edgeWeight(he) : 0;
  }
};

template<typename PartitionedHypergraph>
struct ObjectiveFunction<PartitionedHypergraph, Objective::km1> {
  HyperedgeWeight operator()(const PartitionedHypergraph& phg, const HyperedgeID& he) const {
    return std::max(phg.connectivity(he) - 1, 0) * phg.edgeWeight(he);
  }
};

template<typename PartitionedHypergraph>
struct ObjectiveFunction<PartitionedHypergraph, Objective::soed> {
  HyperedgeWeight operator()(const PartitionedHypergraph& phg, const HyperedgeID& he) const {
    const PartitionID connectivity = phg.connectivity(he);
    return connectivity > 1 ? connectivity * phg.edgeWeight(he) : 0;
  }
};

template<typename PartitionedHypergraph>
struct ObjectiveFunction<PartitionedHypergraph, Objective::steiner_tree> {
  HyperedgeWeight operator()(const PartitionedHypergraph& phg, const HyperedgeID& he) const {
    ASSERT(phg.hasTargetGraph());
    const TargetGraph* target_graph = phg.targetGraph();
    const HyperedgeWeight distance = target_graph->distance(phg.shallowCopyOfConnectivitySet(he));
    return distance * phg.edgeWeight(he);
  }
};

// >>> PIPSIPMPP
// Objective function for PIPS-IPM++ block-structured partitioning.
//
// Motivation: When partitioning the constraint matrix A of an LP/MIP for
// PIPS-IPM++, each block (partition) should ideally be self-contained or
// connect to at most 2 other blocks, forming a "linking" row structure.
//
// Per-hyperedge cost:
//   connectivity == 1  ->  0               (internal, free)
//   connectivity == 2  ->  w(e)            (2-link, preferred)
//   connectivity  > 2  ->  (1 + k) * w(e) (multi-link, strong penalty)
//
// The penalty multiplier k (number of blocks) is chosen so that moving a
// hyperedge from the penalised zone to the 2-link zone is always preferred
// over any sequence of single-connectivity reductions inside the penalty zone.
template<typename PartitionedHypergraph>
struct ObjectiveFunction<PartitionedHypergraph, Objective::pipsipmpp> {
  // k is stored at construction time so the functor is self-contained and
  // can be used in both sequential and parallel contexts without having to
  // thread the Context through the generic helpers.
  explicit ObjectiveFunction(PartitionID k) : penalty_multiplier(k) {}
  ObjectiveFunction() : penalty_multiplier(1) {}   // fallback; k set properly by quality()

  HyperedgeWeight operator()(const PartitionedHypergraph& phg, const HyperedgeID& he) const {
    const PartitionID connectivity = phg.connectivity(he);
    if (connectivity <= 1) {
      return 0;
    } else if (connectivity == 2) {
      return phg.edgeWeight(he);
    } else {
      // connectivity > 2: base cost + fixed penalty proportional to k
      return (1 + penalty_multiplier) * phg.edgeWeight(he);
    }
  }

  PartitionID penalty_multiplier;
};
// <<< PIPSIPMPP

template<Objective objective, typename PartitionedHypergraph>
HyperedgeWeight compute_objective_parallel(const PartitionedHypergraph& phg) {
  ObjectiveFunction<PartitionedHypergraph, objective> func;
  tbb::enumerable_thread_specific<HyperedgeWeight> obj(0);
  phg.doParallelForAllEdges([&](const HyperedgeID he) {
    obj.local() += func(phg, he);
  });
  return obj.combine(std::plus<>()) / (PartitionedHypergraph::is_graph ? 2 : 1);
}

// >>> PIPSIPMPP: parallel specialisation that passes k to the functor
template<typename PartitionedHypergraph>
HyperedgeWeight compute_objective_parallel_pipsipmpp(const PartitionedHypergraph& phg,
                                                      const PartitionID k) {
  ObjectiveFunction<PartitionedHypergraph, Objective::pipsipmpp> func(k);
  tbb::enumerable_thread_specific<HyperedgeWeight> obj(0);
  phg.doParallelForAllEdges([&](const HyperedgeID he) {
    obj.local() += func(phg, he);
  });
  return obj.combine(std::plus<>()) / (PartitionedHypergraph::is_graph ? 2 : 1);
}
// <<< PIPSIPMPP

template<Objective objective, typename PartitionedHypergraph>
HyperedgeWeight compute_objective_sequentially(const PartitionedHypergraph& phg) {
  ObjectiveFunction<PartitionedHypergraph, objective> func;
  HyperedgeWeight obj = 0;
  for (const HyperedgeID& he : phg.edges()) {
    obj += func(phg, he);
  }
  return obj / (PartitionedHypergraph::is_graph ? 2 : 1);
}

// >>> PIPSIPMPP: sequential specialisation that passes k to the functor
template<typename PartitionedHypergraph>
HyperedgeWeight compute_objective_sequentially_pipsipmpp(const PartitionedHypergraph& phg,
                                                          const PartitionID k) {
  ObjectiveFunction<PartitionedHypergraph, Objective::pipsipmpp> func(k);
  HyperedgeWeight obj = 0;
  for (const HyperedgeID& he : phg.edges()) {
    obj += func(phg, he);
  }
  return obj / (PartitionedHypergraph::is_graph ? 2 : 1);
}
// <<< PIPSIPMPP

template<Objective objective, typename PartitionedHypergraph>
HyperedgeWeight contribution(const PartitionedHypergraph& phg, const HyperedgeID he) {
  ObjectiveFunction<PartitionedHypergraph, objective> func;
  return func(phg, he);
}

}

template<typename PartitionedHypergraph>
HyperedgeWeight quality(const PartitionedHypergraph& hg,
                        const Context& context,
                        const bool parallel) {
  return quality(hg, context.partition.objective, parallel, context.partition.k);
}

template<typename PartitionedHypergraph>
HyperedgeWeight quality(const PartitionedHypergraph& hg,
                        const Objective objective,
                        const bool parallel,
                        const PartitionID k) {
  switch (objective) {
    case Objective::cut:
      return parallel ? compute_objective_parallel<Objective::cut>(hg) :
        compute_objective_sequentially<Objective::cut>(hg);
    case Objective::km1:
      return parallel ? compute_objective_parallel<Objective::km1>(hg) :
        compute_objective_sequentially<Objective::km1>(hg);
    case Objective::soed:
      return parallel ? compute_objective_parallel<Objective::soed>(hg) :
        compute_objective_sequentially<Objective::soed>(hg);
    case Objective::steiner_tree:
      return parallel ? compute_objective_parallel<Objective::steiner_tree>(hg) :
        compute_objective_sequentially<Objective::steiner_tree>(hg);
    // >>> PIPSIPMPP: dispatch to k-aware helpers
    case Objective::pipsipmpp:
      return parallel ? compute_objective_parallel_pipsipmpp(hg, k) :
        compute_objective_sequentially_pipsipmpp(hg, k);
    // <<< PIPSIPMPP
    default: throw InvalidParameterException("Unknown Objective");
  }
  return 0;
}

template<typename PartitionedHypergraph>
HyperedgeWeight contribution(const PartitionedHypergraph& hg,
                             const HyperedgeID he,
                             const Objective objective) {
  switch (objective) {
    case Objective::cut: return contribution<Objective::cut>(hg, he);
    case Objective::km1: return contribution<Objective::km1>(hg, he);
    case Objective::soed: return contribution<Objective::soed>(hg, he);
    case Objective::steiner_tree: return contribution<Objective::steiner_tree>(hg, he);
    // >>> PIPSIPMPP
    // NOTE: contribution() is used for per-hyperedge gain attribution in label
    // propagation.  The penalty multiplier k is not available here; we use 1 as
    // a conservative fallback so that the gain computation slightly
    // underestimates the penalty.  A full implementation should store k in the
    // gain cache and use it here.
    case Objective::pipsipmpp: return contribution<Objective::pipsipmpp>(hg, he);
    // <<< PIPSIPMPP
    default: throw InvalidParameterException("Unknown Objective");
  }
  return 0;
}

template<typename PartitionedHypergraph>
bool isBalanced(const PartitionedHypergraph& phg, const Context& context) {
  size_t num_empty_parts = 0;
  for (PartitionID i = 0; i < context.partition.k; ++i) {
    if (phg.partWeight(i) > context.partition.max_part_weights[i]) {
      return false;
    }
    if (phg.partWeight(i) == 0) {
      num_empty_parts++;
    }
  }
  return context.partition.preset_type == PresetType::large_k ||
    num_empty_parts <= phg.numRemovedHypernodes();
}

// >>> PIPSIPMPP: post-hoc equation-balance checker.
// Returns true when the number of hyperedges (equations) assigned to each
// block is within (1 + epsilon) * perfect_balance, where
// perfect_balance = total_edges / k.
// "Assigned" here means: a hyperedge is counted for a block if ANY of its
// pins lives in that block (i.e. the block participates in the equation).
// This is a reporting-only check; it does not affect partitioning decisions.
template<typename PartitionedHypergraph>
bool isEdgeBalanced(const PartitionedHypergraph& phg, const Context& context) {
  const PartitionID k = context.partition.k;
  const double epsilon = context.partition.epsilon;

  // Count how many hyperedges touch each block.
  std::vector<HyperedgeID> edge_count(k, 0);
  for (const HyperedgeID& he : phg.edges()) {
    for (PartitionID block = 0; block < k; ++block) {
      if (phg.pinCountInPart(he, block) > 0) {
        ++edge_count[block];
      }
    }
  }

  const double total_edges = static_cast<double>(phg.initialNumEdges());
  const double perfect_balance = total_edges / static_cast<double>(k);
  const double max_allowed    = (1.0 + epsilon) * perfect_balance;

  for (PartitionID i = 0; i < k; ++i) {
    if (static_cast<double>(edge_count[i]) > max_allowed) {
      return false;
    }
  }
  return true;
}
// <<< PIPSIPMPP

template<typename PartitionedHypergraph>
double imbalance(const PartitionedHypergraph& hypergraph, const Context& context) {
  ASSERT(context.partition.perfect_balance_part_weights.size() == (size_t)context.partition.k);

  double max_balance = (hypergraph.partWeight(0) /
                        static_cast<double>(context.partition.perfect_balance_part_weights[0]));

  for (PartitionID i = 1; i < context.partition.k; ++i) {
    const double balance_i =
            (hypergraph.partWeight(i) /
              static_cast<double>(context.partition.perfect_balance_part_weights[i]));
    max_balance = std::max(max_balance, balance_i);
  }

  return max_balance - 1.0;
}

template<typename PartitionedHypergraph>
double approximationFactorForProcessMapping(const PartitionedHypergraph& hypergraph, const Context& context) {
  if ( !PartitionedHypergraph::is_graph ) {
    tbb::enumerable_thread_specific<HyperedgeWeight> approx_factor(0);
    hypergraph.doParallelForAllEdges([&](const HyperedgeID& he) {
      const size_t connectivity = hypergraph.connectivity(he);
      approx_factor.local() += connectivity <= context.mapping.max_steiner_tree_size ? 1 : 2;
    });
    return static_cast<double>(approx_factor.combine(std::plus<>())) / hypergraph.initialNumEdges();
  } else {
    return 1.0;
  }
}

namespace {
#define OBJECTIVE_1(X) HyperedgeWeight quality(const X& hg, const Context& context, const bool parallel)
#define OBJECTIVE_2(X) HyperedgeWeight quality(const X& hg, const Objective objective, const bool parallel, const PartitionID k)
#define CONTRIBUTION(X) HyperedgeWeight contribution(const X& hg, const HyperedgeID he, const Objective objective)
#define IS_BALANCED(X) bool isBalanced(const X& phg, const Context& context)
// >>> PIPSIPMPP
#define IS_EDGE_BALANCED(X) bool isEdgeBalanced(const X& phg, const Context& context)
// <<< PIPSIPMPP
#define IMBALANCE(X) double imbalance(const X& hypergraph, const Context& context)
#define APPROX_FACTOR(X) double approximationFactorForProcessMapping(const X& hypergraph, const Context& context)
}

INSTANTIATE_FUNC_WITH_PARTITIONED_HG(OBJECTIVE_1)
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(OBJECTIVE_2)
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(CONTRIBUTION)
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(IS_BALANCED)
// >>> PIPSIPMPP
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(IS_EDGE_BALANCED)
// <<< PIPSIPMPP
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(IMBALANCE)
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(APPROX_FACTOR)

} // namespace mt_kahypar::metrics
