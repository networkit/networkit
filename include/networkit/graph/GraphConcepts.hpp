/*  GraphConcepts.hpp
 *
 *  Created on: 05.07.2026
 *  Authors: Andreas Scharf (andreas.b.scharf@gmail.com)
 *
 */

#ifndef NETWORKIT_GRAPH_GRAPH_CONCEPTS_HPP_
#define NETWORKIT_GRAPH_GRAPH_CONCEPTS_HPP_

#include <concepts>
#include <cstdint>
#include <type_traits>

namespace NetworKit {

template <typename T>
concept GraphNode = std::integral<T>;

template <typename T>
concept GraphEdgeWeight = std::integral<T> || std::floating_point<T>;

/**
 * The type of sums of edge weights of type @a EdgeWeightT, such as path lengths: a 64-bit integer
 * for integral weights, so that sums do not overflow narrow weight types, and at least double for
 * floating-point weights.
 */
template <class EdgeWeightT>
using WeightSumT =
    std::conditional_t<std::is_floating_point_v<EdgeWeightT>,
                       std::common_type_t<EdgeWeightT, double>,
                       std::conditional_t<std::is_signed_v<EdgeWeightT>, int64_t, uint64_t>>;

} // namespace NetworKit

#endif // NETWORKIT_GRAPH_GRAPH_CONCEPTS_HPP_
