/*
 * Dijkstra.hpp
 *
 *  Created on: Jul 23, 2013
 *      Author: Henning, Christian Staudt
 */

#ifndef NETWORKIT_DISTANCE_DIJKSTRA_HPP_
#define NETWORKIT_DISTANCE_DIJKSTRA_HPP_

#include <type_traits>

#include <tlx/container/d_ary_addressable_int_heap.hpp>

#include <networkit/Globals.hpp>
#include <networkit/auxiliary/VectorComparator.hpp>
#include <networkit/distance/SSSP.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace NetworKit {

/**
 * @ingroup distance
 * Dijkstra's SSSP algorithm.
 */
template <class GraphT>
class GenericDijkstra final : public SingleSourceShortestPaths<GraphT> {
public:
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    /**
     * Creates the GenericDijkstra class for @a G and the source node @a source.
     *
     * @param G The graph.
     * @param source The source node.
     * @param storePaths Paths are reconstructable and the number of paths is
     *        stored.
     * @param storeNodesSortedByDistance Store a vector of nodes ordered in
     *        increasing distance from the source. When @a target is set and
     *        reached, it is the last element of the vector.
     * @param target The target node.
     */
    GenericDijkstra(const GraphT &G, NodeT source, bool storePaths = true,
                    bool storeNodesSortedByDistance = false, NodeT target = NullNodeId<NodeT>);

    GenericDijkstra(const GenericDijkstra &other);
    GenericDijkstra &operator=(const GenericDijkstra &other);
    GenericDijkstra(GenericDijkstra &&other) noexcept;
    GenericDijkstra &operator=(GenericDijkstra &&other) noexcept;

    /**
     * Performs the Dijkstra SSSP algorithm on the graph given in the
     * constructor.
     *
     * @throws std::overflow_error If @c EdgeWeightT is an integral type and the
     *         distance of a node reaches or exceeds
     *         @c std::numeric_limits<EdgeWeightT>::max(). If the search stops at
     *         the target, only the distance of the target matters.
     */
    void run() override;

private:
    using HeapKeyT = std::make_unsigned_t<NodeT>;
    static constexpr NodeT nullNodeId = NullNodeId<NodeT>;

    void initPath(NodeT u, NodeT v);

    tlx::d_ary_addressable_int_heap<HeapKeyT, 2, Aux::LessInVector<EdgeWeightT>> heap;
};

using Dijkstra = GenericDijkstra<Graph>;

} /* namespace NetworKit */

#include <networkit/distance/DijkstraImpl.hpp>

#endif // NETWORKIT_DISTANCE_DIJKSTRA_HPP_
