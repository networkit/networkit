
#ifndef NETWORKIT_GRAPH_DIJKSTRA_HPP_
#define NETWORKIT_GRAPH_DIJKSTRA_HPP_

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/graph/TraversalImpl.hpp>

#include <tlx/container/d_ary_addressable_int_heap.hpp>

namespace NetworKit {

namespace Traversal {

namespace Impl {
/**
 * Calls the given Dijkstra handle with distance parameter
 */
template <class F, class NodeT, class EdgeWeight>
auto callDijkstraHandle(F &f, NodeT u, EdgeWeight dist) -> decltype(f(u, dist)) {
    return f(u, dist);
}

/**
 * Calls the given Dijkstra handle without distance parameter
 */
template <class F, class NodeT, class EdgeWeight>
auto callDijkstraHandle(F &f, NodeT u, EdgeWeight) -> decltype(f(u)) {
    return f(u);
}
} // namespace Impl

/**
 * Iterate over nodes with Dijkstra starting from the nodes within the given range.
 * Duplicate source nodes are ignored.
 *
 * @param G The input graph.
 * @param first The beginning of the range of source nodes.
 * @param last The end of the range.
 * @param handle Takes a node and optionally its distance from the nodes in the range.
 * @throws std::runtime_error If a source node is not in the graph.
 */
template <class InputIt, typename Handle, class GraphT>
    requires Impl::TraversalHandle<Handle, typename GraphT::NodeT, typename GraphT::EdgeWeightT>
void DijkstraFrom(const GraphT &G, InputIt first, InputIt last, Handle handle) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    std::vector<EdgeWeightT> distance(G.upperNodeIdBound(),
                                      std::numeric_limits<EdgeWeightT>::max());
    const auto compareDistance = [&distance](std::size_t u, std::size_t v) noexcept -> bool {
        return distance[u] < distance[v];
    };

    tlx::d_ary_addressable_int_heap<std::size_t, 2, decltype(compareDistance)> heap{
        compareDistance};

    std::for_each(first, last, [&](const NodeT u) {
        if (!Impl::isValidNode(G, u))
            throw std::runtime_error("Error: source node not in the graph.");
        // During initialization, zero identifies an already inserted source.
        if (distance[u] == EdgeWeightT{0})
            return;
        distance[u] = EdgeWeightT{0};
        heap.push(Impl::nodeIndex(u));
    });

    while (!heap.empty()) {
        const auto u = static_cast<NodeT>(heap.extract_top());
        Impl::callDijkstraHandle(handle, u, distance[u]);
        G.forNeighborsOf(
            u, [&](NodeT /* source */, const NodeT v, const EdgeWeightT w, edgeid /*id*/) {
                if (distance[v] > distance[u] + w) {
                    distance[v] = distance[u] + w;
                    heap.update(Impl::nodeIndex(v));
                }
            });
    }
}

/**
 * Performs a Dijkstra traversal starting from the given source node.
 *
 * @param G The input graph.
 * @param u The source node.
 * @param lambda Takes a node and optionally its distance from the source node.
 * @throws std::runtime_error If the source node is not in the graph.
 */
template <typename Lambda, class GraphT>
    requires Impl::TraversalHandle<Lambda, typename GraphT::NodeT, typename GraphT::EdgeWeightT>
void DijkstraFrom(const GraphT &G, typename GraphT::NodeT u, Lambda lambda) {
    const auto sources = std::to_array({u});
    DijkstraFrom(G, sources.begin(), sources.end(), lambda);
}

/**
 * Iterate over the edges of a shortest-path tree with Dijkstra starting from the given source
 * node. An edge is passed when its target node is settled, so the targets come in order of
 * non-decreasing distance from the source. Distances are computed in a 64-bit integer type, or in
 * double for floating-point weights, so that they do not overflow narrow edge weight types.
 *
 * @param G The input graph. Its edge weights must not be negative.
 * @param source The source node.
 * @param handle Takes an edge as (u, v, weight, edge id), where u precedes v on a shortest path
 * from the source.
 * @throws std::runtime_error If the source node is not in the graph.
 */
template <typename L, class GraphT>
void DijkstraEdgesFrom(const GraphT &G, typename GraphT::NodeT source, L handle) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    if (!Impl::isValidNode(G, source))
        throw std::runtime_error("Error: source node not in the graph.");

    using DistanceT =
        std::conditional_t<std::is_floating_point_v<EdgeWeightT>,
                           std::common_type_t<EdgeWeightT, double>,
                           std::conditional_t<std::is_signed_v<EdgeWeightT>, int64_t, uint64_t>>;
    // The edge over which a node currently has its shortest distance.
    struct TreeEdge {
        NodeT parent;
        EdgeWeightT weight;
        edgeid id;
    };
    std::vector<DistanceT> distance(G.upperNodeIdBound(), std::numeric_limits<DistanceT>::max());
    std::vector<TreeEdge> treeEdge(G.upperNodeIdBound());
    const auto compareDistance = [&distance](std::size_t u, std::size_t v) noexcept -> bool {
        return distance[u] < distance[v];
    };

    tlx::d_ary_addressable_int_heap<std::size_t, 2, decltype(compareDistance)> heap{
        compareDistance};

    distance[source] = 0;
    heap.push(Impl::nodeIndex(source));

    while (!heap.empty()) {
        const auto u = static_cast<NodeT>(heap.extract_top());
        if (u != source) {
            const TreeEdge &edge = treeEdge[u];
            handle(edge.parent, u, edge.weight, edge.id);
        }
        G.forNeighborsOf(u, [&](NodeT /* source */, const NodeT v, const EdgeWeightT w, edgeid id) {
            const DistanceT newDistance = distance[u] + static_cast<DistanceT>(w);
            if (distance[v] > newDistance) {
                distance[v] = newDistance;
                treeEdge[v] = {u, w, id};
                heap.update(Impl::nodeIndex(v));
            }
        });
    }
}

} // namespace Traversal

} // namespace NetworKit

#endif // NETWORKIT_GRAPH_DIJKSTRA_HPP_
