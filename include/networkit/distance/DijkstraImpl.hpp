#ifndef NETWORKIT_DISTANCE_DIJKSTRA_IMPL_HPP_
#define NETWORKIT_DISTANCE_DIJKSTRA_IMPL_HPP_

#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <tlx/container/d_ary_addressable_int_heap.hpp>

#include <networkit/Globals.hpp>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/VectorComparator.hpp>
#include <networkit/distance/Dijkstra.hpp>

namespace NetworKit {

template <class GraphT>
GenericDijkstra<GraphT>::GenericDijkstra(const GraphT &G, NodeT source, bool storePaths,
                                         bool storeNodesSortedByDistance, NodeT target)
    : SingleSourceShortestPaths<GraphT>(G, source, storePaths, storeNodesSortedByDistance, target),
      heap(Aux::LessInVector<EdgeWeightT>{this->distances}) {}

template <class GraphT>
GenericDijkstra<GraphT>::GenericDijkstra(const GenericDijkstra &other)
    : SingleSourceShortestPaths<GraphT>(other),
      heap(Aux::LessInVector<EdgeWeightT>{this->distances}) {}

template <class GraphT>
GenericDijkstra<GraphT> &GenericDijkstra<GraphT>::operator=(const GenericDijkstra &other) {
    if (this != &other) {
        SingleSourceShortestPaths<GraphT>::operator=(other);
        heap.clear();
    }
    return *this;
}

template <class GraphT>
GenericDijkstra<GraphT>::GenericDijkstra(GenericDijkstra &&other) noexcept
    : SingleSourceShortestPaths<GraphT>(std::move(other)),
      heap(Aux::LessInVector<EdgeWeightT>{this->distances}) {}

template <class GraphT>
GenericDijkstra<GraphT> &GenericDijkstra<GraphT>::operator=(GenericDijkstra &&other) noexcept {
    if (this != &other) {
        SingleSourceShortestPaths<GraphT>::operator=(std::move(other));
        heap.clear();
    }
    return *this;
}

template <class GraphT>
void GenericDijkstra<GraphT>::initPath(NodeT u, NodeT v) {
    this->previous[v].assign(1, u);
    this->npaths[v] = this->npaths[u];
}

template <class GraphT>
void GenericDijkstra<GraphT>::run() {
    TRACE("initializing Dijkstra data structures");

    this->hasRun = false;

    constexpr EdgeWeightT infDist = std::numeric_limits<EdgeWeightT>::max();
    const std::size_t z = static_cast<std::size_t>(this->G->upperNodeIdBound());
    this->distances.assign(z, infDist);

    this->sumDist = 0.;
    this->reachedNodes = 1;

    if (this->storePaths) {
        this->previous.clear();
        this->previous.resize(z);
        this->npaths.assign(z, 0);
        this->npaths[this->source] = 1;
    }

    if (this->storeNodesSortedByDistance) {
        this->nodesSortedByDistance.clear();
        this->nodesSortedByDistance.reserve(z);
    }

    this->distances[this->source] = EdgeWeightT{0};
    heap.clear();
    heap.push(static_cast<HeapKeyT>(this->source));

    const bool breakWhenFound = (this->target != nullNodeId);
    bool targetFound = false;
    // Unreached nodes to which a path overflowed. A shorter path may still reach them.
    std::vector<NodeT> overflowedNodes;
    TRACE("traversing graph");
    do {
        TRACE("pq size: ", heap.size());
        const NodeT u = static_cast<NodeT>(heap.extract_top());
        if (this->distances[u] == infDist)
            break;
        this->sumDist += static_cast<double>(this->distances[u]);
        TRACE("current node in Dijkstra: ", u);
        TRACE("pq size: ", heap.size());
        if (this->storeNodesSortedByDistance)
            this->nodesSortedByDistance.push_back(u);
        if (breakWhenFound && this->target == u) {
            targetFound = true;
            break;
        }

        this->G->forNeighborsOf(u, [&](NodeT, NodeT v, EdgeWeightT w, edgeid) {
            if constexpr (std::is_integral_v<EdgeWeightT>) {
                // Such a path cannot improve the distance of v.
                if (w >= infDist - this->distances[u]) {
                    if (this->distances[v] == infDist) {
                        overflowedNodes.push_back(v);
                    }
                    return;
                }
            }
            const EdgeWeightT newDist = static_cast<EdgeWeightT>(this->distances[u] + w);
            if (this->distances[v] == infDist) {
                this->distances[v] = newDist;
                heap.push(static_cast<HeapKeyT>(v));
                ++this->reachedNodes;
                if (this->storePaths)
                    initPath(u, v);
            } else if (this->distances[v] > newDist) {
                if (this->storePaths)
                    initPath(u, v);
                this->distances[v] = newDist;
                heap.update(static_cast<HeapKeyT>(v));
            } else if (this->storePaths && this->distances[v] == newDist) {
                this->previous[v].push_back(u);
                this->npaths[v] += this->npaths[u];
            }
        });
    } while (!heap.empty());

    if (!targetFound && std::ranges::any_of(overflowedNodes, [&](NodeT v) -> bool {
            return this->distances[v] == infDist;
        })) {
        throw std::overflow_error("Dijkstra: distance overflows the edge weight type.");
    }

    this->hasRun = true;
}

} // namespace NetworKit

#endif // NETWORKIT_DISTANCE_DIJKSTRA_IMPL_HPP_
