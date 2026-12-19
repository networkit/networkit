/*
 * SpanningForestImpl.hpp
 *
 *  Created on: 11.09.2026
 *      Author: Andreas Scharf (andreas.b.scharf@gmail.com)
 */

#ifndef NETWORKIT_GRAPH_SPANNING_FOREST_IMPL_HPP_
#define NETWORKIT_GRAPH_SPANNING_FOREST_IMPL_HPP_

#include <cassert>
#include <type_traits>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/graph/BFS.hpp>

namespace NetworKit {

template <typename GraphT>
GraphT GenericSpanningForest<GraphT>::copyNodes(const GraphT &G) {
    // Temporary duplicate of GraphTools::copyNodes until it supports generic graph types.
    GraphT copy(static_cast<count>(G.upperNodeIdBound()), G.isWeighted(), G.isDirected());
    for (NodeT u = 0; u < G.upperNodeIdBound(); ++u) {
        if (!G.hasNode(u)) {
            copy.removeNode(u);
        }
    }
    return copy;
}

template <typename GraphT>
void GenericSpanningForest<GraphT>::run() {
    forest = copyNodes(*G);
    std::vector<Visit> visited(static_cast<index>(G->upperNodeIdBound()), Visit::Unvisited);

    const auto nodeIndex = [](NodeT u) {
        if constexpr (std::is_signed_v<NodeT>) {
            assert(u >= 0);
        }
        return static_cast<index>(u);
    };

    G->forNodes([&](NodeT source) {
        if (visited[nodeIndex(source)] == Visit::Visited) {
            return;
        }

        visited[nodeIndex(source)] = Visit::Visited;
        Traversal::BFSEdgesFrom(*G, source, [&](NodeT u, NodeT v, EdgeWeightT weight, edgeid) {
            assert(visited[nodeIndex(v)] == Visit::Unvisited);
            visited[nodeIndex(v)] = Visit::Visited;
            forest.addEdge(u, v, weight);
        });
    });

    hasRun = true;
    INFO("tree edges in SpanningForest: ", forest.numberOfEdges());
}

} // namespace NetworKit

#endif // NETWORKIT_GRAPH_SPANNING_FOREST_IMPL_HPP_
