#ifndef NETWORKIT_GRAPH_SHORTEST_PATH_TREE_HPP_
#define NETWORKIT_GRAPH_SHORTEST_PATH_TREE_HPP_

#include <networkit/graph/BFS.hpp>
#include <networkit/graph/Dijkstra.hpp>

namespace NetworKit::Traversal {

/**
 * Iterate over the edges of a shortest-path tree starting from the given source node: with
 * breadth-first search if the graph is unweighted, where every edge has length one, and with
 * Dijkstra otherwise. In both cases the targets of the edges come in order of non-decreasing
 * distance from the source.
 *
 * @param G The input graph. Its edge weights must not be negative.
 * @param source The source node.
 * @param handle Takes an edge as (u, v, weight, edge id), where u precedes v on a shortest path
 * from the source.
 * @throws std::runtime_error If the source node is not in the graph.
 */
template <typename L, class GraphT>
void ShortestPathTreeFrom(const GraphT &G, typename GraphT::NodeT source, L handle) {
    if (G.isWeighted()) {
        DijkstraEdgesFrom(G, source, handle);
    } else {
        BFSEdgesFrom(G, source, handle);
    }
}

} // namespace NetworKit::Traversal

#endif // NETWORKIT_GRAPH_SHORTEST_PATH_TREE_HPP_
