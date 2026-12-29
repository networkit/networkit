/*  Dinic.hpp
 *
 *	Created on: 20.06.2025
 *  Authors: Andreas Scharf (andreas.b.scharf@gmail.com)
 *
 */

#ifndef NETWORKIT_FLOW_DINIC_HPP_
#define NETWORKIT_FLOW_DINIC_HPP_

#include <cstdint>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {
/**
 * @class Dinic
 * @brief Computes maximum flow in a directed, weighted graph using Dinic's algorithm.
 *
 * This class implements the blocking flow approach of Dinic's algorithm to
 * compute the maximum flow from a given source to a target node.
 *
 * Runs in O(n^2 m) time and needs O(n + m) additional space, where n is
 * G.upperNodeIdBound() and m is G.numberOfEdges().
 */
class Dinic final : public Algorithm {

public:
    /**
     * @brief Construct a Dinic flow solver.
     *
     * @param G     Reference to the input directed, weighted graph.
     * @param src     Source node identifier.
     * @param dst     Target node identifier.
     * @throws std::invalid_argument if the graph is not directed or not weighted, if src == dst,
     * or if src or dst is not a node of the graph.
     */
    Dinic(const Graph &G, node src, node dst);

    /**
     * @brief Execute the algorithm to compute maximum flow.
     *
     * Initializes the residual graph, then repeatedly performs BFS to build level
     * graphs and DFS to find blocking flows until no augmenting path remains.
     *
     * @throws std::invalid_argument if a capacity is negative, infinite or NaN.
     */
    void run() override;

    /**
     * @brief Retrieve the maximum flow value.
     *
     * @return The computed maximum flow from source to target.
     * @throws std::runtime_error if called before run().
     */
    edgeweight getMaxFlow() const;

private:
    void initializeResidualNetwork();
    bool canReachTargetInLevelGraph();
    edgeweight computeBlockingFlow();
    // Pushes the bottleneck capacity along path, truncates path before its first saturated arc and
    // returns the bottleneck.
    edgeweight augment(std::vector<index> &path);
    const Graph *graph;
    node source;
    node target;
    edgeweight maxFlow{};

    // Residual network in CSR format. Each edge (u, v) of the input graph contributes the arc
    // u -> v with its capacity and the arc v -> u with capacity 0; arc a and reverseArc[a] are the
    // two arcs of the same edge. The arcs leaving u are arcBegin[u], ..., arcBegin[u + 1] - 1.
    std::vector<index> arcBegin;
    std::vector<node> arcHead;
    std::vector<index> reverseArc;
    std::vector<edgeweight> residualCapacity;
    // Distance of each node from the source in the current level graph, or -1 if not reached.
    std::vector<int64_t> level;
    // The next arc to try leaving each node, while computing a blocking flow.
    std::vector<index> nextArc;
    // An arc whose residual capacity falls to this fraction of the capacity of its edge or below
    // is saturated.
    static constexpr double RELATIVE_TOLERANCE = 1e-12;
};
} // namespace NetworKit
#endif // NETWORKIT_FLOW_DINIC_HPP_
