/*  LeftRightPlanarityCheck.hpp
 *
 *  Created on: 03.01.2025
 *  Authors: Andreas Scharf (andreas.b.scharf@gmail.com)
 *
 */

#ifndef NETWORKIT_PLANARITY_LEFT_RIGHT_PLANARITY_CHECK_HPP_
#define NETWORKIT_PLANARITY_LEFT_RIGHT_PLANARITY_CHECK_HPP_

#include <limits>
#include <stack>
#include <utility>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

template <typename GraphT>
class GenericLeftRightPlanarityCheck final : public Algorithm {

public:
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    /**
     * Implements the left-right planarity test as described in
     * [citation](https://citeseerx.ist.psu.edu/document?repid=rep1&type=pdf&doi=7963e9feffe1c9362eb1a69010a5139d1da3661e).
     * This algorithm determines whether a graph is planar, i.e., whether it can be drawn on a plane
     * without any edges crossing. For an overview of planar graphs, refer to:
     * https://en.wikipedia.org/wiki/Planar_graph
     *
     * For a connected graph, the algorithm takes O(n + m log d) time and O(n + m) auxiliary
     * memory, where n is the upper node id bound, m the number of edges and d the maximum
     * degree. The only non-linear part is sorting the edges leaving each node of the DFS by
     * nesting depth. Each further connected component adds O(n + m) time for initializing the
     * working storage of its DFS.
     *
     * @param G The input graph to test for planarity. The graph should be undirected.
     * @throws std::runtime_error if graph is not an undirected graph
     */
    GenericLeftRightPlanarityCheck(const GraphT &G);

    void run() override;

    bool isPlanar() const {
        assureFinished();
        return isGraphPlanar;
    }

private:
    count upperEdgeIdBound;
    static constexpr count noneHeight{std::numeric_limits<count>::max()};

    struct Interval {
        edgeid low{nullEdgeId};
        edgeid high{nullEdgeId};

        Interval() = default;
        Interval(edgeid lowId, edgeid highId) : low(lowId), high(highId) {}

        bool isEmpty() const { return low == nullEdgeId && high == nullEdgeId; }

        friend bool operator==(const Interval &lhs, const Interval &rhs) {
            return lhs.low == rhs.low && lhs.high == rhs.high;
        }
    };

    struct ConflictPair {
        Interval left{};
        Interval right{};

        ConflictPair() = default;
        ConflictPair(const Interval &left, const Interval &right) : left(left), right(right) {}

        void swap() { std::swap(left, right); }

        friend bool operator==(const ConflictPair &lhs, const ConflictPair &rhs) {
            return lhs.left == rhs.left && lhs.right == rhs.right;
        }
    };

    const ConflictPair NoneConflictPair{Interval{}, Interval{}};

    const GraphT *graph;
    bool isGraphPlanar{false};

    void dfsOrientation(NodeT startNode);
    bool dfsTesting(NodeT startNode);

    bool applyConstraints(edgeid edgeId, edgeid parentEdgeId);
    void removeBackEdges(edgeid edgeId, NodeT parentNode);
    count numberOfAdjacentNodePairs() const;
    void buildDfsGraph();
    void sortAdjacencyListByNestingDepth();
    bool conflicting(const Interval &interval, edgeid edgeId);
    count getLowestLowPoint(const ConflictPair &conflictPair);

    // DFS / lowpoint state
    std::vector<count> heights; // per vertex
    std::vector<NodeT> roots;   // roots of DFS forest

    std::vector<count> lowestPoint;
    std::vector<count> secondLowestPoint;
    std::vector<edgeid> ref;
    std::vector<edgeid> lowestPointEdge;
    std::vector<count> nestingDepth;
    std::vector<ConflictPair> stackBottom;

    // Per-vertex parent edge + parent vertex in DFS tree
    std::vector<edgeid> parentEdgeIds; // parent edge for each vertex (nullEdgeId if root)
    std::vector<NodeT> parentNodes;    // parent vertex for each vertex (NullNodeId<NodeT> if root)

    // Per-vertex position in the adjacency list of the input graph where dfsOrientation resumes
    std::vector<index> nextNeighborToOrient;

    // For each *underlying* edge ID, remember the DFS orientation's head (v)
    std::vector<NodeT> edgeEndpoints; // edgeEndpoints[eid] = v in oriented DFS edge (u -> v)

    // Conflict stack
    std::stack<ConflictPair> stack;
    // Edges in the order dfsOrientation orients them, as (tail, edge id)
    std::vector<std::pair<NodeT, edgeid>> orientedEdges;

    // DFS graph with tree/back orientation in CSR format: the arcs leaving node u are
    // [arcBegin[u], arcBegin[u + 1]); arc a leads to arcHead[a] along input edge arcEdgeId[a].
    std::vector<index> arcBegin;
    std::vector<NodeT> arcHead;
    std::vector<edgeid> arcEdgeId;
};

using LeftRightPlanarityCheck = GenericLeftRightPlanarityCheck<Graph>;

} // namespace NetworKit

#include <networkit/planarity/LeftRightPlanarityCheckImpl.hpp>

#endif // NETWORKIT_PLANARITY_LEFT_RIGHT_PLANARITY_CHECK_HPP_
