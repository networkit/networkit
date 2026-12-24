/*  LeftRightPlanarityCheckImpl.hpp
 *
 *  Created on: 03.01.2025
 *  Authors: Andreas Scharf (andreas.b.scharf@gmail.com)
 *
 */

#ifndef NETWORKIT_PLANARITY_LEFT_RIGHT_PLANARITY_CHECK_IMPL_HPP_
#define NETWORKIT_PLANARITY_LEFT_RIGHT_PLANARITY_CHECK_IMPL_HPP_

#include <algorithm>
#include <ranges>
#include <stdexcept>

namespace NetworKit {

template <typename GraphT>
GenericLeftRightPlanarityCheck<GraphT>::GenericLeftRightPlanarityCheck(const GraphT &G)
    : graph(&G) {
    if (G.isDirected()) {
        throw std::runtime_error("The graph is not an undirected graph.");
    }
    if (!G.hasEdgeIds()) {
        throw std::runtime_error("The graph has no edge IDs.");
    }
}

template <typename GraphT>
void GenericLeftRightPlanarityCheck<GraphT>::run() {
    // Euler criterion: a simple graph with n > 2 nodes and more than 3n - 6 edges is non-planar.
    // Parallel edges and self-loops do not change planarity, so the criterion counts the pairs of
    // adjacent nodes; this is needed only if the number of edges exceeds the bound.
    const count numberOfNodes = graph->numberOfNodes();
    if (numberOfNodes > 2 && graph->numberOfEdges() > 3 * numberOfNodes - 6
        && numberOfAdjacentNodePairs() > 3 * numberOfNodes - 6) {
        hasRun = true;
        isGraphPlanar = false;
        return;
    }

    // Initialize all state here, so that a second call of run() starts from scratch.
    // The per-edge arrays are indexed by edge id, which can exceed numberOfEdges() - 1 after
    // edges were removed.
    const count upperEdgeIdBound = graph->upperEdgeIdBound();
    nestingDepth.assign(upperEdgeIdBound, none);
    lowestPointEdge.assign(upperEdgeIdBound, nullEdgeId);
    secondLowestPoint.assign(upperEdgeIdBound, none);
    ref.assign(upperEdgeIdBound, nullEdgeId);
    stackBottom.assign(upperEdgeIdBound, {});
    lowestPoint.assign(upperEdgeIdBound, none);

    heights.assign(graph->upperNodeIdBound(), noneHeight);
    parentEdgeIds.assign(graph->upperNodeIdBound(), nullEdgeId);
    parentNodes.assign(graph->upperNodeIdBound(), NullNodeId<NodeT>);
    edgeEndpoints.assign(upperEdgeIdBound, NullNodeId<NodeT>);
    nextNeighborToOrient.assign(graph->upperNodeIdBound(), 0);
    orientedEdges.clear();
    roots.clear();
    stack = {};

    // DFS orientation
    graph->forNodes([&](NodeT currentNode) {
        if (heights[currentNode] == noneHeight) {
            heights[currentNode] = 0;
            roots.push_back(currentNode);
            this->dfsOrientation(currentNode);
        }
    });

    buildDfsGraph();

    // Sort DFS adjacency by nesting depth
    sortAdjacencyListByNestingDepth();

    // Planarity testing DFS
    isGraphPlanar =
        std::ranges::all_of(roots, [this](NodeT rootNode) { return dfsTesting(rootNode); });

    hasRun = true;
}

template <typename GraphT>
count GenericLeftRightPlanarityCheck<GraphT>::numberOfAdjacentNodePairs() const {
    // lastSmallerNeighbor[v] is the last node u < v whose adjacency list listed v.
    std::vector<NodeT> lastSmallerNeighbor(graph->upperNodeIdBound(), NullNodeId<NodeT>);
    count pairs{0};
    graph->forNodes([&](NodeT u) {
        const count degree = graph->degree(u);
        for (index i = 0; i < degree; ++i) {
            const NodeT v = graph->getIthNeighbor(u, i);
            if (u < v && lastSmallerNeighbor[v] != u) {
                lastSmallerNeighbor[v] = u;
                ++pairs;
            }
        }
    });
    return pairs;
}

template <typename GraphT>
void GenericLeftRightPlanarityCheck<GraphT>::buildDfsGraph() {
    // Counting sort of the oriented edges by tail. It is stable, so the arcs of a node keep the
    // order in which dfsOrientation oriented them.
    const count upperNodeIdBound = graph->upperNodeIdBound();
    arcBegin.assign(upperNodeIdBound + 1, 0);
    for (const auto &[tail, edgeId] : orientedEdges) {
        ++arcBegin[static_cast<index>(tail) + 1];
    }
    for (index u = 0; u < upperNodeIdBound; ++u) {
        arcBegin[u + 1] += arcBegin[u];
    }

    arcEdgeId.resize(orientedEdges.size());
    std::vector<index> nextArc(arcBegin.begin(), arcBegin.end() - 1);
    for (const auto &[tail, edgeId] : orientedEdges) {
        arcEdgeId[nextArc[static_cast<index>(tail)]++] = edgeId;
    }
    // The CSR arrays hold the oriented edges from now on.
    std::vector<std::pair<NodeT, edgeid>>().swap(orientedEdges);
}

template <typename GraphT>
void GenericLeftRightPlanarityCheck<GraphT>::sortAdjacencyListByNestingDepth() {
    const count upperNodeIdBound = graph->upperNodeIdBound();
    for (index u = 0; u < upperNodeIdBound; ++u) {
        std::ranges::sort(
            arcEdgeId.begin() + static_cast<std::ptrdiff_t>(arcBegin[u]),
            arcEdgeId.begin() + static_cast<std::ptrdiff_t>(arcBegin[u + 1]),
            [&](edgeid e1, edgeid e2) { return nestingDepth[e1] < nestingDepth[e2]; });
    }

    arcHead.resize(arcEdgeId.size());
    for (index a = 0; a < arcEdgeId.size(); ++a) {
        arcHead[a] = edgeEndpoints[arcEdgeId[a]];
    }
}

template <typename GraphT>
bool GenericLeftRightPlanarityCheck<GraphT>::conflicting(const Interval &interval, edgeid edgeId) {
    if (interval.isEmpty()) {
        return false;
    }
    auto iteratorHigh = lowestPoint[interval.high];
    auto iteratorEdge = lowestPoint[edgeId];

    return !interval.isEmpty() && iteratorHigh != none && iteratorEdge != none
           && iteratorHigh > iteratorEdge;
}

template <typename GraphT>
bool GenericLeftRightPlanarityCheck<GraphT>::applyConstraints(const edgeid edgeId,
                                                              const edgeid parentEdgeId) {
    ConflictPair tmpConflictPair{};

    // First phase: pop until stackBottom[edgeId], merging intervals on the right side.
    do {
        ConflictPair currentConflictPair = stack.top();
        stack.pop();

        if (!currentConflictPair.left.isEmpty()) {
            currentConflictPair.swap();
        }
        if (!currentConflictPair.left.isEmpty()) {
            return false;
        }

        auto rightLowIterator = lowestPoint[currentConflictPair.right.low];
        auto parentEdgeIterator = lowestPoint[parentEdgeId];

        if (rightLowIterator != none && parentEdgeIterator != none
            && rightLowIterator > parentEdgeIterator) {

            if (tmpConflictPair.right.isEmpty()) {
                tmpConflictPair.right = currentConflictPair.right;
            } else {
                ref[tmpConflictPair.right.low] = currentConflictPair.right.high;
            }

            tmpConflictPair.right.low = currentConflictPair.right.low;
        } else {
            ref[currentConflictPair.right.low] = lowestPointEdge[parentEdgeId];
        }
    } while (!stack.empty() && (stack.top() != stackBottom[edgeId]));

    // Second phase: pop while there are conflicts with edgeId, merging left/right intervals.
    while (!stack.empty()
           && (conflicting(stack.top().left, edgeId) || conflicting(stack.top().right, edgeId))) {

        auto currentConflictPair = stack.top();
        stack.pop();

        if (conflicting(currentConflictPair.right, edgeId)) {
            currentConflictPair.swap();
        }
        if (conflicting(currentConflictPair.right, edgeId)) {
            // Still conflicting after swap -> non-planar
            return false;
        }

        if (tmpConflictPair.right.low != nullEdgeId) {
            ref[tmpConflictPair.right.low] = currentConflictPair.right.high;
        }

        // Only the low end moves; the high end of the merged interval stays.
        if (currentConflictPair.right.low != nullEdgeId) {
            tmpConflictPair.right.low = currentConflictPair.right.low;
        }

        if (tmpConflictPair.left.isEmpty()) {
            tmpConflictPair.left = currentConflictPair.left;
        } else {
            ref[tmpConflictPair.left.low] = currentConflictPair.left.high;
        }
        tmpConflictPair.left.low = currentConflictPair.left.low;
    }

    if (!tmpConflictPair.left.isEmpty() || !tmpConflictPair.right.isEmpty()) {
        stack.push(tmpConflictPair);
    }

    return true;
}

template <typename GraphT>
count GenericLeftRightPlanarityCheck<GraphT>::getLowestLowPoint(const ConflictPair &conflictPair) {
    if (conflictPair.left.isEmpty()) {
        return lowestPoint[conflictPair.right.low];
    }
    if (conflictPair.right.isEmpty()) {
        return lowestPoint[conflictPair.left.low];
    }
    return std::min(lowestPoint[conflictPair.right.low], lowestPoint[conflictPair.left.low]);
}

template <typename GraphT>
void GenericLeftRightPlanarityCheck<GraphT>::removeBackEdges(const edgeid edgeId,
                                                             const NodeT parentNode) {
    while (!stack.empty() && getLowestLowPoint(stack.top()) == heights[parentNode]) {
        stack.pop();
    }

    if (!stack.empty()) {
        auto conflictPair = stack.top();
        stack.pop();

        // Reduce left interval
        while (conflictPair.left.high != nullEdgeId
               && edgeEndpoints[conflictPair.left.high] == parentNode) {
            auto tmpEdgeId = ref[conflictPair.left.high];
            conflictPair.left.high = (tmpEdgeId != nullEdgeId) ? tmpEdgeId : nullEdgeId;
        }
        if (conflictPair.left.high == nullEdgeId && conflictPair.left.low != nullEdgeId) {
            ref[conflictPair.left.low] = conflictPair.right.low;
            conflictPair.left.low = nullEdgeId;
        }

        // Reduce right interval
        while (conflictPair.right.high != nullEdgeId
               && edgeEndpoints[conflictPair.right.high] == parentNode) {
            auto tmpEdgeId = ref[conflictPair.right.high];
            conflictPair.right.high = (tmpEdgeId != nullEdgeId) ? tmpEdgeId : nullEdgeId;
        }
        if (conflictPair.right.high == nullEdgeId && conflictPair.right.low != nullEdgeId) {
            ref[conflictPair.right.low] = conflictPair.left.low;
            conflictPair.right.low = nullEdgeId;
        }

        stack.push(conflictPair);
    }

    if (!stack.empty() && lowestPoint[edgeId] < heights[parentNode]) {
        const edgeid highestReturnEdgeLeft = stack.top().left.high;
        const edgeid highestReturnEdgeRight = stack.top().right.high;

        if (highestReturnEdgeLeft != nullEdgeId
            && (highestReturnEdgeRight == nullEdgeId
                || lowestPoint[highestReturnEdgeLeft] > lowestPoint[highestReturnEdgeRight])) {
            ref[edgeId] = highestReturnEdgeLeft;
        } else {
            ref[edgeId] = highestReturnEdgeRight;
        }
    }
}

template <typename GraphT>
bool GenericLeftRightPlanarityCheck<GraphT>::dfsTesting(NodeT startNode) {
    std::stack<NodeT> dfsStack;
    dfsStack.push(startNode);

    // Per-vertex number of processed arcs in the DFS graph
    std::vector<index> processedArcs(arcBegin.size() - 1, 0);
    std::vector<edgeid> preprocessedEdges(graph->upperEdgeIdBound(), nullEdgeId);

    auto processNeighborEdges = [&](NodeT currentNode, bool &callRemoveBackEdges) -> bool {
        const index firstArc = arcBegin[static_cast<index>(currentNode)];
        const count numberOfArcs = arcBegin[static_cast<index>(currentNode) + 1] - firstArc;
        for (index &i = processedArcs[static_cast<index>(currentNode)]; i < numberOfArcs; ++i) {
            const NodeT neighbor = arcHead[firstArc + i];
            const edgeid currentEdgeId = arcEdgeId[firstArc + i];
            if (preprocessedEdges[currentEdgeId] == nullEdgeId) {
                stackBottom[currentEdgeId] = stack.empty() ? NoneConflictPair : stack.top();

                if (currentEdgeId == parentEdgeIds[neighbor]) {
                    // Tree edge: go deeper
                    dfsStack.push(currentNode);
                    dfsStack.push(neighbor);
                    preprocessedEdges[currentEdgeId] = currentEdgeId;
                    callRemoveBackEdges = false;
                    return true; // more work later
                }

                lowestPointEdge[currentEdgeId] = currentEdgeId;
                stack.emplace(Interval{}, Interval(currentEdgeId, currentEdgeId));
            }

            auto currentEdgeIterator = lowestPoint[currentEdgeId];
            if (currentEdgeIterator != none && currentEdgeIterator < heights[currentNode]) {

                if (i == 0) {
                    // First neighbor: propagate lowestPointEdge to parent edge
                    lowestPointEdge[parentEdgeIds[currentNode]] = lowestPointEdge[currentEdgeId];
                } else if (!applyConstraints(currentEdgeId, parentEdgeIds[currentNode])) {
                    return false;
                }
            }
        }

        return true;
    };

    // Main DFS loop
    do {
        const NodeT currentNode = dfsStack.top();
        dfsStack.pop();

        const edgeid parentEid = parentEdgeIds[currentNode];
        bool callRemoveBackEdges{true};

        if (!processNeighborEdges(currentNode, callRemoveBackEdges)) {
            return false;
        }

        if (callRemoveBackEdges && parentEid != nullEdgeId) {
            removeBackEdges(parentEid, parentNodes[currentNode]);
        }

    } while (!dfsStack.empty());

    return true;
}

template <typename GraphT>
void GenericLeftRightPlanarityCheck<GraphT>::dfsOrientation(NodeT startNode) {
    std::stack<NodeT> dfsStack;
    dfsStack.push(startNode);

    std::vector<edgeid> preprocessedEdges(graph->upperEdgeIdBound(), nullEdgeId);
    do {
        const NodeT currentNode = dfsStack.top();
        dfsStack.pop();

        const edgeid parentEdgeId = parentEdgeIds[currentNode];

        // Resume the scan of the neighbors where it stopped. After a tree edge, the scan stops
        // without advancing, so that returning from the child processes the tree edge once more
        // (in post-order) before continuing with the next neighbor.
        const count degree = graph->degree(currentNode);
        for (index &i = nextNeighborToOrient[currentNode]; i < degree; ++i) {
            const auto [neighbor, edgeId] = graph->getIthNeighborWithId(currentNode, i);

            // A self-loop does not change planarity; the left-right test needs a graph without.
            if (neighbor == currentNode) {
                continue;
            }

            if (preprocessedEdges[edgeId] == nullEdgeId) {
                // The edge was already oriented from the neighbor.
                if (edgeEndpoints[edgeId] != NullNodeId<NodeT>) {
                    continue;
                }

                orientedEdges.emplace_back(currentNode, edgeId);
                edgeEndpoints[edgeId] = neighbor;

                lowestPoint[edgeId] = heights[currentNode];
                secondLowestPoint[edgeId] = heights[currentNode];

                if (heights[neighbor] == noneHeight) {
                    // Tree edge
                    parentEdgeIds[neighbor] = edgeId;
                    parentNodes[neighbor] = currentNode;

                    heights[neighbor] = heights[currentNode] + 1;

                    dfsStack.push(currentNode);
                    dfsStack.push(neighbor);

                    preprocessedEdges[edgeId] = edgeId;
                    break;
                }

                // Back edge: lowpoint is ancestor's height
                lowestPoint[edgeId] = heights[neighbor];
            }

            nestingDepth[edgeId] = 2 * lowestPoint[edgeId];
            if (secondLowestPoint[edgeId] < heights[currentNode]) {
                nestingDepth[edgeId] += 1;
            }

            if (parentEdgeId != nullEdgeId) {
                if (lowestPoint[edgeId] < lowestPoint[parentEdgeId]) {
                    secondLowestPoint[parentEdgeId] =
                        std::min(lowestPoint[parentEdgeId], secondLowestPoint[edgeId]);
                    lowestPoint[parentEdgeId] = lowestPoint[edgeId];
                } else if (lowestPoint[edgeId] > lowestPoint[parentEdgeId]) {
                    secondLowestPoint[parentEdgeId] =
                        std::min(secondLowestPoint[parentEdgeId], lowestPoint[edgeId]);
                } else {
                    secondLowestPoint[parentEdgeId] =
                        std::min(secondLowestPoint[parentEdgeId], secondLowestPoint[edgeId]);
                }
            }
        }
    } while (!dfsStack.empty());
}

} // namespace NetworKit

#endif // NETWORKIT_PLANARITY_LEFT_RIGHT_PLANARITY_CHECK_IMPL_HPP_
