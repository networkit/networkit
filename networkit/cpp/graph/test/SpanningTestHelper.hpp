/*
 * Shared spanning forest test fixtures and assertions.
 */

#ifndef NETWORKIT_GRAPH_TEST_SPANNING_TEST_HELPER_HPP_
#define NETWORKIT_GRAPH_TEST_SPANNING_TEST_HELPER_HPP_

#include <vector>

#include <gtest/gtest.h>

#include <networkit/Globals.hpp>
#include <networkit/graph/BFS.hpp>

#include "TraversalTestHelper.hpp"

namespace NetworKit {

template <class TestT>
class GenericSpanningForestGTest : public GenericTraversalGTest<TestT> {
public:
    using GraphT = typename GenericTraversalGTest<TestT>::GraphT;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    GraphT disconnectedGraph(bool weighted) const {
        GraphT g(9, weighted);
        // A triangle, a path, a single edge, and an isolated node.
        g.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{0});
        g.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{2});
        g.addEdge(NodeT{2}, NodeT{0}, EdgeWeightT{3});
        g.addEdge(NodeT{3}, NodeT{4}, EdgeWeightT{4});
        g.addEdge(NodeT{4}, NodeT{5}, EdgeWeightT{5});
        g.addEdge(NodeT{6}, NodeT{7}, EdgeWeightT{6});
        return g;
    }

    GraphT graphWithRemovedNodes(bool weighted) const {
        GraphT g(10, weighted);
        // Two triangles and the isolated node 8.
        g.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{2});
        g.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{3});
        g.addEdge(NodeT{3}, NodeT{1}, EdgeWeightT{4});
        g.addEdge(NodeT{5}, NodeT{6}, EdgeWeightT{5});
        g.addEdge(NodeT{6}, NodeT{7}, EdgeWeightT{6});
        g.addEdge(NodeT{7}, NodeT{5}, EdgeWeightT{7});
        g.removeNode(NodeT{0});
        g.removeNode(NodeT{4});
        g.removeNode(NodeT{9});
        return g;
    }

    GraphT isolatedNodesGraph(bool weighted) const {
        return GraphT(4, weighted);
    }
};

template <typename GraphT>
void expectSpanningForest(const GraphT &g, const GraphT &t, count components) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    EXPECT_EQ(t.numberOfNodes(), g.numberOfNodes());
    ASSERT_EQ(t.upperNodeIdBound(), g.upperNodeIdBound());
    EXPECT_EQ(t.isWeighted(), g.isWeighted());
    EXPECT_EQ(t.isDirected(), g.isDirected());
    EXPECT_EQ(t.numberOfEdges(), g.numberOfNodes() - components);
    for (NodeT u = 0; u < g.upperNodeIdBound(); ++u) {
        ASSERT_EQ(t.hasNode(u), g.hasNode(u));
    }
    t.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid) {
        EXPECT_TRUE(g.hasEdge(u, v));
        EXPECT_EQ(weight, g.weight(u, v));
    });
    // Equal reachability preserves every component; the edge count then rules out cycles.
    g.forNodes([&](NodeT source) {
        std::vector<bool> reachableInGraph(g.upperNodeIdBound(), false);
        std::vector<bool> reachableInForest(t.upperNodeIdBound(), false);
        Traversal::BFSfrom(g, source, [&](NodeT v) { reachableInGraph[v] = true; });
        Traversal::BFSfrom(t, source, [&](NodeT v) { reachableInForest[v] = true; });
        EXPECT_EQ(reachableInForest, reachableInGraph);
    });
}

} // namespace NetworKit

#endif // NETWORKIT_GRAPH_TEST_SPANNING_TEST_HELPER_HPP_
