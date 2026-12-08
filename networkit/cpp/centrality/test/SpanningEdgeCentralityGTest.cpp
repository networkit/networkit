/*
 * SpanningEdgeCentralityGTest.cpp
 *
 *  Created on: Jan 17, 2016
 *      Author: Michael
 */

#include <stdexcept>

#include <gtest/gtest.h>

#include <networkit/centrality/SpanningEdgeCentrality.hpp>

#include <networkit/graph/Graph.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

class SpanningEdgeCentralityGTest : public testing::Test {};

TEST_F(SpanningEdgeCentralityGTest, testOnToyGraph) {
    /* Graph:
            0    3
             \  / \
              2    5
             /  \ /
            1    4
     */
    count n = 6;
    Graph G(n, false, false);
    G.indexEdges();

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    SpanningEdgeCentrality sp(G);

    sp.run();
    EXPECT_NEAR(1.0, sp.score(0), 1e-5);
    EXPECT_NEAR(1.0, sp.score(1), 1e-5);
    EXPECT_NEAR(0.75, sp.score(2), 1e-5);
    EXPECT_NEAR(0.75, sp.score(3), 1e-5);
    EXPECT_NEAR(0.75, sp.score(4), 1e-5);
    EXPECT_NEAR(0.75, sp.score(5), 1e-5);
}

TEST_F(SpanningEdgeCentralityGTest, testDisconnectedPaths) {
    // Removing the middle edge leaves two paths and a gap in the edge IDs.
    for (count n : {6, 8}) {
        Graph G(n);
        for (node u = 0; u < 5; ++u)
            G.addEdge(u, u + 1);
        G.indexEdges();
        G.removeEdge(2, 3);

        SpanningEdgeCentrality sp(G, 0.5);
        EXPECT_NEAR(sp.runForEdge(3, 4), 1.0, 1e-5);
        for (auto run : {&SpanningEdgeCentrality::run, &SpanningEdgeCentrality::runApproximation,
                         &SpanningEdgeCentrality::runParallelApproximation}) {
            (sp.*run)();
            ASSERT_EQ(sp.scores().size(), G.upperEdgeIdBound());
            // Every remaining edge is a bridge, so every projection gives the same score.
            G.forEdges([&](node, node, edgeid e) { EXPECT_NEAR(sp.score(e), 1.0, 1e-5); });
        }
    }
}

TEST_F(SpanningEdgeCentralityGTest, testEdgelessGraphs) {
    for (count n : {0, 1, 5}) {
        Graph G(n);
        G.indexEdges();
        SpanningEdgeCentrality sp(G);
        sp.run();
        EXPECT_TRUE(sp.scores().empty());
        sp.runApproximation();
        EXPECT_TRUE(sp.scores().empty());
        sp.runParallelApproximation();
        EXPECT_TRUE(sp.scores().empty());
    }
}

TEST_F(SpanningEdgeCentralityGTest, testRejectsUnsupportedGraphs) {
    Graph directed(2, false, true);
    directed.addEdge(0, 1);
    directed.indexEdges();
    EXPECT_THROW(SpanningEdgeCentrality{directed}, std::invalid_argument);

    Graph withHole(3);
    withHole.addEdge(0, 2);
    withHole.removeNode(1);
    withHole.indexEdges();
    EXPECT_THROW(SpanningEdgeCentrality{withHole}, std::invalid_argument);
}

} /* namespace NetworKit */
