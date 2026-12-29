/*
 * AlgebraicMatchingCoarseningGTest.cpp
 *
 *  Created on: Jul 12, 2016
 *      Author: Michael Wegner (michael.wegner@student.kit.edu)
 */

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <stdexcept>

#include <networkit/algebraic/CSRMatrix.hpp>
#include <networkit/algebraic/algorithms/AlgebraicMatchingCoarsening.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/coarsening/MatchingCoarsening.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/matching/LocalMaxMatcher.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class AlgebraicMatchingCoarseningGTest : public testing::Test {};

TEST_F(AlgebraicMatchingCoarseningGTest, testContraction) {
    METISGraphReader reader;
    Graph G = reader.read("input/wing.graph");

    LocalMaxMatcher matcher(G);
    matcher.run();
    Matching matching = matcher.getMatching();
    ASSERT_TRUE(matching.isProper(G));

    Aux::Timer t;
    t.start();
    AlgebraicMatchingCoarsening<CSRMatrix> amc(G, matching);
    amc.run();
    t.stop();
    INFO("Algebraic matching coarsening took ", t.elapsedTag());
    Graph coarseG = amc.getCoarseGraph();
    std::vector<node> amcFineToCoarse = amc.getFineToCoarseNodeMapping();

    t.start();
    MatchingCoarsening mc(G, matching);
    mc.run();
    t.stop();
    INFO("Graph theoretic matching coarsening took ", t.elapsedTag());
    std::vector<node> mcFineToCoarse = mc.getFineToCoarseNodeMapping();

    G.forNodes([&](node u) { EXPECT_EQ(mcFineToCoarse[u], amcFineToCoarse[u]); });

    EXPECT_GE(coarseG.numberOfNodes(), 0.5 * G.numberOfNodes());
    EXPECT_EQ(G.totalEdgeWeight(), coarseG.totalEdgeWeight());
    if (G.numberOfEdges() > 0) {
        EXPECT_LT(coarseG.numberOfNodes(), G.numberOfNodes());
    }
}

TEST_F(AlgebraicMatchingCoarseningGTest, testDeletedNodes) {
    // nodeMapping/triplets and P are sized by upperNodeIdBound(), matching
    // node-id indexing and the adjacencyMatrix dimensions; a matching
    // referencing a deleted node is rejected.
    Graph G(6);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.removeNode(0); // live {1..5}; numberOfNodes=5 < upper=6

    Matching M(G.upperNodeIdBound());
    M.match(1, 2);
    M.match(3, 4);

    AlgebraicMatchingCoarsening<CSRMatrix> amc(G, M);
    amc.run();
    Graph Gc = amc.getCoarseGraph();
    EXPECT_EQ(Gc.numberOfNodes(), 3); // carried over: 1, 3, 5

    // A matching referencing a deleted node is rejected.
    Matching MB(G.upperNodeIdBound());
    MB.match(1, 0); // 0 was deleted
    EXPECT_THAT([&] { AlgebraicMatchingCoarsening<CSRMatrix>(G, MB); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("not in the graph")));
}

} /* namespace NetworKit */
