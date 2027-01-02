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

TEST_F(AlgebraicMatchingCoarseningGTest, testContractionWithDeletedNode) {
    Graph G(3);
    G.addEdge(1, 2);
    G.removeNode(0);
    Matching matching(3);
    matching.match(1, 2);

    AlgebraicMatchingCoarsening<CSRMatrix> coarsening(G, matching, true);
    coarsening.run();
    EXPECT_EQ(coarsening.getCoarseGraph().numberOfNodes(), 1);
    EXPECT_EQ(coarsening.getCoarseGraph().numberOfEdges(), 0);
    EXPECT_EQ(coarsening.getFineToCoarseNodeMapping()[1], 0);
    EXPECT_EQ(coarsening.getFineToCoarseNodeMapping()[2], 0);
}

TEST_F(AlgebraicMatchingCoarseningGTest, testThrowsOnMateNotInGraph) {
    Graph G(2);
    G.removeNode(0);
    Matching matching(2);
    matching.match(1, 0);
    EXPECT_THAT([&]() -> void { AlgebraicMatchingCoarsening<CSRMatrix>(G, matching); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("not in the graph")));
}

} /* namespace NetworKit */
