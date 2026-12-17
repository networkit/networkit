/*
 * PageRankGTest.cpp
 *
 * @author Rohit Singh
 */

#include <stdexcept>

#include <gtest/gtest.h>

#include <networkit/centrality/PageRank.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

class PageRankGTest : public testing::Test {};

TEST_F(PageRankGTest, testDampingFactorIsValidated) {
    Graph G(3, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    // A damping factor of 1 leaves the iteration without a teleport term, so on
    // periodic graphs it oscillates and never converges
    EXPECT_THROW(PageRank(G, 1.0), std::invalid_argument);
    EXPECT_THROW(PageRank(G, 1.5), std::invalid_argument);
    EXPECT_NO_THROW(PageRank(G, 0.85));
}

TEST_F(PageRankGTest, testToleranceIsValidated) {
    Graph G(3, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    EXPECT_THROW(PageRank(G, 0.85, 0.0), std::invalid_argument);
    EXPECT_THROW(PageRank(G, 0.85, -1e-8), std::invalid_argument);
    EXPECT_NO_THROW(PageRank(G, 0.85, 1e-8));
}

TEST_F(PageRankGTest, testDefaultParametersStillRun) {
    Graph G(4, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    G.addEdge(2, 3);
    PageRank pr(G);
    pr.run();
    double total = 0.0;
    for (const double score : pr.scores()) {
        total += score;
    }
    EXPECT_NEAR(total, 1.0, 1e-6);
}

} // namespace NetworKit
