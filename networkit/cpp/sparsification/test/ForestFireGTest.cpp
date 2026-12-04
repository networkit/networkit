/*
 * ForestFireGTest.cpp
 *
 *  Created on: 05.09.2023
 *      Author: Angus Petholz
 */

#include <gtest/gtest.h>

#include <networkit/sparsification/ForestFireScore.hpp>

namespace NetworKit {

class ForestFireGTest : public testing::Test {};

TEST_F(ForestFireGTest, testForestFireScore) {
    Graph G(5);
    G.addEdge(0, 1); // 0     G:  0 - 1
    G.addEdge(0, 2); // 1         | / |
    G.addEdge(1, 2); // 2         2 - 3
    G.addEdge(1, 3); // 3         |
    G.addEdge(2, 3); // 4         4
    G.addEdge(2, 4); // 5
    G.indexEdges();  // EdgeId

    ForestFireScore ff(G, 0.5, 1);
    ff.run();
    auto res = ff.scores();
    EXPECT_EQ(res.size(), G.numberOfEdges());
}

TEST_F(ForestFireGTest, testForestFireScoreEdgelessGraph) {
    // max_element was dereferenced on the empty "burnt" vector of an edge-less graph,
    // which segfaulted in debug builds and was undefined behavior otherwise.
    Graph G(0);
    G.indexEdges();
    ForestFireScore ff(G, 0.5, 1);
    ff.run();
    EXPECT_EQ(ff.scores().size(), 0u);

    Graph H(4);
    H.indexEdges();
    ForestFireScore ff2(H, 0.5, 1);
    ff2.run();
    EXPECT_EQ(ff2.scores().size(), 0u);
}

} // namespace NetworKit
/* namespace NetworKit */
