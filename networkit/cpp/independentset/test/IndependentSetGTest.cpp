/*
 * IndependentSetTest.cpp
 *
 *  Created on: 27.02.2013
 *      Author: Christian Staudt (christian.staudt@kit.edu)
 */

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/independentset/Luby.hpp>

namespace NetworKit {

using ::testing::SizeIs;

class IndependentSetGTest : public testing::Test {};

TEST_F(IndependentSetGTest, testLuby) {
    Aux::Random::setSeed(42, true);
    for (count n = 50; n < 500; n += 50) {
        ErdosRenyiGenerator generator(n, 0.01);
        Graph G = generator.generate();

        Luby luby;
        std::vector<bool> I = luby.run(G);

        EXPECT_TRUE(luby.isIndependentSet(I, G));
    }
}

TEST_F(IndependentSetGTest, debugLuby) {
    Aux::Random::setSeed(42, true);
    count n = 500;
    ErdosRenyiGenerator generator(n, 0.001);
    Graph G = generator.generate();

    Luby luby;
    std::vector<bool> I = luby.run(G);

    EXPECT_TRUE(luby.isIndependentSet(I, G)) << "result must be an independent set";

    count size = 0;
    for (bool x : I) {
        if (x) {
            size += 1;
        }
    }
    INFO("independent set size: ", size, "/", n);
}

TEST_F(IndependentSetGTest, debugLubyWithSelfLoops) {
    Aux::Random::setSeed(42, true);
    count n = 500;
    ErdosRenyiGenerator generator(n, 0.001);
    Graph G = generator.generate();

    G.forNodes([&](node u) { G.addEdge(u, u); });

    Luby luby;
    std::vector<bool> I = luby.run(G);

    EXPECT_TRUE(luby.isIndependentSet(I, G)) << "result must be an independent set";

    count size = 0;
    for (bool x : I) {
        if (x) {
            size += 1;
        }
    }
    INFO("independent set size: ", size, "/", n);
}

TEST_F(IndependentSetGTest, testLubyWithDeletedNodes) {
    Graph G(4);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.removeNode(0);
    Luby luby;
    const std::vector<bool> independentSet = luby.run(G);
    ASSERT_THAT(independentSet, SizeIs(G.upperNodeIdBound()));
    EXPECT_FALSE(independentSet[0]);
    EXPECT_TRUE(luby.isIndependentSet(independentSet, G));
TEST_F(IndependentSetGTest, testLubyWithDeletedNodesAndSelfLoops) {
    // Regression: Luby::run sized its internal vectors by numberOfNodes()
    // while indexing them by node id (out of bounds with deleted nodes) and
    // never deactivated nodes with self-loops (infinite loop).
    Aux::Random::setSeed(42, true);
    Graph G(10);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(3, 4);
    G.addEdge(7, 8);
    G.removeNode(0);
    G.removeNode(5);
    G.addEdge(6, 6); // self-loop

    Luby luby;
    std::vector<bool> I = luby.run(G);

    EXPECT_EQ(I.size(), G.upperNodeIdBound());
    EXPECT_FALSE(I[6]);
    EXPECT_TRUE(luby.isIndependentSet(I, G));
}

} /* namespace NetworKit */
