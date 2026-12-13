/*
 * DistMeasureTest.cpp
 *
 *  Created on: Jun 11, 2013
 *      Author: Henning
 */

#include <cstdio>
#include <gtest/gtest.h>

#include <networkit/community/Modularity.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/io/DibapGraphReader.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/linkprediction/AlgebraicDistanceIndex.hpp>
#include <networkit/structures/Partition.hpp>
#include <networkit/viz/PostscriptWriter.hpp>

#include <networkit/auxiliary/Log.hpp>

namespace NetworKit {

class DistMeasuresGTest : public testing::Test {};

TEST_F(DistMeasuresGTest, testAlgebraicDistanceIndex) {
    Graph G(42);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    count numSystems = 2;
    count numIterations = 200;
    double omega = 0.5;
    AlgebraicDistanceIndex ad(G, numSystems, numIterations, omega);
    ad.preprocess();

    double adSum = 0.0;
    G.forNodePairs([&](node u, node v) { adSum += ad.run(u, v); });

    DEBUG("sum of algebraic distances: ", adSum);
    EXPECT_GE(1e-12, adSum) << "algebraic distances should converge towards zero";
}

TEST_F(DistMeasuresGTest, testAlgebraicDistanceIndexDeletedNodesAndIsolated) {
    // Regression: loads was sized by numberOfNodes() while indexed by node
    // id (out of bounds with deleted nodes), and isolated nodes produced
    // NaN loads (0/0 in the update step) that run() masked to 0.
    Graph G(6);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.removeNode(0); // live ids 1..5; node 5 isolated; numberOfNodes=5 < upper=6

    AlgebraicDistanceIndex ad(G, 2, 3, 0.5);
    ad.preprocess();

    EXPECT_NO_THROW(ad.run(1, 4));
    const double d = ad.run(1, 5);
    EXPECT_FALSE(std::isnan(d));
    // with the NaN guard the isolated node's load decays from its random
    // initialization instead of being masked to exactly 0
    EXPECT_GT(d, 0.0);
}

} /* namespace NetworKit */
