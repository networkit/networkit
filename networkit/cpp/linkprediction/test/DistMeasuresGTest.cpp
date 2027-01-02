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
#include <networkit/auxiliary/Random.hpp>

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

TEST_F(DistMeasuresGTest, testAlgebraicDistanceIndexWithDeletedNode) {
    Graph G(3);
    G.addEdge(1, 2);
    G.removeNode(0);
    AlgebraicDistanceIndex ad(G, 2, 3, 0.5);
    ad.preprocess();
    EXPECT_GE(ad.run(1, 2), 0.0);
}

TEST_F(DistMeasuresGTest, testAlgebraicDistanceIndexOfIsolatedNode) {
    Aux::Random::setSeed(42, false);
    Graph G(3);
    G.addEdge(0, 1);
    AlgebraicDistanceIndex ad(G, 2, 3, 0.5);
    ad.preprocess();
    EXPECT_GT(ad.run(0, 2), 0.0);
}

} /* namespace NetworKit */
