/*
 * FiniteEmbeddingTest.cpp
 *
 *  Created on: 16.10.2020
 *      Author: Klaus Ahrens
 */

#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/embedding/Node2Vec.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class FiniteEmbeddingTest : public testing::Test {
protected:
    static Graph triangle() {
        Graph G(3);
        G.addEdge(0, 1);
        G.addEdge(1, 2);
        G.addEdge(2, 0);
        return G;
    }
};

using Embeddings = std::vector<std::vector<float>>;

bool allFinite(const Embeddings &e) {
    for (auto &emb : e) {
        for (auto f : emb) {
            if (std::isinf(f)) {
                return false;
            }
        }
    }
    return true;
}

TEST_F(FiniteEmbeddingTest, testNode2VecOnDirectedGraph) {
    // Directed graph with two nodes.
    Graph G(4, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);

    auto algo = Node2Vec{G};
    algo.run();
    auto features = algo.getFeatures();

    EXPECT_TRUE(allFinite(features));
}

TEST_F(FiniteEmbeddingTest, testNode2VecOnGraphWithIsolatedNodes) {
    // Undirected graph with three nodes; node with id 2 is isolated.
    Graph G(3);
    G.addEdge(0, 1);
    EXPECT_THROW(Node2Vec{G}, std::runtime_error);
}

TEST_F(FiniteEmbeddingTest, testNode2VecOnGraphWithNonContinuousIds) {
    // Undirected graph with two nodes; only id 0 and id 2 are present.
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.removeNode(1);
    EXPECT_THROW(Node2Vec{G}, std::runtime_error);
}

TEST_F(FiniteEmbeddingTest, testFiniteEmbeddingOnSmallGraph) {

    Graph graph = METISGraphReader{}.read("input/karate.graph");

    Node2Vec algo(graph, .3, 1.3);
    algo.run();
    auto features = algo.getFeatures();

    EXPECT_TRUE(allFinite(features));
}

TEST_F(FiniteEmbeddingTest, testNode2VecThrowsOnZeroWalkLength) {
    const Graph G = triangle();
    EXPECT_THAT([&]() -> void { Node2Vec(G, 1, 1, 0, 10, 8); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must be positive")));
}

TEST_F(FiniteEmbeddingTest, testNode2VecThrowsOnZeroWalkCount) {
    const Graph G = triangle();
    EXPECT_THAT([&]() -> void { Node2Vec(G, 1, 1, 5, 0, 8); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must be positive")));
}

TEST_F(FiniteEmbeddingTest, testNode2VecThrowsOnZeroDimension) {
    const Graph G = triangle();
    EXPECT_THAT([&]() -> void { Node2Vec(G, 1, 1, 5, 10, 0); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must be positive")));
}

} // namespace NetworKit
