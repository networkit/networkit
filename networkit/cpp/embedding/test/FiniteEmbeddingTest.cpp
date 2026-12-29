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

class FiniteEmbeddingTest : public testing::Test {};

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

TEST_F(FiniteEmbeddingTest, testNode2VecInvalidParameters) {
    // Node2Vec requires a positive walk length, walk count, and embedding
    // dimension; the constructor rejects non-positive values.
    Graph G(6, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 3);
    G.addEdge(0, 3);
    EXPECT_THAT([&] { (Node2Vec{G, 1, 1, 5, 0, 8}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must be positive")));
    EXPECT_THAT([&] { (Node2Vec{G, 1, 1, 5, 10, 0}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must be positive")));
    EXPECT_THAT([&] { (Node2Vec{G, 1, 1, 0, 10, 8}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must be positive")));
    auto algo = Node2Vec{G, 1, 1, 5, 2, 4};
    algo.run();
    EXPECT_EQ(algo.getFeatures().size(), 6u);
}

} // namespace NetworKit
