/*
 * GraphToolsGTest.cpp
 *
 *  Created on: 22.11.14
 *      Author: Maximilian Vogel
 */

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <set>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/generators/DorogovtsevMendesGenerator.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class GraphToolsGTest : public testing::TestWithParam<std::pair<bool, bool>> {
protected:
    bool weighted() const noexcept;
    bool directed() const noexcept;
};

INSTANTIATE_TEST_SUITE_P(InstantiationName, GraphToolsGTest,
                         testing::Values(std::make_pair(false, false), std::make_pair(true, false),
                                         std::make_pair(false, true), std::make_pair(true, true)));

bool GraphToolsGTest::weighted() const noexcept {
    return GetParam().first;
}

bool GraphToolsGTest::directed() const noexcept {
    return GetParam().second;
}

TEST_P(GraphToolsGTest, testSize) {
    constexpr count n = 100;
    constexpr double p = 0.1;
    constexpr count updates = 10;

    auto doTest = [](const Graph &G) {
        const auto size = GraphTools::size(G);
        EXPECT_EQ(size.first, G.numberOfNodes());
        EXPECT_EQ(size.second, G.numberOfEdges());
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, directed()).generate();
        if (weighted()) {
            GraphTools::randomizeWeights(G);
        }

        doTest(G);
        for (count i = 0; i < updates; ++i) {
            G.removeNode(GraphTools::randomNode(G));
            doTest(G);
        }

        for (count i = 0; i < updates && G.numberOfEdges(); ++i) {
            const auto randomEdge = GraphTools::randomEdge(G);
            G.removeEdge(randomEdge.first, randomEdge.second);
            doTest(G);
        }
    }
}

TEST_P(GraphToolsGTest, testDensity) {
    constexpr count n = 100;
    constexpr double p = 0.1;

    auto doTest = [](const Graph &G) {
        const auto density = GraphTools::density(G);
        EXPECT_TRUE(density >= 0);
        EXPECT_EQ(density > 0, G.numberOfNodes() > 1 && G.numberOfEdges() - G.numberOfSelfLoops());
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, directed()).generate();
        if (weighted()) {
            GraphTools::randomizeWeights(G);
        }

        doTest(G);
        for (node u = 0; u < G.upperNodeIdBound(); ++u) {
            if (G.hasNode(u))
                G.removeNode(u);
            doTest(G);
        }
    }
}

TEST_P(GraphToolsGTest, testVolume) {
    constexpr count n = 100;
    constexpr double p = 0.1;

    auto doTest = [&](const Graph &G) {
        // Volume for graph G
        const auto volume = GraphTools::volume(G);

        // Volume for either directed/undirected
        double mod = directed() ? 1.0 : 2.0;
        double baseG = weighted() ? G.totalEdgeWeight() : static_cast<double>(G.numberOfEdges());
        // Direct and parallel accumulation can round differently.
        EXPECT_NEAR(volume, mod * baseG, 1e-7);

        // Volume for subgraph G2
        node seed = Aux::Random::integer(G.upperNodeIdBound());

        const auto first = G.nodeRange().begin();
        const auto lastOfSet = G.nodeRange().begin().operator++(seed);
        const auto last = G.nodeRange().end();

        const auto volumeSet = GraphTools::volume(G, first, lastOfSet);
        const auto inVolumeSet = GraphTools::inVolume(G, first, lastOfSet);
        const auto volumeComplementSet = GraphTools::volume(G, lastOfSet, last);
        const auto inVolumeComplementSet = GraphTools::inVolume(G, lastOfSet, last);

        EXPECT_NEAR(volumeSet + volumeComplementSet, volume, 1e-7);
        EXPECT_NEAR(inVolumeSet + inVolumeComplementSet, volume, 1e-7);
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, directed()).generate();
        if (weighted()) {
            GraphTools::randomizeWeights(G);
        }

        doTest(G);
    }
}

TEST_P(GraphToolsGTest, testMaxDegree) {
    constexpr count n = 100;
    constexpr double p = 0.1;
    constexpr count edgeUpdates = 10;

    auto computeMaxDeg = [&](const Graph &G, bool inDegree) {
        count maxDeg = 0;
        G.forNodes([&](const node u) {
            maxDeg = std::max(maxDeg, inDegree ? G.degreeIn(u) : G.degreeOut(u));
        });

        return maxDeg;
    };

    auto computeMaxWeightedDeg = [&](const Graph &G, bool inDegree) {
        edgeweight maxDeg = -std::numeric_limits<edgeweight>::infinity();
        G.forNodes([&](const node u) {
            maxDeg = std::max(maxDeg, inDegree ? G.weightedDegreeIn(u) : G.weightedDegree(u));
        });

        return maxDeg;
    };

    auto doTest = [&](const Graph &G) {
        EXPECT_EQ(GraphTools::maxDegree(G), computeMaxDeg(G, false));
        EXPECT_EQ(GraphTools::maxInDegree(G), computeMaxDeg(G, true));
        EXPECT_DOUBLE_EQ(GraphTools::maxWeightedDegree(G), computeMaxWeightedDeg(G, false));
        EXPECT_DOUBLE_EQ(GraphTools::maxWeightedInDegree(G), computeMaxWeightedDeg(G, true));
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, directed()).generate();
        if (weighted()) {
            GraphTools::randomizeWeights(G);
        }

        doTest(G);
        for (count i = 0; i < edgeUpdates; ++i) {
            const auto e = GraphTools::randomEdge(G);
            G.removeEdge(e.first, e.second);
            doTest(G);
        }

        for (count i = 0; i < edgeUpdates; ++i) {
            node u = GraphTools::randomNode(G);
            node v = GraphTools::randomNode(G);
            while (G.hasEdge(u, v)) {
                u = GraphTools::randomNode(G);
                v = GraphTools::randomNode(G);
            }
            G.addEdge(u, v);
            doTest(G);
        }
    }
}

TEST_P(GraphToolsGTest, testMaxWeightedDegreeNegativeWeights) {
    // Triangle with negative weights, plus a deleted node that must not count as degree 0.
    Graph G(4, true, directed());
    G.addEdge(0, 1, -2.);
    G.addEdge(1, 2, -3.);
    G.addEdge(2, 0, -4.);
    G.removeNode(3);

    if (directed()) {
        // Out-degrees: -2, -3, -4; in-degrees: -4, -2, -3.
        EXPECT_DOUBLE_EQ(GraphTools::maxWeightedDegree(G), -2.);
        EXPECT_DOUBLE_EQ(GraphTools::maxWeightedInDegree(G), -2.);
    } else {
        // Degrees: -6, -5, -7.
        EXPECT_DOUBLE_EQ(GraphTools::maxWeightedDegree(G), -5.);
        EXPECT_DOUBLE_EQ(GraphTools::maxWeightedInDegree(G), -5.);
    }
}

TEST_P(GraphToolsGTest, testMaxWeightedDegreeEmptyGraph) {
    Graph G(1, true, directed());
    G.removeNode(0);
    EXPECT_DOUBLE_EQ(GraphTools::maxWeightedDegree(G), 0.);
    EXPECT_DOUBLE_EQ(GraphTools::maxWeightedInDegree(G), 0.);
}

TEST_P(GraphToolsGTest, testRandomNode) {
    constexpr count n = 20;
    constexpr double p = 0.01;
    constexpr count samples = 100000;
    constexpr double maxAbsoluteError = 0.005;

    Aux::Random::setSeed(42, false);

    auto G = ErdosRenyiGenerator(n, p, directed()).generate();
    if (weighted()) {
        G = Graph(G, true, G.isDirected());
    }

    std::vector<count> drawCounts(n, 0);
    for (count i = 0; i < samples; i++) {
        ++drawCounts[GraphTools::randomNode(G)];
    }

    for (node v = 0; v < n; v++) {
        const auto p = static_cast<double>(drawCounts[v]) / static_cast<double>(samples);
        ASSERT_NEAR(1.0 / n, p, maxAbsoluteError);
    }
}

TEST_P(GraphToolsGTest, testRandomNodes) {
    const count n = 20;
    const double p = 0.01;

    Aux::Random::setSeed(42, false);

    auto G = ErdosRenyiGenerator(n, p, directed()).generate();
    if (weighted()) {
        G = Graph(G, true, G.isDirected());
    }

    count sampleAll = G.numberOfNodes();
    std::vector<node> allSample = GraphTools::randomNodes(G, sampleAll);
    EXPECT_EQ(allSample.size(), sampleAll);
    EXPECT_EQ((std::unordered_set<node>{allSample.begin(), allSample.end()}).size(), sampleAll);

    count sampleMost = 15;
    std::vector<node> mostSample = GraphTools::randomNodes(G, sampleMost);
    EXPECT_EQ(mostSample.size(), sampleMost);
    EXPECT_EQ((std::unordered_set<node>{mostSample.begin(), mostSample.end()}).size(), sampleMost);

    count sampleSome = 5;
    std::vector<node> someSample = GraphTools::randomNodes(G, sampleSome);
    EXPECT_EQ(someSample.size(), sampleSome);
    EXPECT_EQ((std::unordered_set<node>{someSample.begin(), someSample.end()}).size(), sampleSome);
}

TEST_F(GraphToolsGTest, testRandomNodesTooMany) {
    // n > numberOfNodes() was only guarded by an assert; in release builds the
    // complement-sampling branch underflows numberOfNodes() - n and loops forever, and
    // on an empty graph randomNode returns none, indexing out of bounds.
    const auto throwsTooMany =
        testing::ThrowsMessage<std::invalid_argument>(testing::HasSubstr("must not exceed"));

    Graph G(2);
    G.addEdge(0, 1);
    EXPECT_THAT([&]() -> void { GraphTools::randomNodes(G, 3); }, throwsTooMany);

    Graph E(0);
    EXPECT_THAT([&]() -> void { GraphTools::randomNodes(E, 1); }, throwsTooMany);
}

TEST_P(GraphToolsGTest, testRandomNeighbor) {
    constexpr count n = 10;
    auto G = Graph(n, weighted(), directed());
    G.addEdge(2, 0);
    G.addEdge(2, 1);
    G.addEdge(2, 2);
    G.addEdge(5, 6);

    Aux::Random::setSeed(42, false);

    ASSERT_EQ(none, GraphTools::randomNeighbor(G, 3));
    ASSERT_EQ(6u, GraphTools::randomNeighbor(G, 5));

    if (G.isDirected()) {
        {
            ASSERT_EQ(none, GraphTools::randomNeighbor(G, 1));
        }
    } else {
        ASSERT_EQ(2u, GraphTools::randomNeighbor(G, 1));
    }

    constexpr count nn = 3;
    constexpr count samples = 100000;
    constexpr double maxAbsoluteError = 0.005;
    std::vector<count> drawCounts(nn, 0);
    for (count i = 0; i < samples; i++) {
        ++drawCounts[GraphTools::randomNeighbor(G, 2)];
    }
    for (node v = 0; v < nn; v++) {
        double p = static_cast<double>(drawCounts[v]) / static_cast<double>(samples);
        ASSERT_NEAR(1.0 / nn, p, maxAbsoluteError);
    }
}

TEST_P(GraphToolsGTest, testRandomEdge) {
    Aux::Random::setSeed(1, false);
    // we only test the uniform version
    constexpr count n = 4;
    constexpr count m = 5;
    constexpr count samples = 100000;
    constexpr double maxAbsoluteError = 0.005;

    Graph G(n, weighted(), directed());
    G.addEdge(0, 1); // 0 * 1 = 0
    G.addEdge(1, 2); // 1 * 2 = 2
    G.addEdge(3, 2); // 3 * 2 = 1 (mod 5)
    G.addEdge(2, 2); // 2 * 2 = 4
    G.addEdge(3, 1); // 3 * 1 = 3
    ASSERT_EQ(m, G.numberOfEdges());

    std::vector<count> drawCounts(m, 0);
    for (count i = 0; i < samples; ++i) {
        const auto e = GraphTools::randomEdge(G, true);
        count id = (e.first * e.second) % 5;
        drawCounts[id]++;
    }
    for (node id = 0; id < m; id++) {
        double p = static_cast<double>(drawCounts[id]) / static_cast<double>(samples);
        ASSERT_NEAR(1.0 / m, p, maxAbsoluteError);
    }
}

TEST_P(GraphToolsGTest, testRandomEdgeWithDeletedBoundaryNodes) {
    Aux::Random::setSeed(42, false);
    constexpr count samples = 1000;

    for (const bool withSelfLoop : {false, true}) {
        Graph G(6, weighted(), directed());
        std::vector<std::pair<node, node>> edges{{1, 2}, {2, 3}, {3, 4}, {1, 4}};
        for (const auto &[u, v] : edges) {
            G.addEdge(u, v);
        }
        if (withSelfLoop) {
            G.addEdge(2, 2);
            edges.emplace_back(2, 2);
        }
        G.removeNode(0);
        G.removeNode(5);

        std::set<std::pair<node, node>> sampled;
        for (count i = 0; i < samples; ++i) {
            auto [u, v] = GraphTools::randomEdge(G, true);
            if (!directed() && u > v) {
                std::swap(u, v);
            }
            sampled.emplace(u, v);
        }
        EXPECT_THAT(sampled, testing::UnorderedElementsAreArray(edges));
    }
}

template <class NodeT_, class EdgeWeightT_>
struct GraphToolsTestConfig {
    using NodeT = NodeT_;
    using EdgeWeightT = EdgeWeightT_;
};

template <class Config>
class GraphToolsTypedGTest : public testing::Test {
public:
    using NodeT = typename Config::NodeT;
    using EdgeWeightT = typename Config::EdgeWeightT;
    using GraphT = AdjListGraph<NodeT, EdgeWeightT>;

    static_assert(
        std::is_same_v<decltype(GraphTools::maxDegree(std::declval<const GraphT &>())), count>);
    static_assert(
        std::is_same_v<decltype(GraphTools::maxInDegree(std::declval<const GraphT &>())), count>);
    static_assert(
        std::is_same_v<decltype(GraphTools::maxWeightedDegree(std::declval<const GraphT &>())),
                       EdgeWeightT>);
    static_assert(
        std::is_same_v<decltype(GraphTools::maxWeightedInDegree(std::declval<const GraphT &>())),
                       EdgeWeightT>);
};

using GraphToolsTestTypes =
    testing::Types<GraphToolsTestConfig<node, edgeweight>, GraphToolsTestConfig<int, int>,
                   GraphToolsTestConfig<int, float>, GraphToolsTestConfig<uint16_t, double>,
                   GraphToolsTestConfig<uint32_t, uint8_t>,
                   GraphToolsTestConfig<uint64_t, uint64_t>>;
TYPED_TEST_SUITE(GraphToolsTypedGTest, GraphToolsTestTypes);

TYPED_TEST(GraphToolsTypedGTest, testRemoveEdgesFromIsolatedSet) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    const std::array<NodeT, 3> component{1, 2, 3};
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(7, weighted, directed);
            G.removeNode(0);
            G.removeNode(4);
            G.addEdge(1, 2, 2);
            G.addEdge(2, 3, 3);
            G.addEdge(3, 1, 4);
            G.addEdge(5, 6, 6);
            G.indexEdges();
            const auto survivingId = G.edgeId(5, 6);

            GraphTools::removeEdgesFromIsolatedSet(G, component.begin(), component.begin());
            EXPECT_EQ(G.numberOfEdges(), 4);
            GraphTools::removeEdgesFromIsolatedSet(G, component.begin(), component.end());
            EXPECT_EQ(G.numberOfNodes(), 5);
            EXPECT_EQ(G.upperNodeIdBound(), 7);
            EXPECT_FALSE(G.hasNode(0));
            EXPECT_FALSE(G.hasNode(4));
            EXPECT_EQ(G.numberOfEdges(), 1);
            EXPECT_EQ(G.numberOfSelfLoops(), 0);
            for (const NodeT u : component) {
                EXPECT_EQ(G.degree(u), 0);
                EXPECT_EQ(G.degreeIn(u), 0);
            }
            EXPECT_EQ(G.weight(5, 6), weighted ? 6 : 1);
            EXPECT_EQ(G.edgeId(5, 6), survivingId);
            EXPECT_TRUE(G.checkConsistency());
            GraphTools::removeEdgesFromIsolatedSet(G, component.begin(), component.end());
            EXPECT_EQ(G.numberOfEdges(), 1);

            const std::array<NodeT, 2> remaining{5, 6};
            GraphTools::removeEdgesFromIsolatedSet(G, remaining.begin(), remaining.end());
            EXPECT_EQ(G.numberOfEdges(), 0);
            EXPECT_EQ(G.numberOfSelfLoops(), 0);
            EXPECT_TRUE(G.checkConsistency());
        }
    }
    GraphT empty;
    GraphTools::removeEdgesFromIsolatedSet(empty, component.begin(), component.begin());
    EXPECT_EQ(empty.numberOfEdges(), 0);
}

TYPED_TEST(GraphToolsTypedGTest, testRandomizeWeightsDefault) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(12, weighted, directed);
            G.removeNode(0);
            G.removeNode(11);
            for (NodeT u = 1; u < 11; ++u) {
                for (NodeT v = u; v < 11; ++v)
                    G.addEdge(u, v, 3);
            }
            G.indexEdges();
            const auto edgeId = G.edgeId(1, 2);
            Aux::Random::setSeed(42, true);
            GraphTools::randomizeWeights(G);
            EXPECT_TRUE(G.isWeighted());
            EXPECT_EQ(G.isDirected(), directed);
            EXPECT_EQ(G.numberOfNodes(), 10);
            EXPECT_EQ(G.numberOfEdges(), 55);
            EXPECT_EQ(G.numberOfSelfLoops(), 10);
            EXPECT_EQ(G.edgeId(1, 2), edgeId);
            EXPECT_FALSE(G.hasNode(0));
            EXPECT_FALSE(G.hasNode(11));
            EdgeWeightT minimum = 1;
            EdgeWeightT maximum = 0;
            G.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid) {
                EXPECT_GE(weight, 0);
                EXPECT_LE(weight, 1);
                minimum = std::min(minimum, weight);
                maximum = std::max(maximum, weight);
                if (!directed) {
                    EXPECT_EQ(G.weight(v, u), weight);
                }
            });
            EXPECT_LT(minimum, maximum);
            if (directed) {
                G.forNodes([&](NodeT u) {
                    G.forInEdgesOf(u, [&](NodeT, NodeT v, EdgeWeightT weight, edgeid) {
                        EXPECT_EQ(G.weight(v, u), weight);
                    });
                });
            }
            EXPECT_TRUE(G.checkConsistency());
        }
    }
    GraphT empty;
    GraphTools::randomizeWeights(empty);
    EXPECT_TRUE(empty.isWeighted());
    EXPECT_EQ(empty.numberOfEdges(), 0);
}

TYPED_TEST(GraphToolsTypedGTest, testRandomizeWeightsCustomDistributionAndDeterminism) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    for (const bool directed : {false, true}) {
        GraphT G(8, true, directed);
        G.removeNode(0);
        G.removeNode(7);
        G.addEdge(1, 2, 2);
        if (directed)
            G.addEdge(2, 1, 3);
        G.addEdge(3, 3, 4);
        G.addEdge(4, 5, 5);
        GraphT repeated(G);
        Aux::Random::setSeed(42, true);
        GraphTools::randomizeWeights(G, std::uniform_int_distribution<int>{7, 13});
        Aux::Random::setSeed(42, true);
        GraphTools::randomizeWeights(repeated, std::uniform_int_distribution<int>{7, 13});
        G.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid) {
            EXPECT_GE(weight, 7);
            EXPECT_LE(weight, 13);
            EXPECT_EQ(repeated.weight(u, v), weight);
        });
        GraphTools::randomizeWeights(G, std::uniform_real_distribution<double>{9.0, 9.0});
        G.forEdges([&](NodeT, NodeT, EdgeWeightT weight, edgeid) { EXPECT_EQ(weight, 9); });
    }
}

TYPED_TEST(GraphToolsTypedGTest, testContinuousNodeIdMappings) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using Mapping = std::unordered_map<NodeT, NodeT>;
    GraphT G(9);
    for (const NodeT u : std::array<NodeT, 4>{0, 2, 6, 8})
        G.removeNode(u);
    const auto continuous = GraphTools::getContinuousNodeIds(G);
    static_assert(std::is_same_v<decltype(continuous), const Mapping>);
    EXPECT_THAT(continuous, testing::UnorderedElementsAre(testing::Pair(1, 0), testing::Pair(3, 1),
                                                          testing::Pair(4, 2), testing::Pair(5, 3),
                                                          testing::Pair(7, 4)));

    Aux::Random::setSeed(42, false);
    const auto randomized = GraphTools::getRandomContinuousNodeIds(G);
    static_assert(std::is_same_v<decltype(randomized), const Mapping>);
    Aux::Random::setSeed(42, false);
    EXPECT_EQ(randomized, GraphTools::getRandomContinuousNodeIds(G));
    ASSERT_EQ(randomized.size(), 5);
    std::unordered_set<NodeT> ids;
    for (const NodeT u : G.nodeRange()) {
        EXPECT_LT(randomized.at(u), 5);
        ids.insert(randomized.at(u));
    }
    EXPECT_EQ(ids.size(), 5);
    EXPECT_THAT(GraphTools::getContinuousNodeIds(GraphT{}), testing::IsEmpty());
    EXPECT_THAT(GraphTools::getRandomContinuousNodeIds(GraphT{}), testing::IsEmpty());
}

TYPED_TEST(GraphToolsTypedGTest, testInvertContinuousNodeIds) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    GraphT G(9);
    for (NodeT u = 0; u < 9; ++u) {
        if (u != 1 && u != 4 && u != 7)
            G.removeNode(u);
    }
    const std::unordered_map<NodeT, NodeT> mapping{{1, 2}, {4, 0}, {7, 1}};
    const auto inverted = GraphTools::invertContinuousNodeIds(mapping, G);
    static_assert(std::is_same_v<decltype(inverted), const std::vector<NodeT>>);
    EXPECT_EQ(inverted, (std::vector<NodeT>{4, 7, 1, 9}));
    EXPECT_EQ(GraphTools::invertContinuousNodeIds(std::unordered_map<NodeT, NodeT>{}, GraphT{}),
              (std::vector<NodeT>{0}));
}

TYPED_TEST(GraphToolsTypedGTest, testRestoreGraph) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    GraphT G(8, false, true);
    for (const NodeT u : std::array<NodeT, 4>{0, 2, 4, 6})
        G.removeNode(u);
    G.addEdge(1, 3);
    G.addEdge(3, 5);
    G.addEdge(5, 5);
    const auto mapping = GraphTools::getContinuousNodeIds(G);
    const auto compact = GraphTools::getCompactedGraph(G, mapping);
    const auto inverted = GraphTools::invertContinuousNodeIds(mapping, G);
    const auto restored = GraphTools::restoreGraph(inverted, compact);
    static_assert(std::is_same_v<decltype(restored), const GraphT>);
    EXPECT_TRUE(restored.isDirected());
    EXPECT_FALSE(restored.isWeighted());
    EXPECT_EQ(restored.upperNodeIdBound(), G.upperNodeIdBound());
    EXPECT_EQ(restored.numberOfNodes(), G.numberOfNodes());
    EXPECT_EQ(restored.numberOfEdges(), G.numberOfEdges());
    for (NodeT u = 0; u < 8; ++u)
        EXPECT_EQ(restored.hasNode(u), G.hasNode(u));
    for (const NodeT u : G.nodeRange()) {
        ASSERT_TRUE(restored.hasNode(u));
        for (const NodeT v : G.nodeRange()) {
            ASSERT_TRUE(restored.hasNode(v));
            EXPECT_EQ(restored.hasEdge(u, v), G.hasEdge(u, v));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRestoreWeightedUndirectedGraph) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    GraphT compact(3, true, false);
    compact.addEdge(0, 1, 7);
    compact.addEdge(1, 1, 11);
    const std::vector<NodeT> inverted{1, 5, 3, 7};
    const auto restored = GraphTools::restoreGraph(inverted, compact);

    EXPECT_FALSE(restored.isDirected());
    EXPECT_TRUE(restored.isWeighted());
    EXPECT_EQ(restored.upperNodeIdBound(), 7);
    EXPECT_EQ(restored.numberOfNodes(), 3);
    EXPECT_TRUE(restored.hasNode(3));
    EXPECT_EQ(restored.numberOfEdges(), 2);
    EXPECT_EQ(restored.weight(1, 5), 7);
    EXPECT_EQ(restored.weight(5, 5), 11);
}

TYPED_TEST(GraphToolsTypedGTest, testAugmentGraph) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(5, weighted, directed);
            G.removeNode(1);
            G.addEdge(0, 3, 7);
            const auto root = GraphTools::augmentGraph(G);
            static_assert(std::is_same_v<decltype(root), const NodeT>);
            EXPECT_EQ(root, 5);
            EXPECT_EQ(G.numberOfNodes(), 5);
            EXPECT_EQ(G.numberOfEdges(), 5);
            EXPECT_FALSE(G.hasNode(1));
            EXPECT_FALSE(G.hasEdge(root, root));
            EXPECT_EQ(G.weight(0, 3), weighted ? 7 : 1);
            for (const NodeT u : std::array<NodeT, 4>{0, 2, 3, 4}) {
                ASSERT_TRUE(G.hasEdge(u, root));
                EXPECT_EQ(G.weight(u, root), 1);
                EXPECT_EQ(G.hasEdge(root, u), !directed);
            }
        }
    }
    GraphT empty;
    EXPECT_EQ(GraphTools::augmentGraph(empty), 0);
    EXPECT_EQ(empty.numberOfNodes(), 1);
    EXPECT_EQ(empty.numberOfEdges(), 0);
}

TYPED_TEST(GraphToolsTypedGTest, testCreateAugmentedGraph) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(5, weighted, directed);
            G.removeNode(1);
            G.addEdge(0, 3, 7);
            const auto result = GraphTools::createAugmentedGraph(G);
            static_assert(std::is_same_v<decltype(result), const std::pair<GraphT, NodeT>>);
            const auto &[augmented, root] = result;
            EXPECT_EQ(root, 5);
            EXPECT_EQ(augmented.isDirected(), directed);
            EXPECT_EQ(augmented.isWeighted(), weighted);
            EXPECT_EQ(augmented.numberOfNodes(), 5);
            EXPECT_EQ(augmented.numberOfEdges(), 5);
            EXPECT_FALSE(augmented.hasNode(1));
            EXPECT_EQ(augmented.weight(0, 3), weighted ? 7 : 1);
            for (const NodeT u : std::array<NodeT, 4>{0, 2, 3, 4})
                EXPECT_TRUE(augmented.hasEdge(u, root));
            EXPECT_EQ(G.numberOfNodes(), 4);
            EXPECT_EQ(G.numberOfEdges(), 1);
            EXPECT_EQ(G.upperNodeIdBound(), 5);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSortEdgesByWeight) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        GraphT G(6, true, directed);
        G.removeNode(1);
        G.addEdge(0, 5, 4);
        G.addEdge(0, 3, 2);
        G.addEdge(0, 2, 2);
        G.addEdge(0, 0, 3);
        G.indexEdges();
        const auto id = G.edgeId(0, 5);
        GraphTools::sortEdgesByWeight(G);
        const std::array<NodeT, 4> ascending{2, 3, 0, 5};
        for (index i = 0; i < 4; ++i)
            EXPECT_EQ(G.getIthNeighbor(0, i), ascending[i]);
        GraphTools::sortEdgesByWeight(G, true);
        const std::array<NodeT, 4> descending{5, 0, 2, 3};
        for (index i = 0; i < 4; ++i)
            EXPECT_EQ(G.getIthNeighbor(0, i), descending[i]);
        EXPECT_EQ(G.edgeId(0, 5), id);
        EXPECT_EQ(G.weight(0, 5), 4);
        EXPECT_EQ(G.numberOfEdges(), 4);
    }
}

TYPED_TEST(GraphToolsTypedGTest, testTopologicalSort) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    GraphT G(5, true, true);
    G.addEdge(0, 2, 7);
    G.addEdge(1, 2, 11);
    G.addEdge(2, 4, 13);
    const auto order = GraphTools::topologicalSort(G);
    static_assert(std::is_same_v<decltype(order), const std::vector<NodeT>>);
    EXPECT_THAT(order, testing::UnorderedElementsAre(0, 1, 2, 3, 4));
    std::unordered_map<NodeT, index> positions;
    for (index i = 0; i < order.size(); ++i)
        positions[order[i]] = i;
    EXPECT_LT(positions.at(0), positions.at(2));
    EXPECT_LT(positions.at(1), positions.at(2));
    EXPECT_LT(positions.at(2), positions.at(4));
    G.addEdge(4, 0, 1);
    EXPECT_THAT([&]() -> void { GraphTools::topologicalSort(G); },
                testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("has cycles")));
    EXPECT_THAT(
        []() -> void { GraphTools::topologicalSort(GraphT(2)); },
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("directed graphs only")));
}

TYPED_TEST(GraphToolsTypedGTest, testTopologicalSortWithMapping) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    GraphT G(7, false, true);
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.addEdge(1, 3);
    G.addEdge(3, 6);
    const auto nodeIds = GraphTools::getContinuousNodeIds(G);
    const typename GenericTopologicalSort<GraphT>::NodeIdMapping mapping(nodeIds.begin(),
                                                                         nodeIds.end());
    for (const bool check : {false, true}) {
        const auto order = GraphTools::topologicalSort(G, mapping, check);
        ASSERT_EQ(order.size(), 4);
        const std::unordered_set<NodeT> actual(order.begin(), order.end());
        EXPECT_EQ(actual, (std::unordered_set<NodeT>{1, 3, 5, 6}));
        EXPECT_LT(std::ranges::find(order, NodeT{1}), std::ranges::find(order, NodeT{3}));
        EXPECT_LT(std::ranges::find(order, NodeT{3}), std::ranges::find(order, NodeT{6}));
    }
}

TYPED_TEST(GraphToolsTypedGTest, testBipartiteGraphs) {
    using GraphT = typename TestFixture::GraphT;
    EXPECT_TRUE(GraphTools::isBipartite(GraphT{}));
    EXPECT_THAT(
        []() -> void { GraphTools::isBipartite(GraphT(2, false, true)); },
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("not an undirected graph")));
    GraphT G(9);
    G.removeNode(0);
    G.removeNode(8);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(4, 1);
    EXPECT_TRUE(GraphTools::isBipartite(G));
    G.addEdge(5, 6);
    G.addEdge(6, 7);
    G.addEdge(7, 5);
    EXPECT_FALSE(GraphTools::isBipartite(G));
    G.removeEdge(7, 5);
    EXPECT_TRUE(GraphTools::isBipartite(G));
    G.addEdge(7, 7);
    EXPECT_FALSE(GraphTools::isBipartite(G));
}

TYPED_TEST(GraphToolsTypedGTest, testGreedyEdgeColoringRejectsInvalidGraphs) {
    using GraphT = typename TestFixture::GraphT;
    GraphT directed(2, false, true);
    directed.addEdge(0, 1);
    directed.indexEdges();
    EXPECT_THAT(
        [&]() -> void { GraphTools::greedyEdgeColoring(directed); },
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("not an undirected graph")));

    GraphT selfLoop(2);
    selfLoop.addEdge(0, 0);
    selfLoop.indexEdges();
    EXPECT_THAT([&]() -> void { GraphTools::greedyEdgeColoring(selfLoop); },
                testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("self loops")));

    GraphT unindexed(2);
    unindexed.addEdge(0, 1);
    EXPECT_THAT([&]() -> void { GraphTools::greedyEdgeColoring(unindexed); },
                testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("no edge IDs")));
}

TYPED_TEST(GraphToolsTypedGTest, testGreedyEdgeColoringEmptyGraphs) {
    using GraphT = typename TestFixture::GraphT;
    for (const count n : {0, 5}) {
        GraphT G(n);
        G.indexEdges();
        EXPECT_THAT(GraphTools::greedyEdgeColoring(G), testing::IsEmpty());
    }
}

TYPED_TEST(GraphToolsTypedGTest, testGreedyEdgeColoringReusesColorsAcrossComponents) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;

    for (const bool weighted : {false, true}) {
        GraphT G(6, weighted);
        for (const NodeT offset : {NodeT{0}, NodeT{3}}) {
            G.addEdge(offset, offset + 1);
            G.addEdge(offset + 1, offset + 2);
            G.addEdge(offset + 2, offset);
        }
        G.indexEdges();

        const auto colors = GraphTools::greedyEdgeColoring(G);
        ASSERT_THAT(colors, testing::SizeIs(G.upperEdgeIdBound()));
        for (const NodeT offset : {NodeT{0}, NodeT{3}}) {
            const std::vector<index> componentColors{colors[G.edgeId(offset, offset + 1)],
                                                     colors[G.edgeId(offset + 1, offset + 2)],
                                                     colors[G.edgeId(offset + 2, offset)]};
            EXPECT_THAT(componentColors, testing::UnorderedElementsAre(0, 1, 2));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testGreedyEdgeColoring) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;

    auto checkColoring = [](const GraphT &G) {
        const auto colors = GraphTools::greedyEdgeColoring(G);
        ASSERT_THAT(colors, testing::SizeIs(G.upperEdgeIdBound()));
        std::vector<bool> liveEdges(colors.size(), false);
        G.forEdges([&](NodeT, NodeT, EdgeWeightT, edgeid eid) {
            liveEdges[eid] = true;
            EXPECT_NE(colors[eid], none);
            EXPECT_LT(colors[eid], 2 * GraphTools::maxDegree(G) - 1);
        });
        G.forNodes([&](NodeT u) {
            std::unordered_set<index> incidentColors;
            G.forEdgesOf(u, [&](NodeT, NodeT, EdgeWeightT, edgeid eid) {
                EXPECT_TRUE(incidentColors.insert(colors[eid]).second);
            });
        });
        for (edgeid eid = 0; eid < colors.size(); ++eid) {
            if (!liveEdges[eid]) {
                EXPECT_EQ(colors[eid], none);
            }
        }
    };

    for (const bool weighted : {false, true}) {
        // A clique has more edges than nodes; node 6 remains isolated.
        GraphT G(7, weighted);
        for (NodeT u = 0; u < 6; ++u) {
            for (NodeT v = u + 1; v < 6; ++v) {
                G.addEdge(u, v, EdgeWeightT{2});
            }
        }
        G.indexEdges();
        checkColoring(G);
        // Preserve holes in both the node and edge ID spaces.
        G.removeEdge(0, 1);
        G.removeNode(2);
        checkColoring(G);

        GraphT star(6, weighted);
        for (NodeT v = 1; v < 6; ++v) {
            star.addEdge(0, v, EdgeWeightT{3});
        }
        star.indexEdges();
        checkColoring(star);
        const auto colors = GraphTools::greedyEdgeColoring(star);
        EXPECT_THAT(colors, testing::UnorderedElementsAre(0, 1, 2, 3, 4));

        GraphT matching(6, weighted);
        matching.addEdge(0, 1);
        matching.addEdge(2, 3);
        matching.indexEdges();
        checkColoring(matching);
        EXPECT_THAT(GraphTools::greedyEdgeColoring(matching), testing::ElementsAre(0, 0));
        matching.removeEdge(0, 1);
        matching.removeEdge(2, 3);
        EXPECT_THAT(GraphTools::greedyEdgeColoring(matching), testing::ElementsAre(none, none));
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSizeOfEmptyGraphs) {
    using GraphT = typename TestFixture::GraphT;
    static_assert(std::is_same_v<decltype(GraphTools::size(std::declval<const GraphT &>())),
                                 std::pair<count, count>>);
    static_assert(noexcept(GraphTools::size(std::declval<const GraphT &>())));
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            const GraphT empty(0, weighted, directed);
            const GraphT isolated(5, weighted, directed);
            EXPECT_EQ(GraphTools::size(empty), (std::pair<count, count>{0, 0}));
            EXPECT_EQ(GraphTools::size(isolated), (std::pair<count, count>{5, 0}));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSizeAfterUpdates) {
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            typename TestFixture::GraphT G(6, weighted, directed);
            G.addEdge(1, 2);
            G.addEdge(2, 3);
            G.addEdge(3, 3);
            EXPECT_EQ(GraphTools::size(G), (std::pair<count, count>{6, 3}));
            G.removeEdge(1, 2);
            EXPECT_EQ(GraphTools::size(G), (std::pair<count, count>{6, 2}));
            G.removeNode(2);
            G.removeNode(0);
            EXPECT_EQ(GraphTools::size(G), (std::pair<count, count>{4, 1}));
            G.restoreNode(2);
            const auto newNode = G.addNode();
            G.addEdge(newNode, 3);
            EXPECT_EQ(GraphTools::size(G), (std::pair<count, count>{6, 2}));
            G.removeNode(3);
            EXPECT_EQ(GraphTools::size(G), (std::pair<count, count>{5, 0}));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSizeEdgeCountExceedsUint16) {
    using NodeT = typename TestFixture::NodeT;
    constexpr NodeT n = 257;
    typename TestFixture::GraphT G(n, false, true);
    for (NodeT u = 0; u < n; ++u) {
        for (NodeT v = 0; v < n; ++v) {
            if (u != v)
                G.addEdge(u, v);
        }
    }
    // 65,792 edges cannot be represented by the uint16_t node type.
    EXPECT_EQ(GraphTools::size(G), (std::pair<count, count>{257, 65792}));
}

TYPED_TEST(GraphToolsTypedGTest, testGraphConversions) {
    using GraphT = typename TestFixture::GraphT;
    GraphT G(5, true, true);
    G.removeNode(1);
    G.addEdge(0, 3, 2);
    G.addEdge(3, 3, 4);
    G.indexEdges();

    const auto undirected = GraphTools::toUndirected(G);

    EXPECT_FALSE(undirected.isDirected());
    EXPECT_TRUE(undirected.isWeighted());
    EXPECT_EQ(undirected.numberOfEdges(), 2);
    EXPECT_EQ(undirected.weight(0, 3), 2);
    EXPECT_EQ(undirected.weight(3, 3), 4);
    EXPECT_FALSE(undirected.hasNode(1));

    const auto unweighted = GraphTools::toUnweighted(G);
    EXPECT_FALSE(unweighted.isWeighted());
    EXPECT_TRUE(unweighted.isDirected());
    EXPECT_EQ(unweighted.edgeId(0, 3), G.edgeId(0, 3));
    const auto weighted = GraphTools::toWeighted(unweighted);
    EXPECT_TRUE(weighted.isWeighted());
    EXPECT_EQ(weighted.weight(0, 3), 1);
    EXPECT_EQ(weighted.edgeId(0, 3), G.edgeId(0, 3));
    EXPECT_FALSE(weighted.hasNode(1));
}

TYPED_TEST(GraphToolsTypedGTest, testTranspose) {
    using GraphT = typename TestFixture::GraphT;
    GraphT G(5, true, true);
    G.removeNode(1);
    G.addEdge(0, 3, 7);
    G.addEdge(3, 3, 4);
    G.indexEdges();
    const auto reversed = GraphTools::transpose(G);
    EXPECT_TRUE(reversed.hasEdge(3, 0));
    EXPECT_FALSE(reversed.hasEdge(0, 3));
    EXPECT_EQ(reversed.weight(3, 0), 7);
    EXPECT_EQ(reversed.edgeId(3, 0), G.edgeId(0, 3));
    EXPECT_EQ(reversed.numberOfSelfLoops(), 1);
    EXPECT_FALSE(reversed.hasNode(1));
    EXPECT_THAT([]() -> void { GraphTools::transpose(GraphT(2)); },
                testing::ThrowsMessage<std::runtime_error>(
                    testing::HasSubstr("transpose of an undirected graph")));
}

TYPED_TEST(GraphToolsTypedGTest, testAppendAndMerge) {
    using GraphT = typename TestFixture::GraphT;
    GraphT source(4, true, true);
    source.removeNode(2);
    source.addEdge(0, 1, 7);
    source.addEdge(3, 0, 9);

    GraphT appended(2, true, true);
    GraphTools::append(appended, source);
    EXPECT_EQ(appended.numberOfNodes(), 5);
    EXPECT_EQ(appended.numberOfEdges(), 2);
    EXPECT_EQ(appended.weight(2, 3), 7);
    EXPECT_EQ(appended.weight(4, 2), 9);

    GraphT merged(2, true, true);
    merged.addEdge(0, 1, 4);
    GraphTools::merge(merged, source);
    EXPECT_EQ(merged.numberOfNodes(), 3);
    EXPECT_FALSE(merged.hasNode(2));
    EXPECT_EQ(merged.numberOfEdges(), 2);
    EXPECT_EQ(merged.weight(0, 1), 4);
    EXPECT_EQ(merged.weight(3, 0), 9);
}

TYPED_TEST(GraphToolsTypedGTest, testRemappedGraph) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    const std::unordered_map<NodeT, NodeT> mapping{{1, 2}, {3, 0}, {5, 3}, {7, 1}};
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(8, weighted, directed);
            for (const NodeT u : std::array<NodeT, 4>{0, 2, 4, 6})
                G.removeNode(u);
            G.addEdge(1, 3, 11);
            G.addEdge(3, 5, 17);
            G.addEdge(5, 1, 23);
            G.addEdge(5, 5, 29);
            G.indexEdges();
            for (const bool preallocate : {false, true}) {
                const auto remapped = GraphTools::getRemappedGraph(
                    G, 4, [&](NodeT u) { return mapping.at(u); }, preallocate);
                static_assert(std::is_same_v<decltype(remapped), const GraphT>);
                EXPECT_EQ(remapped.numberOfNodes(), 4);
                EXPECT_EQ(remapped.upperNodeIdBound(), 4);
                EXPECT_EQ(remapped.numberOfEdges(), 4);
                EXPECT_EQ(remapped.isDirected(), directed);
                EXPECT_EQ(remapped.isWeighted(), weighted);
                EXPECT_EQ(remapped.degree(mapping.at(7)), 0);
                for (const auto &[u, mappedU] : mapping) {
                    for (const auto &[v, mappedV] : mapping) {
                        ASSERT_EQ(remapped.hasEdge(mappedU, mappedV), G.hasEdge(u, v));
                        if (G.hasEdge(u, v)) {
                            EXPECT_EQ(remapped.weight(mappedU, mappedV), G.weight(u, v));
                        }
                    }
                }
            }
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRemappedGraphWithSkippedNodes) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    const std::unordered_map<NodeT, NodeT> mapping{{0, 1}, {3, 0}, {4, 2}};
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(5, weighted, directed);
            G.removeNode(1);
            G.addEdge(0, 2, 7);
            G.addEdge(2, 3, 11);
            G.addEdge(0, 3, 17);
            G.addEdge(4, 4, 19);
            G.indexEdges();
            for (const bool preallocate : {false, true}) {
                // at() also verifies that the mapper never receives a skipped or deleted node.
                const auto remapped = GraphTools::getRemappedGraph(
                    G, 3, [&](NodeT u) { return mapping.at(u); }, [](NodeT u) { return u == 2; },
                    preallocate);
                static_assert(std::is_same_v<decltype(remapped), const GraphT>);
                EXPECT_EQ(remapped.numberOfNodes(), 3);
                EXPECT_EQ(remapped.upperNodeIdBound(), 3);
                EXPECT_EQ(remapped.numberOfEdges(), 2);
                EXPECT_EQ(remapped.isDirected(), directed);
                EXPECT_EQ(remapped.isWeighted(), weighted);
                EXPECT_EQ(remapped.weight(1, 0), G.weight(0, 3));
                EXPECT_EQ(remapped.weight(2, 2), G.weight(4, 4));
            }
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testCompactedGraph) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    const std::unordered_map<NodeT, NodeT> mapping{{1, 2}, {3, 0}, {5, 3}, {7, 1}};
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(8, weighted, directed);
            for (const NodeT u : std::array<NodeT, 4>{0, 2, 4, 6})
                G.removeNode(u);
            G.addEdge(1, 3, 11);
            G.addEdge(3, 5, 17);
            G.addEdge(5, 1, 23);
            G.addEdge(5, 5, 29);
            G.indexEdges();
            const auto compacted = GraphTools::getCompactedGraph(G, mapping);
            static_assert(std::is_same_v<decltype(compacted), const GraphT>);
            EXPECT_EQ(compacted.numberOfNodes(), 4);
            EXPECT_EQ(compacted.upperNodeIdBound(), 4);
            EXPECT_EQ(compacted.numberOfEdges(), 4);
            EXPECT_EQ(compacted.isDirected(), directed);
            EXPECT_EQ(compacted.isWeighted(), weighted);
            EXPECT_EQ(compacted.degree(mapping.at(7)), 0);
            for (const auto &[u, mappedU] : mapping) {
                for (const auto &[v, mappedV] : mapping) {
                    ASSERT_EQ(compacted.hasEdge(mappedU, mappedV), G.hasEdge(u, v));
                    if (G.hasEdge(u, v)) {
                        EXPECT_EQ(compacted.weight(mappedU, mappedV), G.weight(u, v));
                    }
                }
            }
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRemappedAndCompactedEmptyGraphs) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    const std::unordered_map<NodeT, NodeT> emptyMapping;
    const auto mapper = [](NodeT) -> NodeT {
        ADD_FAILURE() << "Mapper called for an empty or fully skipped graph";
        return 0;
    };
    for (const bool directed : {false, true}) {
        for (const count n : {count{0}, count{4}}) {
            GraphT G(n, true, directed);
            if (n)
                G.addEdge(0, 3, 11);
            const auto skipped =
                GraphTools::getRemappedGraph(G, 0, mapper, [](NodeT) { return true; });
            EXPECT_EQ(skipped.numberOfNodes(), 0);
            EXPECT_EQ(skipped.numberOfEdges(), 0);
            for (NodeT u = 0; u < static_cast<NodeT>(n); ++u)
                G.removeNode(u);
            const auto remapped = GraphTools::getRemappedGraph(G, 0, mapper);
            const auto compacted = GraphTools::getCompactedGraph(G, emptyMapping);
            EXPECT_EQ(remapped.numberOfNodes(), 0);
            EXPECT_EQ(remapped.numberOfEdges(), 0);
            EXPECT_EQ(compacted.numberOfNodes(), 0);
            EXPECT_EQ(compacted.numberOfEdges(), 0);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testCopyNodes) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(8, weighted, directed);
            G.addEdge(1, 3, 2);
            G.addEdge(3, 5, 3);
            G.removeNode(0);
            G.removeNode(6);

            const auto copy = GraphTools::copyNodes(G);
            static_assert(std::is_same_v<decltype(copy), const GraphT>);
            EXPECT_EQ(copy.isDirected(), directed);
            EXPECT_EQ(copy.isWeighted(), weighted);
            EXPECT_EQ(copy.upperNodeIdBound(), G.upperNodeIdBound());
            EXPECT_EQ(copy.numberOfNodes(), G.numberOfNodes());
            EXPECT_EQ(copy.numberOfEdges(), 0);
            for (NodeT u = 0; u < G.upperNodeIdBound(); ++u)
                EXPECT_EQ(copy.hasNode(u), G.hasNode(u));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSubgraphAndNeighborsFromNodes) {
    using NodeT = typename TestFixture::NodeT;
    using GraphT = typename TestFixture::GraphT;
    const std::unordered_set<NodeT> selected{2, 5};
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(9, weighted, directed);
            G.removeNode(0);
            G.removeNode(8);
            G.addEdge(2, 3, 2);
            G.addEdge(4, 2, 3);
            G.addEdge(2, 6, 4);
            if (directed)
                G.addEdge(6, 2, 5);
            G.addEdge(2, 5, 6);
            G.addEdge(2, 2, 7);
            G.addEdge(3, 4, 8);
            G.addEdge(3, 7, 9);

            for (const bool out : {false, true}) {
                for (const bool in : {false, true}) {
                    const auto S = GraphTools::subgraphAndNeighborsFromNodes(G, selected, out, in);
                    static_assert(std::is_same_v<decltype(S), const GraphT>);
                    const bool neighbors = out || in;
                    const bool has3 = directed ? out : neighbors;
                    const bool has4 = directed ? in : neighbors;
                    EXPECT_EQ(S.isDirected(), directed);
                    EXPECT_EQ(S.isWeighted(), weighted);
                    EXPECT_EQ(S.upperNodeIdBound(), G.upperNodeIdBound());
                    EXPECT_EQ(S.numberOfNodes(), 2 + has3 + has4 + neighbors);
                    EXPECT_EQ(S.numberOfEdges(),
                              2 + has3 + has4 + (neighbors ? (directed ? 2 : 1) : 0));
                    for (NodeT u = 0; u < 9; ++u) {
                        const bool expected = u == 2 || u == 5 || (u == 3 && has3)
                                              || (u == 4 && has4) || (u == 6 && neighbors);
                        EXPECT_EQ(S.hasNode(u), expected);
                    }
                    EXPECT_EQ(S.weight(2, 5), G.weight(2, 5));
                    EXPECT_EQ(S.weight(2, 2), G.weight(2, 2));
                    if (has3) {
                        EXPECT_EQ(S.weight(2, 3), G.weight(2, 3));
                    }
                    if (has4) {
                        EXPECT_EQ(S.weight(4, 2), G.weight(4, 2));
                    }
                    if (neighbors) {
                        {
                            EXPECT_EQ(S.weight(2, 6), G.weight(2, 6));
                        }
                        if (directed) {
                            EXPECT_EQ(S.weight(6, 2), G.weight(6, 2));
                        }
                    }
                    if (has3 && has4) {
                        EXPECT_FALSE(S.hasEdge(3, 4));
                    }
                }
            }
            const auto defaults = GraphTools::subgraphAndNeighborsFromNodes(G, selected);
            EXPECT_EQ(defaults.numberOfNodes(), 2);
            EXPECT_EQ(defaults.numberOfEdges(), 2);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSubgraphAndNeighborsEmptySelection) {
    using NodeT = typename TestFixture::NodeT;
    using GraphT = typename TestFixture::GraphT;
    const std::unordered_set<NodeT> selected;
    for (const bool directed : {false, true}) {
        for (const count n : {count{0}, count{4}}) {
            GraphT G(n, true, directed);
            if (n)
                G.addEdge(1, 2, 3);
            for (const bool out : {false, true}) {
                for (const bool in : {false, true}) {
                    const auto S = GraphTools::subgraphAndNeighborsFromNodes(G, selected, out, in);
                    EXPECT_EQ(S.numberOfNodes(), 0);
                    EXPECT_EQ(S.numberOfEdges(), 0);
                    EXPECT_EQ(S.upperNodeIdBound(), G.upperNodeIdBound());
                }
            }
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSubgraphFromNodes) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    const std::vector<NodeT> selected{1, 3, 5};
    const std::unordered_set<NodeT> selectedSet(selected.begin(), selected.end());

    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            GraphT G(8, weighted, directed);
            G.removeNode(0);
            G.removeNode(6);
            G.addEdge(1, 3, 2);
            G.addEdge(3, 5, 3);
            G.addEdge(5, 5, 4);
            G.addEdge(1, 2, 5);
            G.addEdge(4, 3, 6);

            const auto preserved = GraphTools::subgraphFromNodes(G, selectedSet);
            static_assert(std::is_same_v<decltype(preserved), const GraphT>);
            EXPECT_EQ(preserved.isDirected(), directed);
            EXPECT_EQ(preserved.isWeighted(), weighted);
            EXPECT_EQ(preserved.upperNodeIdBound(), G.upperNodeIdBound());
            EXPECT_EQ(preserved.numberOfNodes(), selected.size());
            EXPECT_EQ(preserved.numberOfEdges(), 3);
            for (NodeT u = 0; u < G.upperNodeIdBound(); ++u)
                EXPECT_EQ(preserved.hasNode(u), selectedSet.contains(u));
            EXPECT_EQ(preserved.weight(1, 3), G.weight(1, 3));
            EXPECT_EQ(preserved.weight(3, 5), G.weight(3, 5));
            EXPECT_EQ(preserved.weight(5, 5), G.weight(5, 5));

            const auto compact =
                GraphTools::subgraphFromNodes(G, selected.begin(), selected.end(), true);
            static_assert(std::is_same_v<decltype(compact), const GraphT>);
            EXPECT_EQ(compact.isDirected(), directed);
            EXPECT_EQ(compact.isWeighted(), weighted);
            EXPECT_EQ(compact.upperNodeIdBound(), selected.size());
            EXPECT_EQ(compact.numberOfNodes(), selected.size());
            EXPECT_EQ(compact.numberOfEdges(), 3);
            EXPECT_EQ(compact.weight(0, 1), G.weight(1, 3));
            EXPECT_EQ(compact.weight(1, 2), G.weight(3, 5));
            EXPECT_EQ(compact.weight(2, 2), G.weight(5, 5));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testDegreesOfEmptyGraphs) {
    for (const bool directed : {false, true}) {
        for (const count n : {count{0}, count{4}}) {
            const typename TestFixture::GraphT G(n, true, directed);
            EXPECT_EQ(GraphTools::maxDegree(G), 0);
            EXPECT_EQ(GraphTools::maxInDegree(G), 0);
            EXPECT_EQ(GraphTools::maxWeightedDegree(G), 0);
            EXPECT_EQ(GraphTools::maxWeightedInDegree(G), 0);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testDensityAndVolumeOfEmptyGraphs) {
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        for (const count n : {count{0}, count{1}, count{4}}) {
            typename TestFixture::GraphT G(n, true, directed);
            const std::array<NodeT, 0> empty{};
            EXPECT_EQ(GraphTools::density(G), 0);
            EXPECT_EQ(GraphTools::volume(G), 0);
            EXPECT_EQ(GraphTools::volume(G, empty.begin(), empty.end()), 0);
            EXPECT_EQ(GraphTools::inVolume(G, empty.begin(), empty.end()), 0);
            for (NodeT u = 0; u < static_cast<NodeT>(n); ++u)
                G.removeNode(u);
            EXPECT_EQ(GraphTools::density(G), 0);
            EXPECT_EQ(GraphTools::volume(G), 0);
            EXPECT_EQ(GraphTools::volume(G, G.nodeRange().begin(), G.nodeRange().end()), 0);
            EXPECT_EQ(GraphTools::inVolume(G, G.nodeRange().begin(), G.nodeRange().end()), 0);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testDensityIgnoresWeightsSelfLoopsAndDeletedNodes) {
    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            typename TestFixture::GraphT G(6, weighted, directed);
            G.removeNode(0);
            G.removeNode(5);
            G.addEdge(1, 2, 10);
            G.addEdge(1, 3, 20);
            G.addEdge(3, 3, 30);
            static_assert(std::is_same_v<decltype(GraphTools::density(G)), double>);
            EXPECT_DOUBLE_EQ(GraphTools::density(G), directed ? 1.0 / 6 : 1.0 / 3);
            G.removeNode(4);
            EXPECT_DOUBLE_EQ(GraphTools::density(G), directed ? 1.0 / 3 : 2.0 / 3);
            G.addEdge(2, 3, 40);
            EXPECT_DOUBLE_EQ(GraphTools::density(G), directed ? 0.5 : 1.0);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testDirectedVolumes) {
    using NodeT = typename TestFixture::NodeT;
    using WeightSumT = std::common_type_t<typename TestFixture::EdgeWeightT, double>;
    const std::array<NodeT, 2> subset{1, 2};
    const std::array<NodeT, 2> complement{3, 4};
    for (const bool weighted : {false, true}) {
        typename TestFixture::GraphT G(6, weighted, true);
        G.removeNode(0);
        G.removeNode(5);
        G.addEdge(1, 2, 200);
        G.addEdge(1, 3, 100);
        G.addEdge(4, 1, 50);
        G.addEdge(2, 2, 150);

        static_assert(std::is_same_v<decltype(GraphTools::volume(G)), WeightSumT>);
        static_assert(std::is_same_v<decltype(GraphTools::volume(G, subset.begin(), subset.end())),
                                     WeightSumT>);
        static_assert(
            std::is_same_v<decltype(GraphTools::inVolume(G, subset.begin(), subset.end())),
                           WeightSumT>);
        EXPECT_EQ(GraphTools::volume(G), weighted ? 500 : 4);
        EXPECT_EQ(GraphTools::volume(G, subset.begin(), subset.end()), weighted ? 450 : 3);
        EXPECT_EQ(GraphTools::inVolume(G, subset.begin(), subset.end()), weighted ? 400 : 3);
        EXPECT_EQ(GraphTools::volume(G, complement.begin(), complement.end()), weighted ? 50 : 1);
        EXPECT_EQ(GraphTools::inVolume(G, complement.begin(), complement.end()),
                  weighted ? 100 : 1);
        EXPECT_EQ(GraphTools::volume(G, G.nodeRange().begin(), G.nodeRange().end()),
                  GraphTools::volume(G));
        EXPECT_EQ(GraphTools::inVolume(G, G.nodeRange().begin(), G.nodeRange().end()),
                  GraphTools::volume(G));
        EXPECT_EQ(GraphTools::volume(G, subset.begin(), subset.begin()), 0);
        EXPECT_EQ(GraphTools::inVolume(G, subset.begin(), subset.begin()), 0);
    }
}

TYPED_TEST(GraphToolsTypedGTest, testUndirectedVolumesCountSelfLoopsTwice) {
    using NodeT = typename TestFixture::NodeT;
    const std::array<NodeT, 2> subset{1, 2};
    for (const bool weighted : {false, true}) {
        typename TestFixture::GraphT G(6, weighted);
        G.removeNode(0);
        G.removeNode(5);
        G.addEdge(1, 2, 200);
        G.addEdge(1, 3, 100);
        G.addEdge(4, 1, 50);
        G.addEdge(2, 2, 150);

        // Both the weight sum and individual weighted degrees exceed uint8_t's range.
        EXPECT_EQ(GraphTools::volume(G), weighted ? 1000 : 8);
        EXPECT_EQ(GraphTools::volume(G, subset.begin(), subset.end()), weighted ? 850 : 6);
        EXPECT_EQ(GraphTools::inVolume(G, subset.begin(), subset.end()), weighted ? 850 : 6);
        EXPECT_EQ(GraphTools::volume(G, G.nodeRange().begin(), G.nodeRange().end()),
                  GraphTools::volume(G));
        EXPECT_EQ(GraphTools::inVolume(G, G.nodeRange().begin(), G.nodeRange().end()),
                  GraphTools::volume(G));
    }
}

TYPED_TEST(GraphToolsTypedGTest, testSingletonSelfLoopVolumeAndDensity) {
    using NodeT = typename TestFixture::NodeT;
    const std::array<NodeT, 1> nodes{0};
    for (const bool directed : {false, true}) {
        typename TestFixture::GraphT G(1, true, directed);
        G.addEdge(0, 0, 200);
        const auto expected = directed ? 200 : 400;
        EXPECT_EQ(GraphTools::density(G), 0);
        EXPECT_EQ(GraphTools::volume(G), expected);
        EXPECT_EQ(GraphTools::volume(G, nodes.begin(), nodes.end()), expected);
        EXPECT_EQ(GraphTools::inVolume(G, nodes.begin(), nodes.end()), expected);
    }
}

TYPED_TEST(GraphToolsTypedGTest, testFractionalVolumes) {
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using NodeT = typename TestFixture::NodeT;
    if constexpr (std::is_floating_point_v<EdgeWeightT>) {
        typename TestFixture::GraphT G(2, true, true);
        G.addEdge(0, 1, EdgeWeightT{0.25});
        G.addEdge(1, 1, EdgeWeightT{0.5});
        const std::array<NodeT, 1> subset{1};
        EXPECT_EQ(GraphTools::volume(G), 0.75);
        EXPECT_EQ(GraphTools::volume(G, subset.begin(), subset.end()), 0.5);
        EXPECT_EQ(GraphTools::inVolume(G, subset.begin(), subset.end()), 0.75);
    }
}

TEST(GraphToolsVolumeGTest, testLongDoublePrecision) {
    AdjListGraph<uint32_t, long double> G(2, true, true);
    const long double weight = 1.0L + std::numeric_limits<long double>::epsilon();
    G.addEdge(0, 1, weight);
    const std::array<uint32_t, 2> nodes{0, 1};
    static_assert(std::is_same_v<decltype(GraphTools::volume(G)), long double>);
    static_assert(
        std::is_same_v<decltype(GraphTools::volume(G, nodes.begin(), nodes.end())), long double>);
    static_assert(
        std::is_same_v<decltype(GraphTools::inVolume(G, nodes.begin(), nodes.end())), long double>);
    EXPECT_EQ(GraphTools::volume(G), weight);
    EXPECT_EQ(GraphTools::volume(G, nodes.begin(), nodes.end()), weight);
    EXPECT_EQ(GraphTools::inVolume(G, nodes.begin(), nodes.end()), weight);
}

TYPED_TEST(GraphToolsTypedGTest, testDirectedDegrees) {
    typename TestFixture::GraphT G(6, true, true);
    G.addEdge(0, 1, 2);
    G.addEdge(0, 2, 3);
    G.addEdge(1, 2, 4);
    G.addEdge(3, 2, 5);
    G.addEdge(4, 0, 1);

    EXPECT_EQ(GraphTools::maxDegree(G), 2);
    EXPECT_EQ(GraphTools::maxInDegree(G), 3);
    // Equal node/weight types require the deferred AdjListGraph callback fix.
    if constexpr (!std::is_same_v<typename TestFixture::NodeT, typename TestFixture::EdgeWeightT>) {
        EXPECT_EQ(GraphTools::maxWeightedDegree(G), 5);
        EXPECT_EQ(GraphTools::maxWeightedInDegree(G), 12);
    }
}

TYPED_TEST(GraphToolsTypedGTest, testUndirectedDegreesAndSelfLoops) {
    for (const bool weighted : {false, true}) {
        typename TestFixture::GraphT G(4, weighted);
        G.addEdge(0, 1, 2);
        G.addEdge(0, 2, 3);
        G.addEdge(0, 0, 4);
        EXPECT_EQ(GraphTools::maxDegree(G), 3);
        EXPECT_EQ(GraphTools::maxInDegree(G), 3);
        if constexpr (!std::is_same_v<typename TestFixture::NodeT,
                                      typename TestFixture::EdgeWeightT>) {
            EXPECT_EQ(GraphTools::maxWeightedDegree(G), weighted ? 9 : 3);
            EXPECT_EQ(GraphTools::maxWeightedInDegree(G), weighted ? 9 : 3);
        } else if (!weighted) {
            EXPECT_EQ(GraphTools::maxWeightedDegree(G), 3);
            EXPECT_EQ(GraphTools::maxWeightedInDegree(G), 3);
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testFractionalWeightedDegrees) {
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    if constexpr (std::is_floating_point_v<EdgeWeightT>) {
        typename TestFixture::GraphT G(3, true, true);
        G.addEdge(0, 1, EdgeWeightT{0.25});
        G.addEdge(0, 2, EdgeWeightT{0.5});
        G.addEdge(1, 2, EdgeWeightT{1.25});
        EXPECT_EQ(GraphTools::maxWeightedDegree(G), EdgeWeightT{1.25});
        EXPECT_EQ(GraphTools::maxWeightedInDegree(G), EdgeWeightT{1.75});
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRandomNodeEmptyAndSingleton) {
    using NodeT = typename TestFixture::NodeT;
    typename TestFixture::GraphT G(8);
    for (NodeT u = 0; u < 7; ++u)
        G.removeNode(u);
    for (count i = 0; i < 20; ++i) {
        const auto sampled = GraphTools::randomNode(G);
        static_assert(std::is_same_v<decltype(sampled), const NodeT>);
        EXPECT_EQ(sampled, 7);
    }
    G.removeNode(7);
    EXPECT_EQ(GraphTools::randomNode(G), NullNodeId<NodeT>);
    EXPECT_EQ(GraphTools::randomNode(typename TestFixture::GraphT{}), NullNodeId<NodeT>);
}

TYPED_TEST(GraphToolsTypedGTest, testRandomNodeWithDeletedNodes) {
    using NodeT = typename TestFixture::NodeT;
    typename TestFixture::GraphT G(16);
    for (NodeT u = 0; u < 16; ++u) {
        if (u != 1 && u != 7 && u != 14)
            G.removeNode(u);
    }
    Aux::Random::setSeed(42, false);
    std::array<count, 16> draws{};
    for (count i = 0; i < 10000; ++i) {
        const auto sampled = GraphTools::randomNode(G);
        ASSERT_TRUE(G.hasNode(sampled));
        ++draws[sampled];
    }
    for (const NodeT u : G.nodeRange())
        EXPECT_NEAR(static_cast<double>(draws[u]) / 10000, 1.0 / 3, 0.025);
}

TYPED_TEST(GraphToolsTypedGTest, testRandomNodesSampling) {
    using NodeT = typename TestFixture::NodeT;
    typename TestFixture::GraphT G(4);
    Aux::Random::setSeed(42, false);
    // Exercise no sampling, direct sampling, complement sampling, and copying all nodes.
    for (const count n : {count{0}, count{1}, count{2}, count{3}, count{4}}) {
        const auto sampled = GraphTools::randomNodes(G, n);
        static_assert(std::is_same_v<decltype(sampled), const std::vector<NodeT>>);
        EXPECT_EQ(sampled.size(), n);
        const std::unordered_set<NodeT> unique(sampled.begin(), sampled.end());
        EXPECT_EQ(unique.size(), n);
        for (const NodeT u : sampled)
            EXPECT_TRUE(G.hasNode(u));
    }
    EXPECT_THAT(GraphTools::randomNodes(typename TestFixture::GraphT{}, 0), testing::IsEmpty());
    for (const NodeT u : std::vector<NodeT>{0, 1, 2, 3})
        G.removeNode(u);
    EXPECT_THAT(GraphTools::randomNodes(G, 0), testing::IsEmpty());
}

TYPED_TEST(GraphToolsTypedGTest, testRandomNeighbor) {
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        typename TestFixture::GraphT G(16, false, directed);
        G.removeNode(0);
        G.addEdge(1, 7);
        G.addEdge(7, 14);
        G.addEdge(7, 7);
        EXPECT_EQ(GraphTools::randomNeighbor(G, NodeT{4}), NullNodeId<NodeT>);
        EXPECT_EQ(GraphTools::randomNeighbor(G, NodeT{1}), 7);
        Aux::Random::setSeed(42, false);
        for (count i = 0; i < 100; ++i) {
            const auto sampled = GraphTools::randomNeighbor(G, NodeT{7});
            static_assert(std::is_same_v<decltype(sampled), const NodeT>);
            ASSERT_TRUE(G.hasEdge(7, sampled));
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRandomEdgesEmptyGraph) {
    using NodeT = typename TestFixture::NodeT;
    for (const bool directed : {false, true}) {
        const typename TestFixture::GraphT empty(0, false, directed);
        EXPECT_THAT(GraphTools::randomEdges(empty, 0), testing::IsEmpty());
        EXPECT_THAT([&]() -> void { GraphTools::randomEdges(empty, 1); },
                    testing::ThrowsMessage<std::runtime_error>(
                        testing::HasSubstr("no edges to sample from")));

        typename TestFixture::GraphT G(8, false, directed);
        EXPECT_THAT(GraphTools::randomEdges(G, 0), testing::IsEmpty());
        EXPECT_THAT([&]() -> void { GraphTools::randomEdges(G, 1); },
                    testing::ThrowsMessage<std::runtime_error>(
                        testing::HasSubstr("no edges to sample from")));
        for (NodeT u = 0; u < 8; ++u)
            G.removeNode(u);
        EXPECT_THAT(GraphTools::randomEdges(G, 0), testing::IsEmpty());
        EXPECT_THAT([&]() -> void { GraphTools::randomEdges(G, 1); },
                    testing::ThrowsMessage<std::runtime_error>(
                        testing::HasSubstr("no edges to sample from")));
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRandomEdgesSampleWithReplacement) {
    using NodeT = typename TestFixture::NodeT;
    using Edge = std::pair<NodeT, NodeT>;
    for (const bool directed : {false, true}) {
        for (const bool selfLoop : {false, true}) {
            typename TestFixture::GraphT G(16, true, directed);
            G.removeNode(0);
            G.removeNode(15);
            const NodeT target = selfLoop ? 14 : 2;
            G.addEdge(14, target, 5);
            const Edge expected = directed ? Edge{14, target} : Edge{target, 14};

            EXPECT_THAT(GraphTools::randomEdges(G, 0), testing::IsEmpty());
            for (const count n : {count{1}, count{17}}) {
                const auto edges = GraphTools::randomEdges(G, n);
                static_assert(std::is_same_v<decltype(edges), const std::vector<Edge>>);
                ASSERT_EQ(edges.size(), n);
                for (const Edge &edge : edges)
                    EXPECT_EQ(edge, expected);
            }
        }
    }
}

TYPED_TEST(GraphToolsTypedGTest, testRandomEdgesUniformWithDeletedNodesAndSelfLoops) {
    using NodeT = typename TestFixture::NodeT;
    using Edge = std::pair<NodeT, NodeT>;
    constexpr count samples = 20000;
    const std::array<Edge, 4> canonicalEdges{Edge{1, 14}, Edge{7, 14}, Edge{1, 7}, Edge{7, 7}};

    for (const bool directed : {false, true}) {
        for (const bool weighted : {false, true}) {
            typename TestFixture::GraphT G(16, weighted, directed);
            G.removeNode(0);
            G.removeNode(3);
            G.removeNode(15);
            // Different weights and source degrees must not bias edge selection.
            G.addEdge(1, 14, 1);
            G.addEdge(14, 7, 3);
            G.addEdge(7, 1, 2);
            G.addEdge(7, 7, 4);

            Aux::Random::setSeed(42, false);
            const auto edges = GraphTools::randomEdges(G, samples);
            ASSERT_EQ(edges.size(), samples);
            std::array<count, 4> draws{};
            for (const auto &[u, v] : edges) {
                ASSERT_TRUE(G.hasEdge(u, v));
                if (!directed) {
                    EXPECT_LE(u, v);
                }
                const Edge canonical{std::min(u, v), std::max(u, v)};
                const auto it = std::ranges::find(canonicalEdges, canonical);
                ASSERT_NE(it, canonicalEdges.end());
                ++draws[static_cast<std::size_t>(it - canonicalEdges.begin())];
            }
            for (const count drawn : draws)
                EXPECT_NEAR(static_cast<double>(drawn) / samples, 0.25, 0.015);
        }
    }
}

template <class NodeT>
class GraphToolsRandomEdgeGTest : public testing::Test {};

using RandomEdgeNodeTypes = testing::Types<int, uint16_t, uint32_t, uint64_t>;
TYPED_TEST_SUITE(GraphToolsRandomEdgeGTest, RandomEdgeNodeTypes);

TYPED_TEST(GraphToolsRandomEdgeGTest, testEmptyGraph) {
    const AdjListGraph<TypeParam, double> G(4);
    EXPECT_THAT(
        [&]() -> void { GraphTools::randomEdge(G); },
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("graph has no edges")));
    EXPECT_THAT(
        [&]() -> void { GraphTools::randomEdge(G, true); },
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("graph has no edges")));
}

TYPED_TEST(GraphToolsRandomEdgeGTest, testSelfLoops) {
    for (const bool directed : {false, true}) {
        AdjListGraph<TypeParam, double> G(16, true, directed);
        G.addEdge(1, 14);
        G.addEdge(7, 7);
        G.addEdge(14, 4);

        for (const bool uniform : {false, true}) {
            Aux::Random::setSeed(1, false);
            std::array<bool, 3> seen{};
            for (count i = 0; i < 1000; ++i) {
                const auto edge = GraphTools::randomEdge(G, uniform);
                static_assert(
                    std::is_same_v<decltype(edge), const std::pair<TypeParam, TypeParam>>);
                ASSERT_TRUE(G.hasEdge(edge.first, edge.second));
                if (edge.first == 7 && edge.second == 7)
                    seen[0] = true;
                else if ((edge.first == 1 && edge.second == 14)
                         || (!directed && edge.first == 14 && edge.second == 1))
                    seen[1] = true;
                else
                    seen[2] = true;
            }
            EXPECT_TRUE(seen[0]);
            EXPECT_TRUE(seen[1]);
            EXPECT_TRUE(seen[2]);
        }
    }
}

TEST_P(GraphToolsGTest, testRandomEdges) {
    Aux::Random::setSeed(1, false);
    // we only test the uniform version
    constexpr count n = 4;
    constexpr count m = 5;
    constexpr count samples = 100000;
    constexpr double maxAbsoluteError = 0.005;

    Graph G(n, weighted(), directed());
    G.addEdge(0, 1); // 0 * 1 = 0
    G.addEdge(1, 2); // 1 * 2 = 2
    G.addEdge(3, 2); // 3 * 2 = 1 (mod 5)
    G.addEdge(2, 2); // 2 * 2 = 4
    G.addEdge(3, 1); // 3 * 1 = 3
    ASSERT_EQ(m, G.numberOfEdges());

    std::vector<count> drawCounts(m, 0);
    for (const auto &e : GraphTools::randomEdges(G, samples)) {
        const auto id = (e.first * e.second) % 5;
        ++drawCounts[id];
    }
    for (node id = 0; id < m; id++) {
        const double p = static_cast<double>(drawCounts[id]) / static_cast<double>(samples);
        ASSERT_NEAR(1.0 / static_cast<double>(m), p, maxAbsoluteError);
    }
}

TEST_P(GraphToolsGTest, testGetContinuousOnContinuous) {
    Graph G(10, weighted(), directed());
    auto nodeIds = GraphTools::getContinuousNodeIds(G);
    std::unordered_map<node, node> reference = {{0, 0}, {1, 1}, {2, 2}, {3, 3}, {4, 4},
                                                {5, 5}, {6, 6}, {7, 7}, {8, 8}, {9, 9}};
    EXPECT_EQ(reference, nodeIds);
}

TEST_P(GraphToolsGTest, testGetContinuousOnDeletedNodes1) {
    Graph G(10, weighted(), directed());
    G.removeNode(0);
    G.removeNode(1);
    G.removeNode(2);
    G.removeNode(3);
    G.removeNode(4);
    auto nodeIds = GraphTools::getContinuousNodeIds(G);
    std::unordered_map<node, node> reference = {{5, 0}, {6, 1}, {7, 2}, {8, 3}, {9, 4}};
    EXPECT_EQ(reference, nodeIds);
}

TEST_P(GraphToolsGTest, testGetContinuousOnDeletedNodes2) {
    Graph G(10, weighted(), directed());
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    auto nodeIds = GraphTools::getContinuousNodeIds(G);
    std::unordered_map<node, node> reference = {{1, 0}, {3, 1}, {5, 2}, {7, 3}, {9, 4}};
    EXPECT_EQ(reference, nodeIds);
}

TEST_F(GraphToolsGTest, testGetCompactedGraphUndirectedUnweighted1) {
    Graph G(10, false, false);
    G.addEdge(0, 1);
    G.addEdge(2, 1);
    G.addEdge(0, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 6);
    G.addEdge(4, 8);
    G.addEdge(5, 9);
    G.addEdge(3, 7);
    G.addEdge(5, 7);

    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto Gcompact = GraphTools::getCompactedGraph(G, nodeMap);

    EXPECT_EQ(G.numberOfNodes(), Gcompact.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gcompact.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gcompact.isDirected());
    EXPECT_EQ(G.isWeighted(), Gcompact.isWeighted());
    // TODOish: find a deeper test to check if the structure of the graphs are the same,
    // probably compare results of some algorithms or compare each edge with a reference node id
    // map.
}

TEST_F(GraphToolsGTest, testGetCompactedGraphUndirectedUnweighted2) {
    Graph G(10, false, false);
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    G.addEdge(1, 3);
    G.addEdge(5, 3);
    G.addEdge(7, 5);
    G.addEdge(7, 9);
    G.addEdge(1, 9);

    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto Gcompact = GraphTools::getCompactedGraph(G, nodeMap);

    EXPECT_NE(G.upperNodeIdBound(), Gcompact.upperNodeIdBound());
    EXPECT_EQ(G.numberOfNodes(), Gcompact.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gcompact.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gcompact.isDirected());
    EXPECT_EQ(G.isWeighted(), Gcompact.isWeighted());
    // TODOish: find a deeper test to check if the structure of the graphs are the same,
    // probably compare results of some algorithms or compare each edge with a reference node id
    // map.
}

TEST_F(GraphToolsGTest, testGetCompactedGraphUndirectedWeighted1) {
    Graph G(10, true, false);
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    G.addEdge(1, 3, 0.2);
    G.addEdge(5, 3, 2132.351);
    G.addEdge(7, 5, 3.14);
    G.addEdge(7, 9, 2.7);
    G.addEdge(1, 9, 0.12345);

    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto Gcompact = GraphTools::getCompactedGraph(G, nodeMap);

    EXPECT_DOUBLE_EQ(G.totalEdgeWeight(), Gcompact.totalEdgeWeight());
    EXPECT_NE(G.upperNodeIdBound(), Gcompact.upperNodeIdBound());
    EXPECT_EQ(G.numberOfNodes(), Gcompact.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gcompact.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gcompact.isDirected());
    EXPECT_EQ(G.isWeighted(), Gcompact.isWeighted());
    // TODOish: find a deeper test to check if the structure of the graphs are the same,
    // probably compare results of some algorithms or compare each edge with a reference node id
    // map.
}

TEST_F(GraphToolsGTest, testGetCompactedGraphDirectedWeighted1) {
    Graph G(10, true, true);
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    G.addEdge(1, 3, 0.2);
    G.addEdge(5, 3, 2132.351);
    G.addEdge(7, 5, 3.14);
    G.addEdge(7, 9, 2.7);
    G.addEdge(1, 9, 0.12345);

    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto Gcompact = GraphTools::getCompactedGraph(G, nodeMap);

    EXPECT_DOUBLE_EQ(G.totalEdgeWeight(), Gcompact.totalEdgeWeight());
    EXPECT_NE(G.upperNodeIdBound(), Gcompact.upperNodeIdBound());
    EXPECT_EQ(G.numberOfNodes(), Gcompact.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gcompact.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gcompact.isDirected());
    EXPECT_EQ(G.isWeighted(), Gcompact.isWeighted());
    // TODOish: find a deeper test to check if the structure of the graphs are the same,
    // probably compare results of some algorithms or compare each edge with a reference node id
    // map.
}

TEST_F(GraphToolsGTest, testGetCompactedGraphDirectedUnweighted1) {
    Graph G(10, false, true);
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    G.addEdge(1, 3);
    G.addEdge(5, 3);
    G.addEdge(7, 5);
    G.addEdge(7, 9);
    G.addEdge(1, 9);
    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto Gcompact = GraphTools::getCompactedGraph(G, nodeMap);

    EXPECT_DOUBLE_EQ(G.totalEdgeWeight(), Gcompact.totalEdgeWeight());
    EXPECT_NE(G.upperNodeIdBound(), Gcompact.upperNodeIdBound());
    EXPECT_EQ(G.numberOfNodes(), Gcompact.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gcompact.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gcompact.isDirected());
    EXPECT_EQ(G.isWeighted(), Gcompact.isWeighted());
    // TODOish: find a deeper test to check if the structure of the graphs are the same,
    // probably compare results of some algorithms or compare each edge with a reference node id
    // map.
}

TEST_P(GraphToolsGTest, testInvertedMapping) {
    Graph G(10, weighted(), directed());
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    G.addEdge(1, 3);
    G.addEdge(5, 3);
    G.addEdge(7, 5);
    G.addEdge(7, 9);
    G.addEdge(1, 9);
    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto invertedNodeMap = GraphTools::invertContinuousNodeIds(nodeMap, G);

    EXPECT_EQ(6, invertedNodeMap.size());

    std::vector<node> reference = {1, 3, 5, 7, 9, 10};
    EXPECT_EQ(reference, invertedNodeMap);
}

TEST_F(GraphToolsGTest, testRestoreGraph) {
    Graph G(10, false, true);
    G.removeNode(0);
    G.removeNode(2);
    G.removeNode(4);
    G.removeNode(6);
    G.removeNode(8);
    G.addEdge(1, 3);
    G.addEdge(5, 3);
    G.addEdge(7, 5);
    G.addEdge(7, 9);
    G.addEdge(1, 9);
    auto nodeMap = GraphTools::getContinuousNodeIds(G);
    auto invertedNodeMap = GraphTools::invertContinuousNodeIds(nodeMap, G);
    std::vector<node> reference = {1, 3, 5, 7, 9, 10};

    EXPECT_EQ(6, invertedNodeMap.size());
    EXPECT_EQ(reference, invertedNodeMap);

    auto Gcompact = GraphTools::getCompactedGraph(G, nodeMap);
    Graph Goriginal = GraphTools::restoreGraph(invertedNodeMap, Gcompact);

    EXPECT_DOUBLE_EQ(Goriginal.totalEdgeWeight(), Gcompact.totalEdgeWeight());
    EXPECT_NE(Goriginal.upperNodeIdBound(), Gcompact.upperNodeIdBound());
    EXPECT_EQ(Goriginal.numberOfNodes(), Gcompact.numberOfNodes());
    EXPECT_EQ(Goriginal.numberOfEdges(), Gcompact.numberOfEdges());
    EXPECT_EQ(Goriginal.isDirected(), Gcompact.isDirected());
    EXPECT_EQ(Goriginal.isWeighted(), Gcompact.isWeighted());
}

TEST_F(GraphToolsGTest, testAugmentedGraph) {
    Aux::Random::setSeed(42, false);
    const count n = 500;
    auto G = ErdosRenyiGenerator(n, 0.05).generate();
    node root;
    Graph augG;
    std::tie(augG, root) = GraphTools::createAugmentedGraph(G);

    EXPECT_TRUE(augG.hasNode(root));
    EXPECT_EQ(n + 1, augG.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges() + n, augG.numberOfEdges());
    EXPECT_EQ(n, augG.degree(root));

    G.parallelForNodes([&](node u) { EXPECT_TRUE(augG.hasEdge(u, root)); });
}

TEST_P(GraphToolsGTest, testGetRemappedGraph) {
    const auto n = 4;
    Graph G(n, weighted(), directed());
    for (auto i : {0, 1, 2})
        G.addEdge(i, i + 1, i);

    if (directed())
        G.addEdge(1, 1, 12);

    std::vector<node> perm(n);
    for (int i = 0; i < n; ++i)
        perm[i] = i;

    std::mt19937_64 gen;
    for (int iter = 0; iter < 10; iter++) {
        std::shuffle(perm.begin(), perm.end(), gen);
        auto G1 = GraphTools::getRemappedGraph(G, n, [&](node i) { return perm[i]; });
        ASSERT_EQ(G1.numberOfNodes(), n);
        ASSERT_EQ(G1.numberOfEdges(), G.numberOfEdges());
        ASSERT_EQ(G1.numberOfSelfLoops(), G.numberOfSelfLoops());

        for (int i = 0; i < n; ++i) {
            for (int j = 0; i < n; ++i) {
                ASSERT_EQ(G.hasEdge(i, j), G1.hasEdge(perm[i], perm[j]));
                ASSERT_EQ(G.weight(i, j), G1.weight(perm[i], perm[j]));
            }
        }
    }
}

TEST_P(GraphToolsGTest, testGetRemappedGraphWithDelete) {
    const auto n = 4;
    Graph G(n, weighted(), directed());
    for (auto i : {0, 1, 2})
        G.addEdge(i, i + 1, i);

    if (directed())
        G.addEdge(1, 1, 12);

    std::vector<node> perm(n);
    for (int i = 0; i < n; ++i)
        perm[i] = i;

    std::mt19937_64 gen;
    std::uniform_int_distribution<node> distr(0, n - 1);
    for (int iter = 0; iter < 10; iter++) {
        std::shuffle(perm.begin(), perm.end(), gen);

        const auto del = distr(gen);

        auto G1 = GraphTools::getRemappedGraph(
            G, n, [&](node i) { return perm[i]; }, [&](node i) { return i == del; });

        auto expected_num_edges = G.numberOfEdges();
        expected_num_edges -= G.degree(del);
        if (directed())
            expected_num_edges -= G.degreeIn(del);
        // do double count self-loops
        expected_num_edges += G.hasEdge(del, del);

        ASSERT_EQ(G1.numberOfNodes(), n);
        ASSERT_EQ(G1.numberOfEdges(), expected_num_edges) << " del=" << del;
        ASSERT_EQ(G1.numberOfSelfLoops(), G.numberOfSelfLoops() - G.hasEdge(del, del))
            << " del=" << del;

        for (int i = 0; i < n; ++i) {
            for (int j = 0; i < n; ++i) {
                if (i == static_cast<int>(del) || j == static_cast<int>(del)) {
                    ASSERT_FALSE(G1.hasEdge(perm[i], perm[j]))
                        << "i=" << i << " j=" << j << " del=" << del;
                } else {
                    ASSERT_EQ(G.hasEdge(i, j), G1.hasEdge(perm[i], perm[j]));
                    ASSERT_EQ(G.weight(i, j), G1.weight(perm[i], perm[j]));
                }
            }
        }
    }
}

TEST_P(GraphToolsGTest, testCopyNodes) {
    constexpr count n = 200;
    constexpr double p = 0.01;
    constexpr count nodesToDelete = 50;

    auto checkNodes = [&](const Graph &G, const Graph &GCopy) {
        EXPECT_EQ(G.isDirected(), GCopy.isDirected());
        EXPECT_EQ(G.isWeighted(), GCopy.isWeighted());
        EXPECT_EQ(G.numberOfNodes(), GCopy.numberOfNodes());
        EXPECT_EQ(GCopy.numberOfEdges(), 0);
        for (node u = 0; u < G.upperNodeIdBound(); ++u) {
            EXPECT_EQ(G.hasNode(u), GCopy.hasNode(u));
        }
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, directed()).generate();

        auto GCopy = GraphTools::copyNodes(G);
        checkNodes(G, GCopy);
        for (count i = 0; i < nodesToDelete; ++i) {
            G.removeNode(GraphTools::randomNode(G));
            GCopy = GraphTools::copyNodes(G);
            checkNodes(G, GCopy);
        }
    }
}

TEST_P(GraphToolsGTest, testSubgraphFromNodesUndirected) {
    auto G = Graph(4, weighted(), false);

    /**
     *      1
     *   /  |  \
     * 0    |    3
     *   \  |  /
     *      2
     */

    G.addEdge(0, 1, 1.0);
    G.addEdge(0, 2, 2.0);
    G.addEdge(3, 1, 4.0);
    G.addEdge(3, 2, 5.0);
    G.addEdge(1, 2, 3.0);

    std::array<bool, 2> compactOptions{{true, false}};

    for (bool compact : compactOptions) {
        std::unordered_set<node> nodes = {0};
        auto res = GraphTools::subgraphFromNodes(G, nodes.begin(), nodes.end(), compact);
        EXPECT_EQ(weighted(), res.isWeighted());
        EXPECT_FALSE(res.isDirected());
        EXPECT_EQ(res.numberOfNodes(), 1);
        EXPECT_EQ(res.numberOfEdges(), 0);
    }

    {
        std::unordered_set<node> nodes = {0};
        auto res = GraphTools::subgraphAndNeighborsFromNodes(G, nodes, true);

        EXPECT_EQ(res.numberOfNodes(), 3);
        EXPECT_EQ(res.numberOfEdges(), 2); // 0-1, 0-2, NOT 1-2

        EXPECT_DOUBLE_EQ(G.weight(0, 1), weighted() ? 1.0 : defaultEdgeWeight);
        EXPECT_DOUBLE_EQ(G.weight(0, 2), weighted() ? 2.0 : defaultEdgeWeight);
    }

    for (bool compact : compactOptions) {
        std::unordered_set<node> nodes = {0, 1};
        auto res = GraphTools::subgraphFromNodes(G, nodes.begin(), nodes.end(), compact);
        EXPECT_EQ(res.numberOfNodes(), 2);
        EXPECT_EQ(res.numberOfEdges(), 1); // 0 - 1
    }

    {
        std::unordered_set<node> nodes = {0, 1};
        auto res = GraphTools::subgraphAndNeighborsFromNodes(G, nodes, true);
        EXPECT_EQ(res.numberOfNodes(), 4);
        EXPECT_EQ(res.numberOfEdges(), 4); // 0-1, 0-2, 1-2, 1-3
    }

    G.addEdge(0, 0);

    for (bool compact : compactOptions) {
        std::unordered_set<node> nodes = {0, 1};
        auto res = GraphTools::subgraphFromNodes(G, nodes.begin(), nodes.end(), compact);
        EXPECT_EQ(res.numberOfNodes(), 2);
        EXPECT_EQ(res.numberOfEdges(), 2); // 0 - 1, 0 - 0
    }
}

TEST_P(GraphToolsGTest, testSubgraphFromNodesDirected) {
    auto G = Graph(4, weighted(), true);

    /**
     *      1
     *   /  |  \
     * 0    |    3
     *   \  |  /
     *      2
     */

    G.addEdge(0, 1, 1.0);
    G.addEdge(0, 2, 2.0);
    G.addEdge(3, 1, 4.0);
    G.addEdge(3, 2, 5.0);
    G.addEdge(1, 2, 3.0);

    std::array<bool, 2> compactOptions{{true, false}};

    for (bool compact : compactOptions) {
        std::unordered_set<node> nodes = {0};
        auto res = GraphTools::subgraphFromNodes(G, nodes.begin(), nodes.end(), compact);

        EXPECT_EQ(weighted(), res.isWeighted());
        EXPECT_TRUE(res.isDirected());

        EXPECT_EQ(res.numberOfNodes(), 1);
        EXPECT_EQ(res.numberOfEdges(), 0);

        if (compact) {
            {
                EXPECT_EQ(res.upperNodeIdBound(), 1);
            }
        } else {
            EXPECT_EQ(res.upperNodeIdBound(), G.upperNodeIdBound());
        }
    }

    {
        std::unordered_set<node> nodes = {0};
        auto res = GraphTools::subgraphAndNeighborsFromNodes(G, nodes, true);
        EXPECT_EQ(res.numberOfNodes(), 3);
        EXPECT_EQ(res.numberOfEdges(), 2); // 0->1, 0->2, NOT 1->2
    }

    for (bool compact : compactOptions) {
        std::unordered_set<node> nodes = {0, 1};
        auto res = GraphTools::subgraphFromNodes(G, nodes.begin(), nodes.end(), compact);
        EXPECT_EQ(res.numberOfNodes(), 2);
        EXPECT_EQ(res.numberOfEdges(), 1); // 0 -> 1
    }

    {
        std::unordered_set<node> nodes = {0, 1};
        auto res = GraphTools::subgraphAndNeighborsFromNodes(G, nodes, true);
        EXPECT_EQ(res.numberOfNodes(), 3);
        EXPECT_EQ(res.numberOfEdges(), 3); // 0->1, 0->2, 1->2
    }

    {
        std::unordered_set<node> nodes = {0, 1};
        auto res = GraphTools::subgraphAndNeighborsFromNodes(G, nodes, true, true);
        EXPECT_EQ(res.numberOfNodes(), 4);
        EXPECT_EQ(res.numberOfEdges(), 4); // 0->1, 0->2, 1->2, 3->1
    }
}

TEST_P(GraphToolsGTest, testTranspose) {
    auto G = Graph(4, weighted(), true);

    /**
     *      1
     *   /  |  \
     * 0    |    3
     *   \  |  /
     *      2
     */

    G.addNode(); // node 4
    G.addNode(); // node 5
    G.addNode(); // node 6
    G.removeNode(5);

    G.addEdge(0, 0, 3.14);
    G.addEdge(0, 4, 3.14);
    G.removeEdge(0, 4);
    G.addEdge(0, 6, 3.14);

    // expect throw error when G is undirected
    if (!G.isDirected()) {
        {
            EXPECT_ANY_THROW(GraphTools::transpose(G));
        }
    } else {
        Graph Gtrans = GraphTools::transpose(G);
        // check summation statistics
        EXPECT_EQ(G.numberOfNodes(), Gtrans.numberOfNodes());
        EXPECT_EQ(G.upperNodeIdBound(), Gtrans.upperNodeIdBound());
        EXPECT_EQ(G.numberOfEdges(), Gtrans.numberOfEdges());
        EXPECT_EQ(G.upperEdgeIdBound(), Gtrans.upperEdgeIdBound());
        EXPECT_DOUBLE_EQ(G.totalEdgeWeight(), Gtrans.totalEdgeWeight());
        EXPECT_EQ(G.numberOfSelfLoops(), Gtrans.numberOfSelfLoops());

        // test for regular edges
        EXPECT_TRUE(G.hasEdge(0, 6));
        EXPECT_FALSE(G.hasEdge(6, 0));
        EXPECT_TRUE(Gtrans.hasEdge(6, 0));
        EXPECT_FALSE(Gtrans.hasEdge(0, 6));
        // .. and for selfloops
        EXPECT_TRUE(G.hasEdge(0, 0));
        EXPECT_TRUE(Gtrans.hasEdge(0, 0));

        // check for edge weights
        EXPECT_EQ(G.weight(0, 6), weighted() ? 3.14 : defaultEdgeWeight);
        EXPECT_EQ(Gtrans.weight(6, 0), weighted() ? 3.14 : defaultEdgeWeight);
        EXPECT_EQ(G.weight(0, 0), Gtrans.weight(0, 0));
    }
}

TEST_F(GraphToolsGTest, testToUndirectedWithReciprocalEdgesAndSelfLoop) {
    Graph G(3, true, true);
    G.addEdge(0, 1, 2.0);
    G.addEdge(1, 0, 3.0);
    G.addEdge(2, 1, 4.0);
    G.addEdge(2, 2, 7.0);

    const auto undirected = GraphTools::toUndirected(G);
    EXPECT_EQ(undirected.numberOfEdges(), 3u);
    EXPECT_EQ(undirected.numberOfSelfLoops(), 1u);
    EXPECT_DOUBLE_EQ(undirected.weight(0, 1), 5.0);
    EXPECT_DOUBLE_EQ(undirected.weight(1, 0), 5.0);
    EXPECT_DOUBLE_EQ(undirected.weight(1, 2), 4.0);
    EXPECT_DOUBLE_EQ(undirected.weight(2, 2), 7.0);
    EXPECT_TRUE(undirected.checkConsistency());
}

TEST_P(GraphToolsGTest, testToUndirected) {
    constexpr count n = 200;
    constexpr double p = 0.2;

    auto testGraphs = [&](const Graph &G, const Graph &G1) {
        // Account for reciprocal edges using the existing conversion behavior.
        count edgesLost = 0;
        if (G.isDirected())
            edgesLost = G.parallelSumForEdges(
                [&](node u, node v) -> count { return (u < v && G.hasEdge(v, u)) ? 1 : 0; });

        EXPECT_EQ(G.numberOfNodes(), G1.numberOfNodes());
        EXPECT_EQ(G.upperNodeIdBound(), G1.upperNodeIdBound());
        EXPECT_EQ(G.numberOfEdges() - edgesLost, G1.numberOfEdges());
        EXPECT_TRUE(G1.checkConsistency());
        EXPECT_EQ(G.upperEdgeIdBound(), G1.upperEdgeIdBound());
        EXPECT_EQ(G.isWeighted(), G1.isWeighted());
        EXPECT_NE(G.isDirected(), G1.isDirected());
        EXPECT_EQ(G.hasEdgeIds(), G1.hasEdgeIds());

        G.forEdges([&](node u, node v, edgeweight w) {
            EXPECT_TRUE(G1.hasEdge(u, v));
            EXPECT_DOUBLE_EQ(G1.weight(u, v),
                             !G.isDirected() || !weighted() ? w : w + G.weight(v, u));
        });
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, true).generate();
        if (weighted()) {
            GraphTools::randomizeWeights(G);
        }
        auto G1 = GraphTools::toUndirected(G);
        testGraphs(G, G1);
    }
}

TEST_P(GraphToolsGTest, testToUnWeighted) {
    constexpr count n = 200;
    constexpr double p = 0.2;

    auto testGraphs = [&](const Graph &G, const Graph &G1) {
        EXPECT_EQ(G.numberOfNodes(), G1.numberOfNodes());
        EXPECT_EQ(G.upperNodeIdBound(), G1.upperNodeIdBound());
        EXPECT_EQ(G.numberOfEdges(), G1.numberOfEdges());
        EXPECT_NE(G.isWeighted(), G1.isWeighted());
        EXPECT_EQ(G.isDirected(), G1.isDirected());
        EXPECT_EQ(G.hasEdgeIds(), G1.hasEdgeIds());

        G.forEdges([&](node u, node v) {
            EXPECT_TRUE(G1.hasEdge(u, v));
            if (G1.isWeighted()) {
                {
                    EXPECT_EQ(G1.weight(u, v), defaultEdgeWeight);
                }
            }
        });
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G = ErdosRenyiGenerator(n, p, directed()).generate();
        auto G1 = GraphTools::toWeighted(G);
        testGraphs(G, G1);

        GraphTools::randomizeWeights(G);
        G1 = GraphTools::toUnweighted(G);
        testGraphs(G, G1);
    }
}

TEST_P(GraphToolsGTest, testAppend) {
    constexpr count n1 = 100, n2 = 50;
    constexpr double p1 = 0.01, p2 = 0.05;
    constexpr count nodesToDelete = 20;

    auto testGraphs = [&](const Graph &G, const Graph &G1, const Graph &G2) {
        EXPECT_EQ(G.numberOfNodes(), G1.numberOfNodes() + G2.numberOfNodes());
        EXPECT_EQ(G.numberOfEdges(), G1.numberOfEdges() + G2.numberOfEdges());
        EXPECT_EQ(G.isDirected(), G1.isDirected());
        EXPECT_EQ(G.isDirected(), G2.isDirected());
        EXPECT_EQ(G.isWeighted(), G1.isWeighted());
        EXPECT_EQ(G.isWeighted(), G2.isWeighted());

        std::unordered_map<node, node> nodeMap;
        node v = G1.upperNodeIdBound();
        for (node u = 0; u < G2.upperNodeIdBound(); ++u) {
            if (G2.hasNode(u)) {
                nodeMap[u] = v++;
            }
        }

        G1.forNodes([&](node u) { EXPECT_TRUE(G.hasNode(u)); });
        G1.forEdges([&](node u, node v) { EXPECT_TRUE(G.hasEdge(u, v)); });
        G2.forNodes([&](node u) { EXPECT_TRUE(G.hasNode(nodeMap[u])); });
        G2.forEdges([&](node u, node v) { EXPECT_TRUE(G.hasEdge(nodeMap[u], nodeMap[v])); });
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto G1 = ErdosRenyiGenerator(n1, p1, directed()).generate();
        auto G2 = ErdosRenyiGenerator(n2, p2, directed()).generate();

        if (weighted()) {
            GraphTools::randomizeWeights(G1);
            GraphTools::randomizeWeights(G2);
        }

        auto G(G1);
        GraphTools::append(G, G2);
        testGraphs(G, G1, G2);

        for (count i = 0; i < nodesToDelete; ++i) {
            G1.removeNode(GraphTools::randomNode(G1));
            G2.removeNode(GraphTools::randomNode(G2));
            auto G3(G1);
            GraphTools::append(G3, G2);
            testGraphs(G3, G1, G2);
        }
    }
}

TEST_P(GraphToolsGTest, testMerge) {
    constexpr count n1 = 100, n2 = 150;
    constexpr double p1 = 0.01, p2 = 0.05;

    auto testGraphs = [&](const Graph &Gorig, const Graph &Gmerge, const Graph &G1) {
        for (node u = 0; u < std::max(Gorig.upperNodeIdBound(), G1.upperNodeIdBound()); ++u) {
            EXPECT_EQ(Gmerge.hasNode(u), Gorig.hasNode(u) || G1.hasNode(u));
        }
        Gorig.forEdges([&](node u, node v) { EXPECT_TRUE(Gmerge.hasEdge(u, v)); });
        G1.forEdges([&](node u, node v) { EXPECT_TRUE(Gmerge.hasEdge(u, v)); });

        Gmerge.forEdges([&](node u, node v, edgeweight w) {
            if (Gorig.hasNode(u) && Gorig.hasNode(v) && Gorig.hasEdge(u, v)) {
                {
                    EXPECT_EQ(Gorig.weight(u, v), w);
                }
            } else {
                EXPECT_EQ(G1.weight(u, v), w);
            }
        });
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, false);
        auto Gorig = ErdosRenyiGenerator(n1, p1, directed()).generate();
        auto G1 = ErdosRenyiGenerator(n2, p2, directed()).generate();

        if (weighted()) {
            GraphTools::randomizeWeights(Gorig);
            GraphTools::randomizeWeights(G1);
        }

        auto Gmerge(Gorig);
        GraphTools::merge(Gmerge, G1);
        testGraphs(Gorig, Gmerge, G1);
    }
}

TEST_P(GraphToolsGTest, testEdgesSortedByWeight) {
    const auto hasEdgesSortedByWeight = [](const Graph &G, bool decreasing) -> bool {
        for (node u : G.nodeRange()) {
            node prevNode = decreasing ? none : 0;
            edgeweight prevWeight =
                (decreasing ? 1. : -1.) * std::numeric_limits<edgeweight>::infinity();
            bool sorted = true;
            G.forNeighborsOf(u, [&](node v, edgeweight ew) {
                if (ew == prevWeight)
                    sorted = prevNode <= v;
                else
                    sorted = decreasing ? ew < prevWeight : ew > prevWeight;
                prevNode = v;
                prevWeight = ew;
            });

            if (!sorted)
                return false;
        }

        return true;
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, true);
        auto G = METISGraphReader{}.read("input/PGPgiantcompo.graph");

        if (weighted()) {
            GraphTools::randomizeWeights(G, std::uniform_real_distribution<edgeweight>{0, 10});
        }

        GraphTools::sortEdgesByWeight(G);
        EXPECT_TRUE(hasEdgesSortedByWeight(G, false));
        EXPECT_TRUE(G.checkConsistency());
        GraphTools::sortEdgesByWeight(G, true);
        EXPECT_TRUE(hasEdgesSortedByWeight(G, true));
        EXPECT_TRUE(G.checkConsistency());
    }
}

TEST_P(GraphToolsGTest, testParallelSumEdgesIndexed) {
    Aux::Random::setSeed(1, true);
    NetworKit::count n = 20;
    int maxWeight = n * n;

    Graph G = ErdosRenyiGenerator{n, 0.01, directed()}.generate();
    G.indexEdges(true);
    auto sum = G.parallelSumForEdges([&](node, node, edgeweight ew) { return ew; });
    EXPECT_LE(sum, maxWeight);
}

TEST_P(GraphToolsGTest, testEdgesRandomizer) {
    if (!weighted())
        return;
    Aux::Random::setSeed(1, true);
    Graph G1 = ErdosRenyiGenerator{2000, 0.3, directed()}.generate();
    Graph G(G1, true, directed());
    GraphTools::randomizeWeights(G);
    edgeweight sum = G.parallelSumForEdges([&](node, node, edgeweight ew) { return ew; });
    edgeweight average = sum / G.numberOfEdges();
    edgeweight squareDiffSum = G.parallelSumForEdges(
        [&](node, node, edgeweight ew) { return (ew - average) * (ew - average); });
    // since we have a uniform distribution  between 0 and 1 the variance is 1/12
    EXPECT_NEAR(1.0 / 12.0, squareDiffSum / G.numberOfEdges(), 1e-2);
    EXPECT_NEAR(0.5, average, 1e-3);
    if (!directed())
        G.forEdges([&G](node u, node v) { EXPECT_EQ(G.weight(u, v), G.weight(v, u)); });
    else
        G.forNodes([&G](node u) {
            G.forInEdgesOf(u,
                           [&](node u, node v, edgeweight ew) { EXPECT_EQ(G.weight(v, u), ew); });
        });
}

TEST_P(GraphToolsGTest, testEdgesRandomizerDeterminism) {
    if (!weighted())
        return;
    Aux::Random::setSeed(1, true);
    Graph G1 = ErdosRenyiGenerator{2000, 0.3, directed()}.generate();
    Graph Ga(G1, true, directed());
    Graph Gb(G1, true, directed());
    Aux::Random::setSeed(1, true);
    GraphTools::randomizeWeights(Ga);
    Aux::Random::setSeed(1, true);
    GraphTools::randomizeWeights(Gb);
    Ga.forEdges([&Ga, &Gb](node u, node v) { EXPECT_EQ(Ga.weight(u, v), Gb.weight(u, v)); });
}

TEST_F(GraphToolsGTest, testIsBipartiteDirectedGraphThrows) {
    Graph graph(0, false, true, false);
    try {
        GraphTools::isBipartite(graph);
        FAIL() << "Expected std::runtime_error";
    } catch (const std::runtime_error &e) {
        EXPECT_STREQ(e.what(), "The graph is not an undirected graph!");
    } catch (...) {
        FAIL() << "Expected std::runtime_error but got a different exception.";
    }
}

TEST_F(GraphToolsGTest, testIsBipartiteEmptyGraph) {
    Graph graph;
    EXPECT_TRUE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testIsBipartiteSingleNodesGraphs) {
    for (count i = 1; i < 10; ++i) {
        Graph graph;
        for (count j = 0; j < i; ++j)
            graph.addNodes(j);
        EXPECT_TRUE(GraphTools::isBipartite(graph));
    }
}

TEST_F(GraphToolsGTest, testIsBipartiteBinaryTreeGraphs) {
    auto binaryTree = [](count numNodes) {
        Graph graph(numNodes, true, false, true);
        for (count i = 0; i < numNodes; ++i) {
            count leftChild = 2 * i + 1;
            count rightChild = 2 * i + 2;
            if (leftChild < numNodes) {
                graph.addEdge(i, leftChild, static_cast<double>(i));
            }
            if (rightChild < numNodes) {
                graph.addEdge(i, rightChild, static_cast<double>(i));
            }
        }
        return graph;
    };
    for (count i = 1; i < 10; ++i) {
        Graph graph = binaryTree(i);
        EXPECT_TRUE(GraphTools::isBipartite(graph));
    }
}

TEST_F(GraphToolsGTest, testIsBipartiteCompleteGraphs) {
    auto completeGraph = [&](count numNodes) {
        Graph graph(numNodes, true);
        for (count i = 0; i < numNodes; ++i) {
            for (count j = i + 1; j < numNodes; ++j) {
                graph.addEdge(i, j, static_cast<double>(j * (j + 1)));
            }
        }
        return graph;
    };

    for (count numberOfNodes = 3; numberOfNodes <= 10; ++numberOfNodes) {
        Graph graph = completeGraph(numberOfNodes);
        EXPECT_FALSE(GraphTools::isBipartite(graph));
    }
}

TEST_F(GraphToolsGTest, testIsBipartiteGrid5x5DistArchGraph) {
    METISGraphReader reader;
    Graph graph = reader.read("input/grid-5x5-dist-arch.graph");
    EXPECT_TRUE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testIsBipartiteAirfoil1Graph) {
    METISGraphReader reader;
    Graph graph = reader.read("input/airfoil1.graph");
    EXPECT_FALSE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testIsBipartiteHepThGraph) {
    METISGraphReader reader;
    Graph graph = reader.read("input/hep-th.graph");
    EXPECT_FALSE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testIsBipartiteCompleteBipartiteGraphK3_3) {
    Graph graph(6);
    graph.addEdge(0, 3);
    graph.addEdge(0, 4);
    graph.addEdge(0, 5);
    graph.addEdge(1, 3);
    graph.addEdge(1, 4);
    graph.addEdge(1, 5);
    graph.addEdge(2, 3);
    graph.addEdge(2, 4);
    graph.addEdge(2, 5);

    EXPECT_TRUE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testIsBipartiteDeleteNode) {
    Graph graph(7);
    graph.addEdge(0, 3);
    graph.addEdge(0, 4);
    graph.addEdge(0, 5);
    graph.addEdge(1, 3);
    graph.addEdge(1, 4);
    graph.addEdge(1, 5);
    graph.addEdge(2, 3);
    graph.addEdge(2, 4);
    graph.addEdge(2, 5);
    // make graph non-bipartite
    graph.addEdge(0, 6);
    graph.addEdge(5, 6);

    EXPECT_FALSE(GraphTools::isBipartite(graph));
    // remove node 6 to make graph bipartite -> K_{3,3}
    graph.removeNode(6);
    EXPECT_TRUE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testIsBipartiteDeleteAndRestoreNodes) {
    Graph graph(4);
    graph.addEdge(0, 1);
    graph.addEdge(0, 2);
    graph.addEdge(0, 3);
    graph.addEdge(1, 2);
    graph.addEdge(1, 3);
    graph.addEdge(2, 3);

    EXPECT_FALSE(GraphTools::isBipartite(graph));
    graph.removeNode(1);
    EXPECT_FALSE(GraphTools::isBipartite(graph));
    graph.restoreNode(1);
    EXPECT_FALSE(GraphTools::isBipartite(graph));
    graph.removeNode(2);
    EXPECT_TRUE(GraphTools::isBipartite(graph));
}

TEST_F(GraphToolsGTest, testMaxDegreeFunctionsDeletedNodes) {
    // The OpenMP paths iterated 0..upperNodeIdBound() without a hasNode check
    // and aborted on deleted nodes via the degree()/weightedDegree() asserts.
    Graph G(10, true);
    for (node u = 0; u + 1 < G.numberOfNodes(); ++u) {
        G.addEdge(u, u + 1, 1.0);
    }
    G.removeNode(5);

    EXPECT_EQ(GraphTools::maxDegree(G), 2);
    EXPECT_EQ(GraphTools::maxInDegree(G), 2);
    EXPECT_DOUBLE_EQ(GraphTools::maxWeightedDegree(G), 2.0);
    EXPECT_DOUBLE_EQ(GraphTools::maxWeightedInDegree(G), 2.0);
}

TEST_F(GraphToolsGTest, testMaxDegreeFunctionsDeletedNodesDirected) {
    // Directed graphs read inEdges for the in-degree, a path undirected graphs never reach.
    Graph G(10, true, true);
    for (node u = 0; u + 1 < G.numberOfNodes(); ++u) {
        G.addEdge(u, 9, 0.5);
    }
    G.removeNode(5);

    EXPECT_EQ(GraphTools::maxDegree(G), 1);
    EXPECT_EQ(GraphTools::maxInDegree(G), 8);
    EXPECT_DOUBLE_EQ(GraphTools::maxWeightedDegree(G), 0.5);
    EXPECT_DOUBLE_EQ(GraphTools::maxWeightedInDegree(G), 4.0);
}

TEST_F(GraphToolsGTest, testRandomNodesDeletedNodes) {
    // alreadySelected used to be sized after numberOfNodes() while being indexed by node
    // id, which accessed memory out of bounds on graphs with deleted nodes.
    Graph G(300);
    for (node u = 0; u < 149; ++u) {
        G.removeNode(u);
    }
    G.addEdge(200, 201);
    G.addEdge(250, 251);
    G.addEdge(260, 261);
    G.addEdge(290, 291);
    G.addEdge(150, 151);
    G.addEdge(151, 152);

    Aux::Random::setSeed(42, false);
    for (count i = 0; i < 500; ++i) {
        auto nodes = GraphTools::randomNodes(G, 5);
        EXPECT_EQ(nodes.size(), 5u);
        std::unordered_set<node> unique(nodes.begin(), nodes.end());
        EXPECT_EQ(unique.size(), 5u);
        for (node u : nodes) {
            EXPECT_TRUE(G.hasNode(u));
        }
    }
}

class GraphToolsCompactedGTest : public ::testing::Test {};

TEST_F(GraphToolsCompactedGTest, testGetCompactedGraphValidatesMap) {
    // An incomplete nodeIdMap dereferences end() in release builds (UB)
    // / asserts in debug; out-of-range mapped ids remap out of bounds.
    // Both are std::invalid_argument, as is a size mismatch or
    // out-of-range value in invertContinuousNodeIds.
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(2, 3);

    std::unordered_map<node, node> incomplete{{0, 0}, {1, 1}};
    EXPECT_THAT([&] { GraphTools::getCompactedGraph(G, incomplete); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("entry for every node")));

    std::unordered_map<node, node> outOfRange{{0, 0}, {1, 1}, {2, 2}, {3, 99}};
    EXPECT_THAT([&] { GraphTools::getCompactedGraph(G, outOfRange); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("mapped node ids must be within")));

    std::unordered_map<node, node> good{{0, 0}, {1, 1}, {2, 2}, {3, 3}};
    Graph H = GraphTools::getCompactedGraph(G, good);
    EXPECT_EQ(H.numberOfNodes(), 4);
    EXPECT_EQ(H.numberOfEdges(), 2);

    std::unordered_map<node, node> badSize{{0, 0}};
    EXPECT_THAT([&] { GraphTools::invertContinuousNodeIds(badSize, G); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("exactly one entry per node")));
    std::unordered_map<node, node> badValues{{0, 0}, {1, 1}, {2, 2}, {3, 9}};
    EXPECT_THAT([&] { GraphTools::invertContinuousNodeIds(badValues, G); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("mapped node ids must be within")));
    std::unordered_map<node, node> goodInv{{0, 0}, {1, 1}, {2, 2}, {3, 3}};
    EXPECT_NO_THROW(GraphTools::invertContinuousNodeIds(goodInv, G));
}

} // namespace NetworKit
