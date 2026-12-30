/*
 * TopClosenessGTest.cpp
 *
 *  Created on: 17.11.2022
 *      Author: cls, Fabian Brandt-Tumescheit
 */

#include <iomanip>
#include <iostream>
#include <set>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Parallelism.hpp>
#include <networkit/centrality/Closeness.hpp>
#include <networkit/centrality/HarmonicCloseness.hpp>
#include <networkit/centrality/TopCloseness.hpp>
#include <networkit/centrality/TopHarmonicCloseness.hpp>
#include <networkit/generators/DorogovtsevMendesGenerator.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

using ::testing::DoubleEq;
using ::testing::DoubleNear;
using ::testing::ElementsAre;
using ::testing::Pointwise;

class TopClosenessGTest : public testing::TestWithParam<std::pair<bool, bool>> {
protected:
    bool useFirstHeu() const noexcept;
    bool useSecondHeu() const noexcept;
};

bool TopClosenessGTest::useFirstHeu() const noexcept {
    return GetParam().first;
}

bool TopClosenessGTest::useSecondHeu() const noexcept {
    return GetParam().second;
}

class TopHarmonicClosenessGTest : public testing::TestWithParam<bool> {
protected:
    bool useNBBound() const noexcept;
};

bool TopHarmonicClosenessGTest::useNBBound() const noexcept {
    return GetParam();
}

namespace {

// The cycle 1 - 2 - 3 - 4 - 1 with the pendant node 5 at node 4. Node 0 is deleted.
Graph cycleWithPendantAndRemovedNode(bool directed) {
    Graph G(6, false, directed);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(4, 1);
    G.addEdge(4, 5);
    G.removeNode(0);
    return G;
}

// One thread fixes the order in which TopCloseness looks at the nodes.
void runSingleThreaded(TopCloseness &topC) {
    const int maxThreads = Aux::getMaxNumberOfThreads();
    Aux::setNumberOfThreads(1);
    topC.run();
    Aux::setNumberOfThreads(maxThreads);
}

// Returns the top k nodes and their scores. With more threads, a node may be processed before
// the early stop that the test is about.
std::pair<std::vector<node>, std::vector<double>> topkSingleThreaded(const Graph &G, count k,
                                                                     bool useNBbound) {
    const int maxThreads = Aux::getMaxNumberOfThreads();
    Aux::setNumberOfThreads(1);
    TopHarmonicCloseness topHC(G, k, useNBbound);
    topHC.run();
    Aux::setNumberOfThreads(maxThreads);
    return {topHC.topkNodesList(), topHC.topkScoresList()};
}

} // namespace

INSTANTIATE_TEST_SUITE_P(InstantiationName, TopClosenessGTest,
                         testing::Values(std::make_pair(false, false), std::make_pair(true, false),
                                         std::make_pair(false, true), std::make_pair(true, true)));

INSTANTIATE_TEST_SUITE_P(InstantiationName, TopHarmonicClosenessGTest,
                         testing::Values(false, true));

TEST_P(TopClosenessGTest, testTopCloseness) {
    constexpr count size = 400;
    constexpr count k = 10;

    for (bool isDirected : {false, true}) {
        Aux::Random::setSeed(42, false);
        const auto G1 = DorogovtsevMendesGenerator(size).generate();
        Graph G(G1, false, isDirected);

        Closeness cc(G1, true, ClosenessVariant::GENERALIZED);
        cc.run();
        auto exactScores = cc.scores();
        auto ranking = cc.ranking();
        TopCloseness topcc(G, k, useFirstHeu(), useSecondHeu());
        topcc.run();
        auto scores = topcc.topkScoresList();
        EXPECT_EQ(topcc.topkNodesList().size(), k);
        for (count i = 0; i < k; i++) {
            EXPECT_DOUBLE_EQ(ranking[i].second, scores[i]);
        }
    }
}

TEST_P(TopClosenessGTest, testTopClosenessWithNodeList) {
    METISGraphReader reader;
    Graph G = reader.read("input/lesmis.graph");
    constexpr count k = 10;
    const std::vector<node> nodeList{0, 1, 2, 3, 4, 5, 11, 26, 48, 64};

    // We expect complete TopCloseness to not contain nodes 0-5, while
    // restricted should. The first element for both complete and
    // restricted TopCC should be 11. {26, 48, 64} should also be present
    // in both results (but position might differ).
    TopCloseness topC(G, k, useFirstHeu(), useSecondHeu());
    topC.run();
    auto topCNodes = topC.topkNodesList();
    topC.restrictTopKComputationToNodes(nodeList);
    topC.run();
    auto topCRNodes = topC.topkNodesList();
    auto topCRScores = topC.topkScoresList();
    EXPECT_EQ(topCNodes[0], topCRNodes[0]);
    EXPECT_THAT(topCRNodes, testing::IsSupersetOf({0, 1, 2, 3, 4, 5, 26, 48, 64}));
    EXPECT_THAT(topCNodes, testing::IsSupersetOf({26, 48, 64}));
    EXPECT_THAT(topCNodes, testing::Not(testing::IsSupersetOf({0, 1, 2, 3, 4, 5})));
    EXPECT_TRUE(std::is_sorted(topCRScores.begin(), topCRScores.end(), std::greater<node>()));
}

TEST_P(TopClosenessGTest, testTopClosenessInvalidK) {
    const Graph G(10);
    const auto throwsInvalidK =
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("k must be in"));
    EXPECT_THAT([&]() -> void { TopCloseness(G, 0, useFirstHeu(), useSecondHeu()); },
                throwsInvalidK);
    EXPECT_THAT([&]() -> void { TopCloseness(G, 11, useFirstHeu(), useSecondHeu()); },
                throwsInvalidK);
}

TEST_P(TopClosenessGTest, testTopClosenessEdgelessGraph) {
    // Issue #1483: results used to be padded with default entries, duplicating node 0
    // on graphs whose analyzed node set is smaller than k.
    const Graph G(5);
    for (count k : {1, 2, 5}) {
        TopCloseness topC(G, k, useFirstHeu(), useSecondHeu());
        topC.run();
        const auto topk = topC.topkNodesList();
        EXPECT_EQ(topk.size(), k);
        EXPECT_EQ(topk.size(), topC.topkScoresList().size());
        EXPECT_EQ(topk.size(), std::set<node>(topk.begin(), topk.end()).size());
    }
}

TEST_P(TopClosenessGTest, testTopClosenessDirectedPathWithSink) {
    Graph G(3, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    TopCloseness topC(G, 3, useFirstHeu(), useSecondHeu());
    topC.run();
    // The sink reaches no node, so its closeness is 0.
    EXPECT_THAT(topC.topkNodesList(), ElementsAre(0, 1, 2));
    EXPECT_THAT(topC.topkScoresList(), ElementsAre(DoubleEq(2.0 / 3.0), DoubleEq(0.5), 0.0));
}

TEST_P(TopClosenessGTest, testTopClosenessWithRemovedNodeUndirected) {
    const Graph G = cycleWithPendantAndRemovedNode(false);
    TopCloseness topC(G, 5, useFirstHeu(), useSecondHeu());
    topC.run();
    EXPECT_THAT(topC.topkNodesList(), ElementsAre(4, 1, 3, 2, 5));
    EXPECT_THAT(topC.topkScoresList(),
                ElementsAre(DoubleEq(0.8), DoubleEq(2.0 / 3.0), DoubleEq(2.0 / 3.0),
                            DoubleEq(4.0 / 7.0), DoubleEq(0.5)));
}

TEST_P(TopClosenessGTest, testTopClosenessWithRemovedNodeDirected) {
    const Graph G = cycleWithPendantAndRemovedNode(true);
    TopCloseness topC(G, 5, useFirstHeu(), useSecondHeu());
    topC.run();
    EXPECT_THAT(topC.topkNodesList(), ElementsAre(4, 3, 2, 1, 5));
    EXPECT_THAT(topC.topkScoresList(),
                ElementsAre(DoubleEq(4.0 / 7.0), DoubleEq(0.5), DoubleEq(4.0 / 9.0), DoubleEq(0.4),
                            DoubleEq(0.0)));
}

TEST_P(TopClosenessGTest, testTopClosenessBoundEqualToKthScoreUndirected) {
    // The BFS of a node outside of the top k reaches a bound that is equal to the k-th farness.
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    TopCloseness topC(G, 1, useFirstHeu(), useSecondHeu());
    runSingleThreaded(topC);
    EXPECT_THAT(topC.topkNodesList(), ElementsAre(1));
    EXPECT_THAT(topC.topkScoresList(), ElementsAre(DoubleEq(1.0)));
    EXPECT_THAT(topC.topkNodesList(true), ElementsAre(1));
    EXPECT_THAT(topC.topkScoresList(true), ElementsAre(DoubleEq(1.0)));
}

TEST_P(TopClosenessGTest, testTopClosenessBoundEqualToKthScoreDirected) {
    // The BFS of a node outside of the top k reaches a bound that is equal to the k-th farness.
    Graph G(5, false, true);
    G.addEdge(0, 2);
    G.addEdge(0, 4);
    G.addEdge(3, 0);
    G.addEdge(3, 2);
    G.addEdge(4, 1);
    G.addEdge(4, 3);
    TopCloseness topC(G, 2, useFirstHeu(), useSecondHeu());
    runSingleThreaded(topC);
    EXPECT_THAT(topC.topkNodesList(), ElementsAre(0, 4));
    EXPECT_THAT(topC.topkScoresList(), ElementsAre(DoubleEq(2.0 / 3.0), DoubleEq(2.0 / 3.0)));
}

TEST_P(TopClosenessGTest, testTopClosenessRestrictedToFewerNodesThanK) {
    Graph G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    TopCloseness topC(G, 3, useFirstHeu(), useSecondHeu());
    // The list must outlive run(): TopCloseness keeps a pointer to it.
    const std::vector<node> nodeList{0, 4};
    topC.restrictTopKComputationToNodes(nodeList);
    topC.run();
    // Only the two restricted nodes can be returned, even though k = 3.
    EXPECT_THAT(topC.topkNodesList(), ElementsAre(0, 4));
    EXPECT_THAT(topC.topkScoresList(), ElementsAre(DoubleEq(0.4), DoubleEq(0.4)));
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicCloseness) {
    const count size = 400;
    const double tol = 1e-6;

    for (int seed : {1, 2, 3}) {
        for (bool isDirected : {false, true}) {
            for (bool isWeighted : {false, true}) {
                Aux::Random::setSeed(seed, false);
                auto G = ErdosRenyiGenerator(size, 0.01, isDirected).generate();
                if (isWeighted) {
                    G = GraphTools::toWeighted(G);
                    G.forEdges(
                        [&G](node u, node v) { G.setWeight(u, v, Aux::Random::probability()); });
                }
                HarmonicCloseness cc(G, false);
                cc.run();
                const auto ranking = cc.ranking();
                for (count k : {5, 10, 20}) {
                    if (isWeighted && useNBBound())
                        continue;
                    TopHarmonicCloseness topcc(G, k, useNBBound());
                    topcc.run();

                    auto topkScores = topcc.topkScoresList();
                    EXPECT_EQ(topcc.topkNodesList().size(), k);
                    EXPECT_EQ(topkScores.size(), k);

                    topkScores = topcc.topkScoresList(true);

                    for (count i = 0; i < topkScores.size(); ++i)
                        EXPECT_NEAR(ranking[i].second, topkScores[i], tol);
                    for (count i = k; i < topkScores.size(); ++i)
                        EXPECT_NEAR(topkScores[i], topkScores[k - 1], tol);
                }
            }
        }
    }
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicClosenessLargeDiameter) {
    // A path with a branch at every third node has many levels and many ties.
    for (const bool isDirected : {false, true}) {
        Graph G(40, false, isDirected);
        for (node u = 0; u + 1 < 30; ++u)
            G.addEdge(u, u + 1);
        for (node u = 30; u < 40; ++u)
            G.addEdge((u - 30) * 3, u);

        HarmonicCloseness reference(G, false);
        reference.run();
        const auto ranking = reference.ranking();
        for (const count k : {1, 2, 7}) {
            TopHarmonicCloseness topHC(G, k, useNBBound());
            topHC.run();
            std::vector<double> expected;
            for (index i = 0; i < k; ++i)
                expected.push_back(ranking[i].second);
            EXPECT_THAT(topHC.topkScoresList(), Pointwise(DoubleNear(1e-9), expected));
        }
    }
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicClosenessDirectedReachability) {
    // Node 0 starts two disjoint paths of length 3, node 7 has three out-neighbors.
    Graph G(11, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(0, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 6);
    G.addEdge(7, 8);
    G.addEdge(7, 9);
    G.addEdge(7, 10);

    const auto [nodes, scores] = topkSingleThreaded(G, 1, useNBBound());
    EXPECT_THAT(nodes, ElementsAre(0));
    // 2 * (1 + 1/2 + 1/3), node 7 has only 3
    EXPECT_THAT(scores, ElementsAre(DoubleNear(11.0 / 3, 1e-9)));
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicClosenessBoundOfLevelTwo) {
    //  4 - 0 - 3 - 5
    //           \ /
    //            1      2 (isolated)
    // The BFS from node 3 bounds the nodes at levels 1 and 2.
    Graph G(6);
    G.addEdge(3, 0);
    G.addEdge(3, 1);
    G.addEdge(4, 0);
    G.addEdge(5, 1);
    G.addEdge(5, 3);

    const auto [nodes, scores] = topkSingleThreaded(G, 2, useNBBound());
    EXPECT_THAT(nodes, ElementsAre(3, 0));
    EXPECT_THAT(scores, ElementsAre(DoubleEq(3.5), DoubleEq(3.0)));
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicClosenessBoundCountsSource) {
    // 2 -> 1 -> 3 -> 2 is a cycle, and 2 -> 0. The level bounds must count the source of the BFS.
    Graph G(4, false, true);
    G.addEdge(1, 3);
    G.addEdge(2, 0);
    G.addEdge(2, 1);
    G.addEdge(3, 2);

    const auto [nodes, scores] = topkSingleThreaded(G, 2, useNBBound());
    EXPECT_THAT(nodes, ElementsAre(2, 3));
    EXPECT_THAT(scores, ElementsAre(DoubleEq(2.5), DoubleEq(2.0)));
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicClosenessTwoNodes) {
    // The bounds read the levels 1 and 2 of the BFS, which a graph with two nodes does not have.
    Graph G(2, false, true);
    G.addEdge(0, 1);

    const auto [nodes, scores] = topkSingleThreaded(G, 1, useNBBound());
    EXPECT_THAT(nodes, ElementsAre(0));
    EXPECT_THAT(scores, ElementsAre(DoubleEq(1.0)));
}

TEST_P(TopHarmonicClosenessGTest, testTopHarmonicClosenessWithNodeList) {
    METISGraphReader reader;
    Graph G = reader.read("input/lesmis.graph");
    constexpr count k = 10;
    const std::vector<node> nodeList{0, 1, 2, 3, 4, 5, 6, 11, 27, 48};

    // We expect complete TopHarmonicCloseness to not contain nodes 0-6,
    // while restricted should. {11, 27, 48} should be present in both
    // results (but position might differ).
    TopHarmonicCloseness topHC(G, k, useNBBound());
    topHC.run();
    auto topHCNodes = topHC.topkNodesList();
    topHC.restrictTopKComputationToNodes(nodeList);
    topHC.run();
    auto topHCRNodes = topHC.topkNodesList();
    auto topHCRScores = topHC.topkScoresList();
    EXPECT_THAT(topHCRNodes, testing::IsSupersetOf({0, 1, 2, 3, 4, 5, 6, 11, 27, 48}));
    EXPECT_THAT(topHCNodes, testing::IsSupersetOf({11, 27, 48}));
    EXPECT_THAT(topHCNodes, testing::Not(testing::IsSupersetOf({0, 1, 2, 3, 4, 5, 6})));
    EXPECT_TRUE(std::is_sorted(topHCRScores.begin(), topHCRScores.end(), std::greater<node>()));
}

} /* namespace NetworKit */
