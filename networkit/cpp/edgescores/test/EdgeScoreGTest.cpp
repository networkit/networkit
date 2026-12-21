/*
 * EdgeScoreGTest.cpp
 *
 *  Created on: 08.11.2025
 *  Authors: Andreas Scharf (andreas.b.scharf@gmail.com)
 */

#include <cmath>
#include <stdexcept>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/edgescores/EdgeScore.hpp>
#include <networkit/edgescores/EdgeScoreBlender.hpp>
#include <networkit/edgescores/EdgeScoreLinearizer.hpp>
#include <networkit/edgescores/EdgeScoreNormalizer.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {
namespace {

using ::testing::DoubleEq;
using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::IsNan;
using ::testing::ThrowsMessage;

class EdgeScoreGTest : public ::testing::Test {
protected:
    void compareTopology(const Graph &original, const Graph &result) {
        EXPECT_EQ(result.numberOfNodes(), original.numberOfNodes());
        EXPECT_EQ(result.numberOfEdges(), original.numberOfEdges());
        EXPECT_TRUE(result.isDirected() == original.isDirected());
    }
};

class TestEdgeScoreHelper final : public EdgeScore<double> {
public:
    explicit TestEdgeScoreHelper(const Graph &G) : EdgeScore<double>(G) {}

    void run() override {
        if (!G->hasEdgeIds()) {
            scoreData.clear();
        } else {
            scoreData.assign(G->upperEdgeIdBound(), 0.0);
            G->parallelForEdges(
                [&](node, node, edgeid eid) { scoreData[eid] = static_cast<double>(eid + 1); });
        }

        hasRun = true;
    }
};

// Path 0-1-2-3 with edge ids 0, 1, 2.
Graph indexedPath() {
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.indexEdges();
    return G;
}

TEST_F(EdgeScoreGTest, testScoresAndScoreRequireRun) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();

    EdgeScore<double> baseScore(G);

    // Before run(): all accessors that rely on assureFinished() must throw.
    EXPECT_THROW(baseScore.scores(), std::runtime_error);
    EXPECT_THROW(baseScore.score(0), std::runtime_error);
    EXPECT_THROW(baseScore.score(0, 1), std::runtime_error);
    EXPECT_THROW(baseScore.calculate(/*squared*/ true, /*offset*/ 1.0, /*factor*/ 1.0),
                 std::runtime_error);

    // After run(): scores() must be usable (default EdgeScore run() does no preprocessing).
    baseScore.run();
    EXPECT_NO_THROW({
        const auto &scores = baseScore.scores();
        EXPECT_TRUE(scores.empty());
    });
}

TEST_F(EdgeScoreGTest, testDerivedScoresReturnsScoreVector) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();

    TestEdgeScoreHelper score(G);
    score.run();

    const auto &scores = score.scores();
    ASSERT_GE(scores.size(), 2u);
    EXPECT_DOUBLE_EQ(scores[0], 1.0);
    EXPECT_DOUBLE_EQ(scores[1], 2.0);
}

TEST_F(EdgeScoreGTest, testDerivedScoreByEdgeIdReturnsScore) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();

    TestEdgeScoreHelper score(G);
    score.run();

    EXPECT_DOUBLE_EQ(score.score(0), 1.0);
    EXPECT_DOUBLE_EQ(score.score(1), 2.0);
}

TEST_F(EdgeScoreGTest, testDerivedScoreByEdgeNodesReturnsScore) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();

    TestEdgeScoreHelper score(G);
    score.run();

    EXPECT_DOUBLE_EQ(score.score(0, 1), 1.0);
    EXPECT_DOUBLE_EQ(score.score(1, 2), 2.0);
}

TEST_F(EdgeScoreGTest, testCalculateThrowsIfEdgesNotIndexed) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);

    TestEdgeScoreHelper score(G);
    score.run();

    EXPECT_THROW(score.calculate(/*squared*/ true, /*offset*/ 1.0, /*factor*/ 1.0),
                 std::runtime_error);
}

TEST_F(EdgeScoreGTest, testCalculateBuildsWeightedGraphWithLinearWeights) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();

    TestEdgeScoreHelper score(G);
    score.run();

    constexpr edgeweight offset = 1.0;
    constexpr edgeweight factor = 2.0;

    Graph W = score.calculate(/*squared*/ false, offset, factor);
    compareTopology(G, W);
    EXPECT_TRUE(W.isWeighted());

    G.forEdges([&](node u, node v, edgeid eid) {
        const edgeweight expected = offset + factor * static_cast<edgeweight>(eid + 1);
        EXPECT_DOUBLE_EQ(W.weight(u, v), expected);
    });
}

TEST_F(EdgeScoreGTest, testCalculateBuildsWeightedGraphWithSquaredWeights) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();

    TestEdgeScoreHelper score(G);
    score.run();

    constexpr edgeweight offset = 0.5;
    constexpr edgeweight factor = 1.5;

    Graph W = score.calculate(/*squared*/ true, offset, factor);
    EXPECT_TRUE(W.isWeighted());
    compareTopology(G, W);

    G.forEdges([&](node u, node v, edgeid eid) {
        const edgeweight s = static_cast<edgeweight>(eid + 1);
        const edgeweight expected = offset + factor * s * s;
        EXPECT_DOUBLE_EQ(W.weight(u, v), expected);
    });
}

TEST_F(EdgeScoreGTest, testCalculateOnDirectedWeightedGraphFromScores) {
    Graph G(3, true, true);
    G.addEdge(0, 1, 7.0);
    G.addEdge(1, 2, 11.0);
    G.indexEdges();

    TestEdgeScoreHelper score(G);
    score.run();

    constexpr edgeweight offset = 1.333;
    constexpr edgeweight factor = 10.0;
    Graph W = score.calculate(/*squared=*/false, offset, factor);
    EXPECT_TRUE(W.isWeighted());
    compareTopology(G, W);

    G.forEdges([&](node u, node v, edgeid eid) {
        const edgeweight expected = offset + factor * static_cast<edgeweight>(eid + 1);
        EXPECT_DOUBLE_EQ(W.weight(u, v), expected);
    });
}

TEST_F(EdgeScoreGTest, testEdgeScoreLinearizerWithDeletedEdge) {
    // Edge ids 0..3; id 1 is deleted, so only ids 0, 2 and 3 get a rank.
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 0);
    G.indexEdges();
    G.removeEdge(1, 2);
    const std::vector<double> attribute{1.0, 5.0, 2.0, 3.0};

    EdgeScoreLinearizer ascending(G, attribute, /*inverse=*/false);
    ascending.run();
    EXPECT_DOUBLE_EQ(ascending.score(0), 0.0);
    EXPECT_DOUBLE_EQ(ascending.score(2), 0.5);
    EXPECT_DOUBLE_EQ(ascending.score(3), 1.0);

    EdgeScoreLinearizer descending(G, attribute, /*inverse=*/true);
    descending.run();
    EXPECT_DOUBLE_EQ(descending.score(0), 1.0);
    EXPECT_DOUBLE_EQ(descending.score(2), 0.5);
    EXPECT_DOUBLE_EQ(descending.score(3), 0.0);
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizer) {
    const Graph G = indexedPath();
    const std::vector<double> score{2., 4., 6.};

    EdgeScoreNormalizer<double> normalizer(G, score);
    normalizer.run();

    EXPECT_THAT(normalizer.scores(), ElementsAre(DoubleEq(0.), DoubleEq(0.5), DoubleEq(1.)));
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizerInvertedCountScore) {
    const Graph G = indexedPath();
    const std::vector<count> score{2, 4, 6};

    EdgeScoreNormalizer<count> normalizer(G, score, true, 1., 3.);
    normalizer.run();

    EXPECT_THAT(normalizer.scores(), ElementsAre(DoubleEq(3.), DoubleEq(2.), DoubleEq(1.)));
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizerConstantScoreMapsToLowerBound) {
    const Graph G = indexedPath();
    const std::vector<double> score{5., 5., 5.};

    EdgeScoreNormalizer<double> normalizer(G, score, false, 1., 3.);
    normalizer.run();

    EXPECT_THAT(normalizer.scores(), ElementsAre(DoubleEq(1.), DoubleEq(1.), DoubleEq(1.)));
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizerIgnoresDeletedEdges) {
    Graph G = indexedPath();
    G.removeEdge(1, 2);
    const std::vector<double> score{2., 100., 6.};

    EdgeScoreNormalizer<double> normalizer(G, score);
    normalizer.run();

    EXPECT_THAT(normalizer.scores(), ElementsAre(DoubleEq(0.), IsNan(), DoubleEq(1.)));
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizerSecondRunAfterEdgeDeletion) {
    Graph G = indexedPath();
    const std::vector<double> score{2., 4., 6.};
    EdgeScoreNormalizer<double> normalizer(G, score);
    normalizer.run();

    G.removeEdge(1, 2);
    normalizer.run();

    EXPECT_THAT(normalizer.scores(), ElementsAre(DoubleEq(0.), IsNan(), DoubleEq(1.)));
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizerRequiresEdgeIds) {
    Graph G(2);
    G.addEdge(0, 1);
    const std::vector<double> score{1.};

    EdgeScoreNormalizer<double> normalizer(G, score);

    EXPECT_THAT([&]() -> void { normalizer.run(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("call indexEdges first")));
}

TEST_F(EdgeScoreGTest, testEdgeScoreNormalizerRejectsShortScore) {
    const Graph G = indexedPath();
    const std::vector<double> score{1., 2.};

    EdgeScoreNormalizer<double> normalizer(G, score);

    EXPECT_THAT([&]() -> void { normalizer.run(); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("fewer entries")));
}

TEST_F(EdgeScoreGTest, testEdgeScoreBlender) {
    const Graph G = indexedPath();
    const std::vector<double> attribute0{1., 2., 3.};
    const std::vector<double> attribute1{10., 20., 30.};
    const std::vector<bool> selection{false, true, false};

    EdgeScoreBlender blender(G, attribute0, attribute1, selection);
    blender.run();

    EXPECT_THAT(blender.scores(), ElementsAre(DoubleEq(1.), DoubleEq(20.), DoubleEq(3.)));
}

TEST_F(EdgeScoreGTest, testEdgeScoreBlenderRequiresEdgeIds) {
    Graph G(2);
    G.addEdge(0, 1);
    const std::vector<double> attribute{1.};
    const std::vector<bool> selection{true};

    EdgeScoreBlender blender(G, attribute, attribute, selection);

    EXPECT_THAT([&]() -> void { blender.run(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("call indexEdges first")));
}

TEST_F(EdgeScoreGTest, testEdgeScoreBlenderRejectsShortSelection) {
    const Graph G = indexedPath();
    const std::vector<double> attribute{1., 2., 3.};
    const std::vector<bool> selection{true, false};

    EdgeScoreBlender blender(G, attribute, attribute, selection);

    EXPECT_THAT([&]() -> void { blender.run(); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("fewer entries")));
}

} // namespace
} // namespace NetworKit
