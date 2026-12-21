#include <stdexcept>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/centrality/Centrality.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace NetworKit {
namespace {

using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::Pair;
using ::testing::ThrowsMessage;

// Scores each node by its degree and each edge by its id plus one half.
template <class GraphT>
class DegreeScores final : public GenericCentrality<GraphT> {
    using NodeT = typename GraphT::NodeT;

public:
    using GenericCentrality<GraphT>::GenericCentrality;

    void run() override {
        this->scoreData.assign(this->G.upperNodeIdBound(), 0.);
        this->G.forNodes(
            [&](NodeT u) -> void { this->scoreData[u] = static_cast<double>(this->G.degree(u)); });
        if (this->computeEdgeCentrality) {
            this->edgeScoreData.assign(this->G.upperEdgeIdBound(), 0.);
            this->G.forEdges([&](NodeT, NodeT, edgeid eid) -> void {
                this->edgeScoreData[eid] = static_cast<double>(eid) + 0.5;
            });
        }
        this->hasRun = true;
    }

    double maximum() override { return static_cast<double>(this->G.numberOfNodes() - 1); }
};

template <class GraphT>
class GenericCentralityGTest : public testing::Test {};

using GraphTypes = testing::Types<AdjListGraph<node, edgeweight>, AdjListGraph<int, float>>;
TYPED_TEST_SUITE(GenericCentralityGTest, GraphTypes, );

TYPED_TEST(GenericCentralityGTest, testScoresAndRankingSkipDeletedNodes) {
    using GraphT = TypeParam;
    GraphT G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(1, 3);
    G.addEdge(2, 3);
    G.removeNode(4);

    DegreeScores<GraphT> centrality(G);
    centrality.run();

    EXPECT_THAT(centrality.scores(), ElementsAre(1., 3., 2., 2., 0.));
    EXPECT_THAT(centrality.compactScores(), ElementsAre(1., 3., 2., 2.));
    EXPECT_DOUBLE_EQ(centrality.score(1), 3.);
    // Ties are broken by node id.
    EXPECT_THAT(centrality.ranking(),
                ElementsAre(Pair(1, 3.), Pair(2, 2.), Pair(3, 2.), Pair(0, 1.)));
}

TYPED_TEST(GenericCentralityGTest, testCompactEdgeScoresSkipDeletedEdges) {
    using GraphT = TypeParam;
    GraphT G(4);
    G.indexEdges();
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.removeEdge(1, 2);

    DegreeScores<GraphT> centrality(G, false, true);
    centrality.run();

    EXPECT_THAT(centrality.edgeScores(), ElementsAre(0.5, 0., 2.5));
    EXPECT_THAT(centrality.compactEdgeScores(), ElementsAre(0.5, 2.5));
}

TYPED_TEST(GenericCentralityGTest, testCentralizationOfStarIsOne) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    GraphT G(5);
    for (NodeT leaf = 1; leaf < 5; ++leaf) {
        G.addEdge(0, leaf);
    }

    DegreeScores<GraphT> centrality(G);
    centrality.run();

    EXPECT_DOUBLE_EQ(centrality.centralization(), 1.);
}

TYPED_TEST(GenericCentralityGTest, testEdgeCentralityNeedsEdgeIds) {
    using GraphT = TypeParam;
    GraphT G(2);
    EXPECT_THAT([&]() -> void { DegreeScores<GraphT>(G, false, true); },
                ThrowsMessage<std::runtime_error>(HasSubstr("call G.indexEdges()")));
}

TYPED_TEST(GenericCentralityGTest, testScoresBeforeRunThrow) {
    using GraphT = TypeParam;
    GraphT G(2);
    DegreeScores<GraphT> centrality(G);
    EXPECT_THAT([&]() -> void { centrality.scores(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
    EXPECT_THAT([&]() -> void { centrality.ranking(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
}

} // namespace
} // namespace NetworKit
