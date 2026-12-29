#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/centrality/VoteRank.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace NetworKit {
namespace {

using ::testing::DoubleNear;
using ::testing::Each;
using ::testing::ElementsAre;
using ::testing::ElementsAreArray;
using ::testing::HasSubstr;
using ::testing::IsEmpty;
using ::testing::Pair;
using ::testing::Pointwise;
using ::testing::SizeIs;
using ::testing::ThrowsMessage;

template <class GraphT>
class VoteRankGTest : public testing::Test {};

using GraphTypes = testing::Types<AdjListGraph<node, edgeweight>, AdjListGraph<int, float>>;
TYPED_TEST_SUITE(VoteRankGTest, GraphTypes, );

// Node 0 is elected first and weakens nodes 1 to 5, which leaves 7 ahead of 6. If weighted, the
// edges get the distinct weights 1 to 12, which VoteRank ignores.
template <class GraphT>
GraphT toyGraph(bool weighted) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    GraphT G(10, weighted);
    const std::vector<std::pair<NodeT, NodeT>> edges{{7, 8}, {7, 5}, {7, 9}, {5, 0},
                                                     {0, 1}, {0, 2}, {0, 3}, {0, 4},
                                                     {1, 6}, {2, 6}, {3, 6}, {4, 6}};
    EdgeWeightT weight{1};
    for (const auto &[u, v] : edges) {
        G.addEdge(u, v, weighted ? weight : EdgeWeightT{1});
        ++weight;
    }
    return G;
}

template <class GraphT>
void expectToyGraphResult(const GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    VoteRank<GraphT> voteRank(G, 3);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({0, 7, 6}));
    // Each vote of a weakened node is worth 1 - 10 / 24 = 7 / 12.
    EXPECT_THAT(voteRank.scores(), Pointwise(DoubleNear(1e-12), {5., 0., 0., 0., 0., 0., 28. / 12.,
                                                                 31. / 12., 0., 0.}));
}

TYPED_TEST(VoteRankGTest, testToyGraph) {
    expectToyGraphResult(toyGraph<TypeParam>(false));
}

TYPED_TEST(VoteRankGTest, testWeightsAreIgnored) {
    expectToyGraphResult(toyGraph<TypeParam>(true));
}

TYPED_TEST(VoteRankGTest, testSelfLoopsDoNotCountForTheAverageDegree) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    GraphT G = toyGraph<GraphT>(false);
    G.addEdge(NodeT{8}, NodeT{8});
    expectToyGraphResult(G);
}

TYPED_TEST(VoteRankGTest, testTiesAndRanking) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    // Two stars with centers 2 and 5: the centers tie and 2 wins, then nobody votes for the
    // leaves, which voted for the centers.
    GraphT G(8);
    G.addEdge(2, 0);
    G.addEdge(2, 1);
    G.addEdge(2, 3);
    G.addEdge(5, 4);
    G.addEdge(5, 6);
    G.addEdge(5, 7);

    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({2, 5}));
    const std::vector<std::pair<NodeT, double>> ranking = voteRank.ranking();
    ASSERT_THAT(ranking, SizeIs(8));
    EXPECT_THAT(std::span(ranking).first(2), ElementsAre(Pair(NodeT{2}, 3.), Pair(NodeT{5}, 3.)));
}

TYPED_TEST(VoteRankGTest, testDirected) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    // Nodes receive the votes of their out-neighbors, hence node 0 is elected first. It takes all
    // the voting ability of its out-neighbors, so node 1 cannot vote for node 4.
    GraphT G(5, false, true);
    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(0, 3);
    G.addEdge(4, 1);

    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({0}));
    EXPECT_THAT(voteRank.scores(), ElementsAre(3., 0., 0., 0., 0.));
}

TYPED_TEST(VoteRankGTest, testVotingAbilityIsUsedUp) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    // Nodes 0 to 3 get the votes of nodes 4 to 15 and the average degree is 3, so nobody has any
    // voting ability left for node 3.
    GraphT G(16, false, true);
    for (NodeT u = 0; u < 4; ++u) {
        for (NodeT v = 4; v < 16; ++v) {
            G.addEdge(u, v);
        }
    }

    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({0, 1, 2}));
    EXPECT_THAT(std::span(voteRank.scores()).first(4), ElementsAre(12., 8., 4., 0.));
}

TYPED_TEST(VoteRankGTest, testDeletedNodes) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    GraphT G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(1, 3);
    G.addEdge(3, 4);
    G.removeNode(4);

    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({1}));
    EXPECT_THAT(voteRank.scores(), ElementsAre(0., 3., 0., 0., 0.));
}

TYPED_TEST(VoteRankGTest, testSelfLoopsAreIgnored) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    // The two stars of testTiesAndRanking, with self-loops at center 5 and leaf 0. If 5 voted for
    // itself, it would be elected first.
    GraphT G(8);
    G.addEdge(2, 0);
    G.addEdge(2, 1);
    G.addEdge(2, 3);
    G.addEdge(5, 4);
    G.addEdge(5, 6);
    G.addEdge(5, 7);
    G.addEdge(5, 5);
    G.addEdge(0, 0);

    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({2, 5}));
    EXPECT_THAT(voteRank.scores(), ElementsAre(0., 0., 3., 0., 0., 3., 0., 0.));
}

TYPED_TEST(VoteRankGTest, testOnlySelfLoops) {
    using GraphT = TypeParam;
    GraphT G(2);
    G.addEdge(0, 0);
    G.addEdge(1, 1);
    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), IsEmpty());
    EXPECT_THAT(voteRank.scores(), ElementsAre(0., 0.));
}

TYPED_TEST(VoteRankGTest, testGraphWithoutEdges) {
    using GraphT = TypeParam;
    GraphT G(3);
    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), IsEmpty());
    EXPECT_THAT(voteRank.scores(), ElementsAre(0., 0., 0.));
}

TYPED_TEST(VoteRankGTest, testEmptyGraph) {
    using GraphT = TypeParam;
    GraphT G;
    VoteRank<GraphT> voteRank(G);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), IsEmpty());
    EXPECT_THAT(voteRank.scores(), IsEmpty());
}

TYPED_TEST(VoteRankGTest, testZeroSpreaders) {
    using GraphT = TypeParam;
    GraphT G(2);
    G.addEdge(0, 1);
    VoteRank<GraphT> voteRank(G, 0);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), IsEmpty());
    EXPECT_THAT(voteRank.scores(), Each(0.));
}

TYPED_TEST(VoteRankGTest, testRunTwice) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    GraphT G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);

    VoteRank<GraphT> voteRank(G);
    voteRank.run();
    G.removeEdge(0, 1);
    voteRank.run();

    EXPECT_THAT(voteRank.spreaders(), ElementsAreArray<NodeT>({1}));
    EXPECT_THAT(voteRank.scores(), ElementsAre(0., 1., 0.));
}

TYPED_TEST(VoteRankGTest, testResultsBeforeRunThrow) {
    using GraphT = TypeParam;
    GraphT G(2);
    VoteRank<GraphT> voteRank(G);
    EXPECT_THAT([&]() -> void { voteRank.spreaders(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
}

} // namespace
} // namespace NetworKit
