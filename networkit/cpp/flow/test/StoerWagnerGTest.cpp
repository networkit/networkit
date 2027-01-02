#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/flow/StoerWagner.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace NetworKit {
namespace {

using ::testing::AnyOf;
using ::testing::ElementsAreArray;
using ::testing::HasSubstr;
using ::testing::SizeIs;
using ::testing::ThrowsMessage;

template <class GraphT>
class StoerWagnerGTest : public testing::Test {};

using GraphTypes = testing::Types<AdjListGraph<node, edgeweight>, AdjListGraph<int, float>>;
TYPED_TEST_SUITE(StoerWagnerGTest, GraphTypes, );

// Total weight of the edges with exactly one end point in side.
template <class GraphT, class NodeT>
auto cutWeight(const GraphT &G, std::span<const NodeT> side) {
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    std::vector<bool> inSide(G.upperNodeIdBound(), false);
    for (NodeT u : side) {
        inSide[u] = true;
    }
    EdgeWeightT weight{0};
    G.forEdges([&](NodeT u, NodeT v, EdgeWeightT edgeWeight) -> void {
        if (inSide[u] != inSide[v]) {
            weight += edgeWeight;
        }
    });
    return weight;
}

TYPED_TEST(StoerWagnerGTest, testExampleFromPaper) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    // The graph of Figure 1 in the paper, with nodes numbered from 0. Both sides of the minimum cut
    // have four nodes, so it is only found after merging super-nodes.
    GraphT G(8, true);
    G.addEdge(0, 1, 2);
    G.addEdge(0, 4, 3);
    G.addEdge(1, 2, 3);
    G.addEdge(1, 4, 2);
    G.addEdge(1, 5, 2);
    G.addEdge(2, 3, 4);
    G.addEdge(2, 6, 2);
    G.addEdge(3, 6, 2);
    G.addEdge(3, 7, 2);
    G.addEdge(4, 5, 3);
    G.addEdge(5, 6, 1);
    G.addEdge(6, 7, 3);

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{4});
    EXPECT_THAT(stoerWagner.getCutSide(), AnyOf(ElementsAreArray<NodeT>({2, 3, 6, 7}),
                                                ElementsAreArray<NodeT>({0, 1, 4, 5})));
}

TYPED_TEST(StoerWagnerGTest, testUnweightedBridge) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    // Two triangles connected by a single edge.
    GraphT G(6);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 3);
    G.addEdge(2, 3);

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{1});
    EXPECT_THAT(stoerWagner.getCutSide(),
                AnyOf(ElementsAreArray<NodeT>({0, 1, 2}), ElementsAreArray<NodeT>({3, 4, 5})));
}

TYPED_TEST(StoerWagnerGTest, testCompleteGraph) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    // Merged super-nodes share all their neighbors, whose edge weights must add up.
    GraphT G(4);
    G.forNodePairs([&](NodeT u, NodeT v) -> void { G.addEdge(u, v); });

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{3});
    EXPECT_THAT(stoerWagner.getCutSide(), SizeIs(AnyOf(std::size_t{1}, std::size_t{3})));
}

TYPED_TEST(StoerWagnerGTest, testTwoNodes) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    GraphT G(2, true);
    G.addEdge(0, 1, 2.5);

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{2.5});
    EXPECT_THAT(stoerWagner.getCutSide(),
                AnyOf(ElementsAreArray<NodeT>({0}), ElementsAreArray<NodeT>({1})));
}

TYPED_TEST(StoerWagnerGTest, testDisconnectedGraph) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    GraphT G(4);
    G.addEdge(0, 1);
    G.addEdge(2, 3);

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{0});
    EXPECT_THAT(stoerWagner.getCutSide(),
                AnyOf(ElementsAreArray<NodeT>({0, 1}), ElementsAreArray<NodeT>({2, 3})));
}

TYPED_TEST(StoerWagnerGTest, testSelfLoopsAndParallelEdges) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    // The self-loop would make node 0 the heaviest one if it counted, and the two parallel edges
    // only form the minimum cut if their weights are summed up.
    GraphT G(3, true);
    G.addEdge(0, 0, 100);
    G.addEdge(0, 1, 1);
    G.addEdge(0, 1, 1);
    G.addEdge(1, 2, 3);

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{2});
    EXPECT_THAT(stoerWagner.getCutSide(),
                AnyOf(ElementsAreArray<NodeT>({0}), ElementsAreArray<NodeT>({1, 2})));
}

TYPED_TEST(StoerWagnerGTest, testDeletedNodes) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    // Without the deleted node 1, node 3 is the only one hanging off the triangle 0, 2, 4.
    GraphT G(5);
    G.addEdge(0, 2);
    G.addEdge(2, 4);
    G.addEdge(4, 0);
    G.addEdge(4, 3);
    G.addEdge(1, 2);
    G.removeNode(1);

    StoerWagner stoerWagner(G);
    stoerWagner.run();

    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{1});
    EXPECT_THAT(stoerWagner.getCutSide(),
                AnyOf(ElementsAreArray<NodeT>({3}), ElementsAreArray<NodeT>({0, 2, 4})));
}

TYPED_TEST(StoerWagnerGTest, testRunAfterGraphChange) {
    using GraphT = TypeParam;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    GraphT G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);

    StoerWagner stoerWagner(G);
    stoerWagner.run();
    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{1});

    // Closing the path into a cycle makes every cut cross at least two edges.
    G.addEdge(3, 0);
    stoerWagner.run();
    EXPECT_EQ(stoerWagner.getCutValue(), EdgeWeightT{2});
    EXPECT_EQ(cutWeight(G, std::span(stoerWagner.getCutSide())), EdgeWeightT{2});
}

TYPED_TEST(StoerWagnerGTest, testInvalidInput) {
    using GraphT = TypeParam;
    EXPECT_THAT([]() -> void { StoerWagner{GraphT(3, false, true)}; },
                ThrowsMessage<std::runtime_error>(HasSubstr("must be undirected")));
    EXPECT_THAT([]() -> void { StoerWagner{GraphT(1)}; },
                ThrowsMessage<std::runtime_error>(HasSubstr("at least two nodes")));

    GraphT negative(2, true);
    negative.addEdge(0, 1, -1);
    EXPECT_THAT([&]() -> void { StoerWagner{negative}; },
                ThrowsMessage<std::runtime_error>(HasSubstr("must not be negative")));
}

TYPED_TEST(StoerWagnerGTest, testResultsBeforeRunThrow) {
    using GraphT = TypeParam;
    GraphT G(2);
    StoerWagner stoerWagner(G);
    EXPECT_THAT([&]() -> void { stoerWagner.getCutValue(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
    EXPECT_THAT([&]() -> void { stoerWagner.getCutSide(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
}

} // namespace
} // namespace NetworKit
