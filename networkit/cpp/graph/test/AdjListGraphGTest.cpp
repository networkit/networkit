#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {
namespace {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

MATCHER_P2(EdgeEq, expectedU, expectedV, "") {
    return arg.u == expectedU && arg.v == expectedV;
}

MATCHER_P3(WeightedEdgeEq, expectedU, expectedV, expectedWeight, "") {
    return arg.u == expectedU && arg.v == expectedV && arg.weight == expectedWeight;
}

/**
 * Configuration for AdjListGraph tests, combining type and value parameterization.
 */
template <class NodeT_, class EdgeWeightT_, bool Weighted, bool Directed>
struct AdjListConfig {
    using NodeT = NodeT_;
    using EdgeWeightT = EdgeWeightT_;
    static constexpr bool weighted = Weighted;
    static constexpr bool directed = Directed;
};

template <class TestT>
class AdjListGraphGTest : public ::testing::Test {
public:
    using NodeT = typename TestT::NodeT;
    using EdgeWeightT = typename TestT::EdgeWeightT;
};

TYPED_TEST_SUITE_P(AdjListGraphGTest);

TYPED_TEST_P(AdjListGraphGTest, testDefaultConstructor) {
    AdjListGraph<typename TestFixture::NodeT, typename TestFixture::EdgeWeightT> G(
        10, TypeParam::weighted, TypeParam::directed);
    EXPECT_EQ(G.numberOfNodes(), 10u);
    EXPECT_EQ(G.numberOfEdges(), 0u);
    EXPECT_EQ(G.isWeighted(), TypeParam::weighted);
    EXPECT_EQ(G.isDirected(), TypeParam::directed);
}

TYPED_TEST_P(AdjListGraphGTest, testNodeAndEdgeIterators) {
    using ::testing::ElementsAre;

    using Graph = AdjListGraph<typename TestFixture::NodeT, typename TestFixture::EdgeWeightT>;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;

    Graph G(4, TypeParam::weighted, TypeParam::directed);
    G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{2});
    G.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{3});

    const std::vector<NodeT> nodes(G.nodeRange().begin(), G.nodeRange().end());
    EXPECT_THAT(nodes, ElementsAre(NodeT{0}, NodeT{1}, NodeT{2}, NodeT{3}));

    const std::vector<EdgeT<NodeT>> edges(G.edgeRange().begin(), G.edgeRange().end());
    EXPECT_THAT(edges, ElementsAre(EdgeEq(NodeT{0}, NodeT{1}), EdgeEq(NodeT{1}, NodeT{2})));

    const EdgeWeightT firstWeight = TypeParam::weighted ? EdgeWeightT{2} : EdgeWeightT{1};
    const EdgeWeightT secondWeight = TypeParam::weighted ? EdgeWeightT{3} : EdgeWeightT{1};
    const std::vector<WeightedEdgeT<NodeT, EdgeWeightT>> weightedEdges(G.edgeWeightRange().begin(),
                                                                       G.edgeWeightRange().end());
    EXPECT_THAT(weightedEdges, ElementsAre(WeightedEdgeEq(NodeT{0}, NodeT{1}, firstWeight),
                                           WeightedEdgeEq(NodeT{1}, NodeT{2}, secondWeight)));
}

TYPED_TEST_P(AdjListGraphGTest, testWeightedDegreeSums) {
    using GraphT = AdjListGraph<typename TestFixture::NodeT, typename TestFixture::EdgeWeightT>;
    for (bool indexed : {false, true}) {
        GraphT G(5, TypeParam::weighted, TypeParam::directed);
        G.addEdge(0, 1, 7);
        G.addEdge(0, 2, 11);
        G.addEdge(3, 0, 13);
        if (indexed) {
            G.indexEdges();
        }

        const auto expectedOut =
            TypeParam::weighted ? (TypeParam::directed ? 18 : 31) : (TypeParam::directed ? 2 : 3);
        const auto expectedIn =
            TypeParam::weighted ? (TypeParam::directed ? 13 : 31) : (TypeParam::directed ? 1 : 3);
        EXPECT_EQ(G.weightedDegree(0), expectedOut);
        EXPECT_EQ(G.weightedDegreeIn(0), expectedIn);
        EXPECT_EQ(G.weightedDegree(0, true), expectedOut);
        EXPECT_EQ(G.weightedDegreeIn(0, true), expectedIn);
        EXPECT_EQ(G.weightedDegree(4), 0);
        EXPECT_EQ(G.weightedDegreeIn(4), 0);
        EXPECT_EQ(G.totalEdgeWeight(), TypeParam::weighted ? 31 : 3);
    }
}

TYPED_TEST_P(AdjListGraphGTest, testWeightedDegreeSelfLoops) {
    using GraphT = AdjListGraph<typename TestFixture::NodeT, typename TestFixture::EdgeWeightT>;
    for (bool indexed : {false, true}) {
        GraphT G(5, TypeParam::weighted, TypeParam::directed);
        G.addEdge(0, 1, 7);
        G.addEdge(0, 2, 11);
        G.addEdge(3, 0, 13);
        G.addEdge(0, 0, 17);
        G.addEdge(4, 4, 19);
        if (indexed) {
            G.indexEdges();
        }

        const auto expectedOut =
            TypeParam::weighted ? (TypeParam::directed ? 35 : 48) : (TypeParam::directed ? 3 : 4);
        const auto expectedIn =
            TypeParam::weighted ? (TypeParam::directed ? 30 : 48) : (TypeParam::directed ? 2 : 4);
        const auto loopWeight = TypeParam::weighted ? 17 : 1;
        EXPECT_EQ(G.weightedDegree(0), expectedOut);
        EXPECT_EQ(G.weightedDegreeIn(0), expectedIn);
        EXPECT_EQ(G.weightedDegree(0, true), expectedOut + loopWeight);
        EXPECT_EQ(G.weightedDegreeIn(0, true), expectedIn + loopWeight);
        EXPECT_EQ(G.weightedDegree(4), TypeParam::weighted ? 19 : 1);
        EXPECT_EQ(G.weightedDegreeIn(4), TypeParam::weighted ? 19 : 1);
        EXPECT_EQ(G.weightedDegree(4, true), TypeParam::weighted ? 38 : 2);
        EXPECT_EQ(G.weightedDegreeIn(4, true), TypeParam::weighted ? 38 : 2);
    }
}

TYPED_TEST_P(AdjListGraphGTest, testRemoveRestoreNodeGuards) {
    using GraphT = AdjListGraph<typename TestFixture::NodeT, typename TestFixture::EdgeWeightT>;
    using NodeT = typename TestFixture::NodeT;

    GraphT G(2, TypeParam::weighted, TypeParam::directed);
    G.removeNode(NodeT{0});
    EXPECT_THAT([&]() -> void { G.removeNode(NodeT{0}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("does not exist")));
    EXPECT_EQ(G.numberOfNodes(), 1u);
    EXPECT_THAT([&]() -> void { G.removeNode(NodeT{10}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("out of range")));

    G.restoreNode(NodeT{0});
    EXPECT_THAT([&]() -> void { G.restoreNode(NodeT{0}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("already exists")));
    EXPECT_THAT([&]() -> void { G.restoreNode(NodeT{10}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("out of range")));
    EXPECT_EQ(G.numberOfNodes(), 2u);

    if constexpr (std::is_signed_v<NodeT>) {
        EXPECT_THAT([&]() -> void { G.removeNode(NodeT{-1}); },
                    ThrowsMessage<std::invalid_argument>(HasSubstr("out of range")));
        EXPECT_THAT([&]() -> void { G.restoreNode(NodeT{-1}); },
                    ThrowsMessage<std::invalid_argument>(HasSubstr("out of range")));
    }
}

REGISTER_TYPED_TEST_SUITE_P(AdjListGraphGTest, testDefaultConstructor, testNodeAndEdgeIterators,
                            testWeightedDegreeSums, testWeightedDegreeSelfLoops,
                            testRemoveRestoreNodeGuards);

using AdjListTestTypes = ::testing::Types<
    AdjListConfig<node, edgeweight, false, false>, AdjListConfig<node, edgeweight, true, false>,
    AdjListConfig<node, edgeweight, false, true>, AdjListConfig<node, edgeweight, true, true>,
    AdjListConfig<int, float, false, false>, AdjListConfig<int, float, true, false>,
    AdjListConfig<int, float, false, true>, AdjListConfig<int, float, true, true>,
    AdjListConfig<int, int, false, false>, AdjListConfig<int, int, true, false>,
    AdjListConfig<int, int, false, true>, AdjListConfig<int, int, true, true>,
    AdjListConfig<uint64_t, uint64_t, false, false>, AdjListConfig<uint64_t, uint64_t, true, false>,
    AdjListConfig<uint64_t, uint64_t, false, true>, AdjListConfig<uint64_t, uint64_t, true, true>>;

INSTANTIATE_TYPED_TEST_SUITE_P(TestAdjListGraph, AdjListGraphGTest, AdjListTestTypes, );

} // namespace
} // namespace NetworKit
