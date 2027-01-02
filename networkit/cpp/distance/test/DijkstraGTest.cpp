#include <cstddef>
#include <cstdint>
#include <limits>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/distance/BFS.hpp>
#include <networkit/distance/Dijkstra.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace NetworKit {
namespace {

using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::IsEmpty;
using ::testing::SizeIs;
using ::testing::ThrowsMessage;
using ::testing::UnorderedElementsAre;

template <class GraphT_>
class DijkstraGTest : public ::testing::Test {
public:
    using GraphT = GraphT_;
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    using DijkstraT = GenericDijkstra<GraphT>;
};

using DijkstraTestTypes =
    ::testing::Types<Graph, AdjListGraph<int, float>, AdjListGraph<uint64_t, uint64_t>,
                     AdjListGraph<uint32_t, uint8_t>>;

TYPED_TEST_SUITE(DijkstraGTest, DijkstraTestTypes, );

TYPED_TEST(DijkstraGTest, testThrowsForInvalidSourceOrTarget) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using DijkstraT = typename TestFixture::DijkstraT;

    const GraphT emptyGraph(0);
    EXPECT_THAT([&]() { DijkstraT(emptyGraph, NodeT{0}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));

    GraphT G(3, true);
    G.removeNode(NodeT{1});
    EXPECT_THAT([&]() { DijkstraT(G, NodeT{5}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));
    EXPECT_THAT([&]() { DijkstraT(G, NodeT{1}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));
    EXPECT_THAT([&]() { DijkstraT(G, NodeT{0}, false, false, NodeT{5}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));
    EXPECT_THAT([&]() { DijkstraT(G, NodeT{0}, false, false, NodeT{1}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));

    DijkstraT sssp(G, NodeT{0});
    EXPECT_THAT([&]() { sssp.setSource(NodeT{5}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));
    EXPECT_THAT([&]() { sssp.setTarget(NodeT{5}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("node not in the graph")));
}

TYPED_TEST(DijkstraGTest, testStoreOptionsDisabledAndRelaxation) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(4, true, true);
    G.addEdge(NodeT{0}, NodeT{2}, EdgeWeightT{10});
    G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{1});
    G.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{2});
    G.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{3});

    DijkstraT sssp(G, NodeT{0}, false, false);
    sssp.run();

    EXPECT_THAT(sssp.getDistances(),
                ElementsAre(EdgeWeightT{0}, EdgeWeightT{1}, EdgeWeightT{3}, EdgeWeightT{6}));
    EXPECT_EQ(sssp.getReachableNodes(), count{4});
    EXPECT_DOUBLE_EQ(sssp.getSumOfDistances(), 10.0);
    EXPECT_THAT([&]() { sssp.getPredecessors(NodeT{2}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("predecessors have not been stored")));
    EXPECT_THAT([&]() { sssp.getPath(NodeT{2}); },
                ThrowsMessage<std::runtime_error>(HasSubstr("paths have not been stored")));
    EXPECT_THAT(
        [&]() { sssp.numberOfPaths(NodeT{2}); },
        ThrowsMessage<std::runtime_error>(HasSubstr("number of paths have not been stored")));
    EXPECT_THAT(
        [&]() { sssp.getNodesSortedByDistance(); },
        ThrowsMessage<std::runtime_error>(HasSubstr("Nodes sorted by distance have not been")));
}

TYPED_TEST(DijkstraGTest, testNodesSortedByDistance) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(8, true);
    G.addEdge(NodeT{0}, NodeT{2}, EdgeWeightT{2});
    G.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{5});
    G.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{1});
    G.addEdge(NodeT{2}, NodeT{4}, EdgeWeightT{4});
    G.addEdge(NodeT{3}, NodeT{5}, EdgeWeightT{2});
    G.addEdge(NodeT{4}, NodeT{5}, EdgeWeightT{1});
    G.addEdge(NodeT{5}, NodeT{6}, EdgeWeightT{3});
    G.addEdge(NodeT{5}, NodeT{7}, EdgeWeightT{6});
    G.addEdge(NodeT{0}, NodeT{6}, EdgeWeightT{2});

    DijkstraT sssp(G, NodeT{5}, true, true);
    sssp.run();

    const std::vector<NodeT> &sorted = sssp.getNodesSortedByDistance();
    ASSERT_THAT(sorted, SizeIs(8));
    EXPECT_EQ(sorted.front(), NodeT{5});
    for (std::size_t i = 0; i + 1 < sorted.size(); ++i) {
        EXPECT_LE(sssp.distance(sorted[i]), sssp.distance(sorted[i + 1]));
    }
}

TYPED_TEST(DijkstraGTest, testWeightedRelaxationAndEqualShortestPaths) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(6, true, true);
    G.addEdge(NodeT{0}, NodeT{3}, EdgeWeightT{10});
    G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{2});
    G.addEdge(NodeT{0}, NodeT{2}, EdgeWeightT{3});
    G.addEdge(NodeT{1}, NodeT{3}, EdgeWeightT{4});
    G.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{3});
    G.addEdge(NodeT{3}, NodeT{4}, EdgeWeightT{1});
    G.addEdge(NodeT{0}, NodeT{0}, EdgeWeightT{5});

    DijkstraT sssp(G, NodeT{0}, true, true);
    sssp.run();

    constexpr EdgeWeightT infDist = std::numeric_limits<EdgeWeightT>::max();
    EXPECT_THAT(sssp.getDistances(), ElementsAre(EdgeWeightT{0}, EdgeWeightT{2}, EdgeWeightT{3},
                                                 EdgeWeightT{6}, EdgeWeightT{7}, infDist));
    EXPECT_EQ(sssp.getReachableNodes(), count{5});
    EXPECT_DOUBLE_EQ(sssp.getSumOfDistances(), 18.0);
    EXPECT_THAT(sssp.getNodesSortedByDistance(),
                ElementsAre(NodeT{0}, NodeT{1}, NodeT{2}, NodeT{3}, NodeT{4}));
    EXPECT_THAT(sssp.getPredecessors(NodeT{3}), UnorderedElementsAre(NodeT{1}, NodeT{2}));
    EXPECT_TRUE(sssp.numberOfPaths(NodeT{4}) == bigfloat(2));
    EXPECT_DOUBLE_EQ(sssp._numberOfPaths(NodeT{4}), 2.0);
    EXPECT_THAT(sssp.getPaths(NodeT{4}),
                ElementsAre(std::vector<NodeT>{NodeT{0}, NodeT{1}, NodeT{3}, NodeT{4}},
                            std::vector<NodeT>{NodeT{0}, NodeT{2}, NodeT{3}, NodeT{4}}));
    EXPECT_THAT(sssp.getPaths(NodeT{4}, false),
                ElementsAre(std::vector<NodeT>{NodeT{4}, NodeT{3}, NodeT{1}, NodeT{0}},
                            std::vector<NodeT>{NodeT{4}, NodeT{3}, NodeT{2}, NodeT{0}}));
    EXPECT_THAT(sssp.getPath(NodeT{5}), IsEmpty());
}

TYPED_TEST(DijkstraGTest, testFractionalWeights) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    if constexpr (!std::is_floating_point_v<EdgeWeightT>) {
        GTEST_SKIP() << "needs fractional weights";
    } else {
        GraphT G(4, true, true);
        G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{1.5});
        G.addEdge(NodeT{0}, NodeT{2}, EdgeWeightT{0.5});
        G.addEdge(NodeT{2}, NodeT{1}, EdgeWeightT{0.75});
        G.addEdge(NodeT{1}, NodeT{3}, EdgeWeightT{0.25});

        DijkstraT sssp(G, NodeT{0});
        sssp.run();

        EXPECT_EQ(sssp.distance(NodeT{0}), EdgeWeightT{0});
        EXPECT_EQ(sssp.distance(NodeT{2}), EdgeWeightT{0.5});
        EXPECT_EQ(sssp.distance(NodeT{1}), EdgeWeightT{1.25});
        EXPECT_EQ(sssp.distance(NodeT{3}), EdgeWeightT{1.5});
        EXPECT_THAT(sssp.getPath(NodeT{3}), ElementsAre(NodeT{0}, NodeT{2}, NodeT{1}, NodeT{3}));
    }
}

TYPED_TEST(DijkstraGTest, testGetAllShortestPaths) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(11, false);
    G.addEdge(NodeT{0}, NodeT{2});
    G.addEdge(NodeT{1}, NodeT{2});
    G.addEdge(NodeT{2}, NodeT{3});
    G.addEdge(NodeT{2}, NodeT{4});
    G.addEdge(NodeT{3}, NodeT{5});
    G.addEdge(NodeT{4}, NodeT{5});
    G.addEdge(NodeT{5}, NodeT{6});
    G.addEdge(NodeT{5}, NodeT{7});
    G.addEdge(NodeT{6}, NodeT{8});
    G.addEdge(NodeT{7}, NodeT{8});
    G.addEdge(NodeT{8}, NodeT{9});
    G.addEdge(NodeT{8}, NodeT{10});

    DijkstraT sssp(G, NodeT{0});
    sssp.run();

    EXPECT_EQ(sssp.distance(NodeT{9}), EdgeWeightT{6});
    EXPECT_TRUE(sssp.numberOfPaths(NodeT{9}) == bigfloat(4));
    EXPECT_DOUBLE_EQ(sssp._numberOfPaths(NodeT{9}), 4.0);
    EXPECT_THAT(sssp.getPredecessors(NodeT{5}), UnorderedElementsAre(NodeT{3}, NodeT{4}));

    const std::set<std::vector<NodeT>> paths = sssp.getPaths(NodeT{9});
    EXPECT_THAT(paths, ElementsAre(std::vector<NodeT>{NodeT{0}, NodeT{2}, NodeT{3}, NodeT{5},
                                                      NodeT{6}, NodeT{8}, NodeT{9}},
                                   std::vector<NodeT>{NodeT{0}, NodeT{2}, NodeT{3}, NodeT{5},
                                                      NodeT{7}, NodeT{8}, NodeT{9}},
                                   std::vector<NodeT>{NodeT{0}, NodeT{2}, NodeT{4}, NodeT{5},
                                                      NodeT{6}, NodeT{8}, NodeT{9}},
                                   std::vector<NodeT>{NodeT{0}, NodeT{2}, NodeT{4}, NodeT{5},
                                                      NodeT{7}, NodeT{8}, NodeT{9}}));
}

TYPED_TEST(DijkstraGTest, testDirectedAndMatchesBFSOnUnweighted) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(9, false, true);
    G.addEdge(NodeT{0}, NodeT{6});
    G.addEdge(NodeT{0}, NodeT{2});
    G.addEdge(NodeT{3}, NodeT{2});
    G.addEdge(NodeT{5}, NodeT{3});
    G.addEdge(NodeT{6}, NodeT{5});
    G.addEdge(NodeT{5}, NodeT{7});
    G.addEdge(NodeT{4}, NodeT{5});
    G.addEdge(NodeT{2}, NodeT{4});
    G.addEdge(NodeT{2}, NodeT{1});

    DijkstraT dij(G, NodeT{0});
    dij.run();
    BreadthFirstSearch<GraphT> bfs(G, NodeT{0});
    bfs.run();

    constexpr EdgeWeightT infDist = std::numeric_limits<EdgeWeightT>::max();
    EXPECT_THAT(dij.getDistances(), ElementsAre(EdgeWeightT{0}, EdgeWeightT{2}, EdgeWeightT{1},
                                                EdgeWeightT{3}, EdgeWeightT{2}, EdgeWeightT{2},
                                                EdgeWeightT{1}, EdgeWeightT{3}, infDist));
    EXPECT_EQ(dij.getDistances(), bfs.getDistances());
    EXPECT_EQ(dij.getReachableNodes(), bfs.getReachableNodes());
    EXPECT_DOUBLE_EQ(dij.getSumOfDistances(), bfs.getSumOfDistances());
    G.forNodes([&](NodeT u) { EXPECT_TRUE(dij.numberOfPaths(u) == bfs.numberOfPaths(u)); });
}

TYPED_TEST(DijkstraGTest, testTargetStoppingAndRerunAfterGraphGrowth) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(6, true);
    G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{1});
    G.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{2});
    G.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{3});
    G.addEdge(NodeT{3}, NodeT{5}, EdgeWeightT{4});
    G.removeNode(NodeT{4});

    DijkstraT sssp(G, NodeT{0}, true, true, NodeT{0});
    sssp.run();
    EXPECT_EQ(sssp.distance(NodeT{0}), EdgeWeightT{0});
    EXPECT_EQ(sssp.getReachableNodes(), count{1});
    EXPECT_DOUBLE_EQ(sssp.getSumOfDistances(), 0.0);
    EXPECT_THAT(sssp.getNodesSortedByDistance(), ElementsAre(NodeT{0}));

    sssp.setTarget(NodeT{2});
    sssp.run();

    constexpr EdgeWeightT infDist = std::numeric_limits<EdgeWeightT>::max();
    EXPECT_EQ(sssp.distance(NodeT{2}), EdgeWeightT{3});
    EXPECT_EQ(sssp.distance(NodeT{4}), infDist);
    EXPECT_EQ(sssp.distance(NodeT{5}), infDist);
    EXPECT_THAT(sssp.getNodesSortedByDistance(), ElementsAre(NodeT{0}, NodeT{1}, NodeT{2}));
    EXPECT_THAT(sssp.getPath(NodeT{2}), ElementsAre(NodeT{0}, NodeT{1}, NodeT{2}));

    const NodeT isolated = G.addNode();
    const NodeT extended = G.addNode();
    G.addEdge(NodeT{5}, extended, EdgeWeightT{2});

    sssp.setSource(NodeT{2});
    sssp.setTarget(isolated);
    sssp.run();
    EXPECT_EQ(sssp.distance(isolated), infDist);
    EXPECT_EQ(sssp.distance(extended), EdgeWeightT{9});
    EXPECT_THAT(sssp.getPath(isolated), IsEmpty());
    EXPECT_THAT(sssp.getPath(extended), ElementsAre(NodeT{2}, NodeT{3}, NodeT{5}, extended));
}

TYPED_TEST(DijkstraGTest, testIntegralDistanceOverflowThrows) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    if constexpr (!std::is_integral_v<EdgeWeightT>) {
        GTEST_SKIP() << "needs integral weights";
    } else {
        constexpr EdgeWeightT infDist = std::numeric_limits<EdgeWeightT>::max();
        const EdgeWeightT half = static_cast<EdgeWeightT>(infDist / 2);

        GraphT hitsInf(3, true, true);
        hitsInf.addEdge(NodeT{0}, NodeT{1}, half);
        hitsInf.addEdge(NodeT{1}, NodeT{2}, static_cast<EdgeWeightT>(infDist - half));
        DijkstraT hitsInfAlgo(hitsInf, NodeT{0});
        EXPECT_THAT([&]() { hitsInfAlgo.run(); },
                    ThrowsMessage<std::overflow_error>(HasSubstr("overflows")));

        GraphT wraps(3, true, true);
        wraps.addEdge(NodeT{0}, NodeT{1}, static_cast<EdgeWeightT>(half + 1));
        wraps.addEdge(NodeT{1}, NodeT{2}, static_cast<EdgeWeightT>(half + 1));
        DijkstraT wrapsAlgo(wraps, NodeT{0});
        EXPECT_THAT([&]() { wrapsAlgo.run(); },
                    ThrowsMessage<std::overflow_error>(HasSubstr("overflows")));

        if constexpr (std::is_same_v<EdgeWeightT, uint8_t>) {
            GraphT maxValidPath(255, false, true);
            for (NodeT u = 0; u < 254; ++u) {
                maxValidPath.addEdge(u, static_cast<NodeT>(u + 1));
            }
            DijkstraT validAlgo(maxValidPath, NodeT{0});
            validAlgo.run();
            EXPECT_EQ(validAlgo.distance(NodeT{254}), EdgeWeightT{254});

            GraphT overflowPath(257, false, true);
            for (NodeT u = 0; u < 256; ++u) {
                overflowPath.addEdge(u, static_cast<NodeT>(u + 1));
            }
            DijkstraT overflowAlgo(overflowPath, NodeT{0});
            EXPECT_THAT([&]() { overflowAlgo.run(); },
                        ThrowsMessage<std::overflow_error>(HasSubstr("overflows")));
        }
    }
}

TYPED_TEST(DijkstraGTest, testOverflowingRelaxationsAreSkipped) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    if constexpr (!std::is_integral_v<EdgeWeightT>) {
        GTEST_SKIP() << "needs integral weights";
    } else {
        constexpr EdgeWeightT infDist = std::numeric_limits<EdgeWeightT>::max();
        const EdgeWeightT large = static_cast<EdgeWeightT>(infDist - 10);

        // The reverse edge from node 1 back to node 0 overflows.
        GraphT undirected(2, true);
        undirected.addEdge(NodeT{0}, NodeT{1}, large);
        DijkstraT reverseEdge(undirected, NodeT{0});
        reverseEdge.run();
        EXPECT_THAT(reverseEdge.getDistances(), ElementsAre(EdgeWeightT{0}, large));

        // The path 0-1-3 overflows before 0-2-3 reaches node 3.
        GraphT detour(4, true, true);
        detour.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{20});
        detour.addEdge(NodeT{0}, NodeT{2}, EdgeWeightT{30});
        detour.addEdge(NodeT{1}, NodeT{3}, large);
        detour.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{5});
        DijkstraT laterPath(detour, NodeT{0});
        laterPath.run();
        EXPECT_THAT(laterPath.getDistances(),
                    ElementsAre(EdgeWeightT{0}, EdgeWeightT{20}, EdgeWeightT{30}, EdgeWeightT{35}));
        EXPECT_THAT(laterPath.getPredecessors(NodeT{3}), ElementsAre(NodeT{2}));

        // The search stops at node 2, so the overflow on the way to node 3 does not matter.
        detour.removeEdge(NodeT{2}, NodeT{3});
        DijkstraT stopsAtTarget(detour, NodeT{0}, true, false, NodeT{2});
        stopsAtTarget.run();
        EXPECT_EQ(stopsAtTarget.distance(NodeT{2}), EdgeWeightT{30});
    }
}

TYPED_TEST(DijkstraGTest, testFailedRerunIsNotFinished) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    if constexpr (!std::is_integral_v<EdgeWeightT>) {
        GTEST_SKIP() << "needs integral weights";
    } else {
        GraphT G(3, true, true);
        G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{1});
        DijkstraT sssp(G, NodeT{0});
        sssp.run();
        ASSERT_TRUE(sssp.hasFinished());

        G.addEdge(NodeT{1}, NodeT{2}, std::numeric_limits<EdgeWeightT>::max());
        EXPECT_THAT([&]() { sssp.run(); },
                    ThrowsMessage<std::overflow_error>(HasSubstr("overflows")));
        EXPECT_FALSE(sssp.hasFinished());
    }
}

TYPED_TEST(DijkstraGTest, testMoveDoesNotCopyResults) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(2, true);
    G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{3});

    DijkstraT original(G, NodeT{0});
    original.run();
    const EdgeWeightT *distances = original.getDistances().data();

    DijkstraT moved(std::move(original));
    EXPECT_EQ(moved.getDistances().data(), distances);

    DijkstraT moveAssigned(G, NodeT{1});
    moveAssigned = std::move(moved);
    EXPECT_EQ(moveAssigned.getDistances().data(), distances);
    EXPECT_THAT(moveAssigned.getDistances(), ElementsAre(EdgeWeightT{0}, EdgeWeightT{3}));
}

TYPED_TEST(DijkstraGTest, testCopyAndMove) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;
    using DijkstraT = typename TestFixture::DijkstraT;

    GraphT G(4, true, true);
    G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{1});
    G.addEdge(NodeT{1}, NodeT{2}, EdgeWeightT{2});
    G.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{3});
    G.addEdge(NodeT{0}, NodeT{3}, EdgeWeightT{10});

    DijkstraT original(G, NodeT{0});
    original.run();

    DijkstraT copied(original);
    copied.setSource(NodeT{1});
    copied.run();
    EXPECT_EQ(copied.distance(NodeT{3}), EdgeWeightT{5});
    EXPECT_EQ(original.distance(NodeT{3}), EdgeWeightT{6});

    DijkstraT copyAssigned(G, NodeT{3});
    copyAssigned = copied;
    copyAssigned.setSource(NodeT{0});
    copyAssigned.run();
    EXPECT_EQ(copyAssigned.distance(NodeT{3}), EdgeWeightT{6});

    std::vector<DijkstraT> algorithms;
    algorithms.emplace_back(G, NodeT{0});
    algorithms.emplace_back(G, NodeT{1});
    DijkstraT moved(std::move(algorithms.front()));
    moved.run();
    EXPECT_EQ(moved.distance(NodeT{3}), EdgeWeightT{6});

    DijkstraT moveAssigned(G, NodeT{2});
    moveAssigned = std::move(algorithms.back());
    moveAssigned.run();
    EXPECT_EQ(moveAssigned.distance(NodeT{3}), EdgeWeightT{5});
}

TEST(DijkstraAliasGTest, testDefaultAliasAndTypeTraits) {
    static_assert(std::is_same_v<Dijkstra, GenericDijkstra<Graph>>);
    static_assert(std::is_copy_constructible_v<Dijkstra>);
    static_assert(std::is_copy_assignable_v<Dijkstra>);
    static_assert(std::is_move_constructible_v<Dijkstra>);
    static_assert(std::is_move_assignable_v<Dijkstra>);

    Graph G(4, true);
    G.addEdge(0, 1, 1.5);
    G.addEdge(1, 2, 2.5);
    G.addEdge(0, 2, 5.0);

    Dijkstra sssp(G, 0);
    sssp.run();
    EXPECT_DOUBLE_EQ(sssp.distance(2), 4.0);
    EXPECT_EQ(sssp.getReachableNodes(), count{3});
    EXPECT_THAT(sssp.getPath(2), ElementsAre(node{0}, node{1}, node{2}));
}

} // namespace
} // namespace NetworKit
