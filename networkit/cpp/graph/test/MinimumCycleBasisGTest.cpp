#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Parallelism.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/graph/AdjListGraph.hpp>
#include <networkit/graph/MinimumCycleBasis.hpp>
#include <networkit/structures/GenericUnionFind.hpp>

namespace NetworKit {

namespace {

using ::testing::AnyOf;
using ::testing::Each;
using ::testing::ElementsAre;
using ::testing::Ge;
using ::testing::HasSubstr;
using ::testing::IsEmpty;
using ::testing::SizeIs;
using ::testing::ThrowsMessage;
using ::testing::UnorderedElementsAre;

template <class NodeT_, class EdgeWeightT_>
struct MinimumCycleBasisConfig {
    using NodeT = NodeT_;
    using EdgeWeightT = EdgeWeightT_;
};

// The test graphs have at most 64 edges, so that a set of edges fits into one word.
template <class TestT>
class MinimumCycleBasisGTest : public testing::Test {
public:
    using NodeT = typename TestT::NodeT;
    using EdgeWeightT = typename TestT::EdgeWeightT;
    using GraphT = AdjListGraph<NodeT, EdgeWeightT>;
    using BasisT = MinimumCycleBasis<GraphT>;
    using WeightSumT = typename BasisT::WeightSumT;

    // Adds the set of edges to the linearly independent sets, unless it depends on them.
    static bool addIfIndependent(std::vector<uint64_t> &independent, uint64_t edges) {
        for (const uint64_t other : independent) {
            edges = std::min(edges, edges ^ other);
        }
        if (edges == 0) {
            return false;
        }
        independent.push_back(edges);
        return true;
    }

    // The weight of a minimum cycle basis, found by enumerating all simple cycles.
    static WeightSumT bruteForceWeight(GraphT G) {
        G.indexEdges();
        std::vector<std::pair<WeightSumT, uint64_t>> allCycles;
        std::vector<bool> onPath(G.upperNodeIdBound(), false);
        // Extends a path from start to u through nodes greater than start.
        const std::function<void(NodeT, NodeT, count, WeightSumT, uint64_t)> extend =
            [&](NodeT start, NodeT u, count length, WeightSumT weight, uint64_t edges) -> void {
            onPath[u] = true;
            G.forNeighborsOf(u, [&](NodeT, NodeT v, EdgeWeightT w, edgeid id) -> void {
                const WeightSumT newWeight = weight + static_cast<WeightSumT>(w);
                const uint64_t newEdges = edges | (uint64_t{1} << id);
                if (v == start && (length != 2)) {
                    allCycles.emplace_back(newWeight, newEdges);
                } else if (v > start && !onPath[v]) {
                    extend(start, v, length + 1, newWeight, newEdges);
                }
            });
            onPath[u] = false;
        };
        G.forNodes([&](NodeT start) -> void { extend(start, start, 1, 0, 0); });

        std::ranges::sort(allCycles);
        std::vector<uint64_t> basis;
        WeightSumT totalWeight = 0;
        for (const auto &[weight, edges] : allCycles) {
            if (addIfIndependent(basis, edges)) {
                totalWeight += weight;
            }
        }
        return totalWeight;
    }

    // Expects linearly independent simple cycles of G, as many as the cycle space has dimensions.
    static void expectValidBasis(GraphT G, const BasisT &algo) {
        G.indexEdges();
        GenericUnionFind<NodeT> components(G.upperNodeIdBound());
        count numberOfComponents = G.numberOfNodes();
        G.forEdges([&](NodeT u, NodeT v, EdgeWeightT, edgeid) -> void {
            if (components.find(u) != components.find(v)) {
                components.merge(u, v);
                --numberOfComponents;
            }
        });
        const auto &cycles = algo.getCycles();
        EXPECT_THAT(cycles, SizeIs(G.numberOfEdges() + numberOfComponents - G.numberOfNodes()));

        std::vector<uint64_t> independent;
        WeightSumT totalWeight = 0;
        for (const std::vector<NodeT> &cycle : cycles) {
            // Two nodes would walk the same edge forth and back.
            ASSERT_THAT(cycle, SizeIs(AnyOf(1, Ge(3))));
            std::vector<NodeT> sorted = cycle;
            std::ranges::sort(sorted);
            EXPECT_EQ(std::ranges::adjacent_find(sorted), sorted.end()) << "repeated node";

            uint64_t edges = 0;
            for (std::size_t i = 0; i < cycle.size(); ++i) {
                const NodeT u = cycle[i];
                const NodeT v = cycle[(i + 1) % cycle.size()];
                ASSERT_TRUE(G.hasEdge(u, v));
                edges |= uint64_t{1} << G.edgeId(u, v);
                totalWeight += static_cast<WeightSumT>(G.weight(u, v));
            }
            EXPECT_TRUE(addIfIndependent(independent, edges));
        }
        EXPECT_EQ(algo.getTotalWeight(), totalWeight);
    }

    // Expects that the constructor rejects the graph with a message that contains the given one.
    static void expectRejected(const GraphT &G, const std::string &message) {
        EXPECT_THAT([&]() -> void { BasisT algo(G); },
                    ThrowsMessage<std::runtime_error>(HasSubstr(message)));
    }

    static GraphT grid(NodeT rows, NodeT columns) {
        GraphT G(rows * columns);
        for (NodeT r = 0; r < rows; ++r) {
            for (NodeT c = 0; c < columns; ++c) {
                if (c + 1 < columns) {
                    G.addEdge(r * columns + c, r * columns + c + 1);
                }
                if (r + 1 < rows) {
                    G.addEdge(r * columns + c, (r + 1) * columns + c);
                }
            }
        }
        return G;
    }
};

TYPED_TEST_SUITE_P(MinimumCycleBasisGTest);

TYPED_TEST_P(MinimumCycleBasisGTest, testForestHasNoCycles) {
    typename TestFixture::GraphT G(6);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(1, 3);

    typename TestFixture::BasisT algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(), IsEmpty());
    EXPECT_EQ(algo.getTotalWeight(), typename TestFixture::WeightSumT{0});

    typename TestFixture::GraphT empty(0);
    typename TestFixture::BasisT algoEmpty(empty);
    algoEmpty.run();
    EXPECT_THAT(algoEmpty.getCycles(), IsEmpty());
}

TYPED_TEST_P(MinimumCycleBasisGTest, testRing) {
    using NodeT = typename TestFixture::NodeT;

    typename TestFixture::GraphT G(5);
    for (NodeT u = 0; u < 5; ++u) {
        G.addEdge(u, (u + 1) % 5);
    }

    typename TestFixture::BasisT algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(), ElementsAre(UnorderedElementsAre(0, 1, 2, 3, 4)));
    TestFixture::expectValidBasis(G, algo);
}

TYPED_TEST_P(MinimumCycleBasisGTest, testGridHasSquares) {
    // The 6 unit squares are the only basis of weight 24.
    const auto G = TestFixture::grid(3, 4);

    typename TestFixture::BasisT algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(), Each(SizeIs(4)));
    EXPECT_EQ(algo.getTotalWeight(), typename TestFixture::WeightSumT{24});
    TestFixture::expectValidBasis(G, algo);
}

TYPED_TEST_P(MinimumCycleBasisGTest, testCompleteGraphHasTriangles) {
    using NodeT = typename TestFixture::NodeT;

    typename TestFixture::GraphT G(6);
    for (NodeT u = 0; u < 6; ++u) {
        for (NodeT v = u + 1; v < 6; ++v) {
            G.addEdge(u, v);
        }
    }

    typename TestFixture::BasisT algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(), Each(SizeIs(3)));
    EXPECT_EQ(algo.getTotalWeight(), typename TestFixture::WeightSumT{30});
    TestFixture::expectValidBasis(G, algo);
}

TYPED_TEST_P(MinimumCycleBasisGTest, testWeightsDecide) {
    using BasisT = typename TestFixture::BasisT;
    using WeightSumT = typename TestFixture::WeightSumT;

    // A square with a heavy diagonal. With unit weights, the two triangles are the lightest
    // basis. With these weights, the square replaces one of them.
    typename TestFixture::GraphT G(4, true);
    G.addEdge(0, 1, 1);
    G.addEdge(1, 2, 1);
    G.addEdge(2, 3, 1);
    G.addEdge(3, 0, 1);
    G.addEdge(0, 2, 10);

    BasisT algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(), UnorderedElementsAre(SizeIs(4), SizeIs(3)));
    EXPECT_EQ(algo.getTotalWeight(), WeightSumT{16});
    TestFixture::expectValidBasis(G, algo);

    typename TestFixture::GraphT unweighted(G, false, false);
    BasisT algoUnweighted(unweighted);
    algoUnweighted.run();

    EXPECT_THAT(algoUnweighted.getCycles(), Each(SizeIs(3)));
    EXPECT_EQ(algoUnweighted.getTotalWeight(), WeightSumT{6});
}

TYPED_TEST_P(MinimumCycleBasisGTest, testRandomGraphsAgainstBruteForce) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;

    Aux::Random::setSeed(42, false);
    for (int round = 0; round < 40; ++round) {
        // Sparse to dense, weighted in every other round. Edge ids are present in every third.
        const NodeT n = 8;
        const bool weighted = round % 2 == 1;
        const double density = 0.2 + 0.02 * round;
        GraphT G(n, weighted);
        for (NodeT u = 0; u < n; ++u) {
            for (NodeT v = u + 1; v < n; ++v) {
                if (Aux::Random::real() < density) {
                    G.addEdge(u, v, static_cast<EdgeWeightT>(Aux::Random::integer(1, 4)));
                }
            }
        }
        if (round % 3 == 0) {
            G.indexEdges();
        }

        typename TestFixture::BasisT algo(G);
        algo.run();

        TestFixture::expectValidBasis(G, algo);
        EXPECT_EQ(algo.getTotalWeight(), TestFixture::bruteForceWeight(G)) << "round " << round;
    }
}

TYPED_TEST_P(MinimumCycleBasisGTest, testComponentsSelfLoopsAndDeletedNodes) {
    using NodeT = typename TestFixture::NodeT;

    // Two triangles that share node 2, a self-loop at node 4, and a triangle in a second
    // component next to the deleted node 5.
    typename TestFixture::GraphT G(9);
    for (const auto &[u, v] : std::vector<std::pair<NodeT, NodeT>>{
             {0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 2}, {4, 4}, {6, 7}, {7, 8}, {8, 6}}) {
        G.addEdge(u, v);
    }
    G.removeNode(5);

    typename TestFixture::BasisT algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(),
                UnorderedElementsAre(ElementsAre(4), SizeIs(3), SizeIs(3), SizeIs(3)));
    EXPECT_EQ(algo.getTotalWeight(), typename TestFixture::WeightSumT{10});
    TestFixture::expectValidBasis(G, algo);
}

TYPED_TEST_P(MinimumCycleBasisGTest, testNumberOfThreadsDoesNotChangeTheResult) {
    const auto G = TestFixture::grid(5, 6);
    const int maxThreads = Aux::getMaxNumberOfThreads();

    Aux::setNumberOfThreads(1);
    typename TestFixture::BasisT sequential(G);
    sequential.run();
    Aux::setNumberOfThreads(maxThreads);
    typename TestFixture::BasisT parallel(G);
    parallel.run();
    parallel.run();

    EXPECT_EQ(sequential.getCycles(), parallel.getCycles());
}

TYPED_TEST_P(MinimumCycleBasisGTest, testInvalidInput) {
    using GraphT = typename TestFixture::GraphT;
    using BasisT = typename TestFixture::BasisT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;

    TestFixture::expectRejected(GraphT(2, false, true), "must be undirected");

    GraphT zeroWeight(2, true);
    zeroWeight.addEdge(0, 1, 0);
    TestFixture::expectRejected(zeroWeight, "must be positive");

    if constexpr (std::is_signed_v<EdgeWeightT>) {
        GraphT negative(2, true);
        negative.addEdge(0, 1, -1);
        TestFixture::expectRejected(negative, "must be positive");
    }

    // The two edges between the nodes 0 and 1 share an id at node 0.
    GraphT parallelEdges(3);
    for (const auto &[u, v] :
         std::vector<std::pair<NodeT, NodeT>>{{0, 1}, {1, 2}, {2, 0}, {0, 1}}) {
        parallelEdges.addEdge(u, v);
    }
    TestFixture::expectRejected(parallelEdges, "must not have parallel edges");

    if constexpr (std::numeric_limits<EdgeWeightT>::has_infinity) {
        GraphT infinite(2, true);
        infinite.addEdge(0, 1, std::numeric_limits<EdgeWeightT>::infinity());
        TestFixture::expectRejected(infinite, "must be finite");
    }

    // Opposite nodes of this ring are at infinite distance, if sums have the type of the weights.
    if constexpr (std::is_floating_point_v<EdgeWeightT>
                  && std::is_same_v<EdgeWeightT, typename TestFixture::WeightSumT>) {
        GraphT ring(4, true);
        for (NodeT u = 0; u < 4; ++u) {
            ring.addEdge(u, (u + 1) % 4, 0.75 * std::numeric_limits<EdgeWeightT>::max());
        }
        BasisT overflowing(ring);
        EXPECT_THAT([&]() -> void { overflowing.run(); },
                    ThrowsMessage<std::runtime_error>(HasSubstr("overflow")));
    }

    GraphT G(2);
    BasisT algo(G);
    EXPECT_THAT([&]() -> void { algo.getCycles(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
    EXPECT_THAT([&]() -> void { algo.getTotalWeight(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
}

REGISTER_TYPED_TEST_SUITE_P(MinimumCycleBasisGTest, testForestHasNoCycles, testRing,
                            testGridHasSquares, testCompleteGraphHasTriangles, testWeightsDecide,
                            testRandomGraphsAgainstBruteForce,
                            testComponentsSelfLoopsAndDeletedNodes,
                            testNumberOfThreadsDoesNotChangeTheResult, testInvalidInput);

using MinimumCycleBasisTestTypes =
    ::testing::Types<MinimumCycleBasisConfig<node, edgeweight>,
                     MinimumCycleBasisConfig<uint32_t, float>,
                     MinimumCycleBasisConfig<uint64_t, uint64_t>, MinimumCycleBasisConfig<int, int>,
                     MinimumCycleBasisConfig<uint16_t, uint8_t>>;

INSTANTIATE_TYPED_TEST_SUITE_P(TestMinimumCycleBasis, MinimumCycleBasisGTest,
                               MinimumCycleBasisTestTypes, );

TEST(MinimumCycleBasisForestGTest, testLargeForestNeedsNoTrees) {
    // The trees of all roots would take 320 GB.
    const node n = 200000;
    AdjListGraph<node, edgeweight> G(n);
    for (node u = 0; u + 1 < n; ++u) {
        G.addEdge(u, u + 1);
    }
    G.addEdge(7, 7);

    MinimumCycleBasis<AdjListGraph<node, edgeweight>> algo(G);
    algo.run();

    EXPECT_THAT(algo.getCycles(), ElementsAre(ElementsAre(7)));
}

} // namespace

} // namespace NetworKit
