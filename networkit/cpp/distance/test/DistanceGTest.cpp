/*
 * DistanceGTest.cpp
 *
 *  Created on: Sep 04, 2015
 *      Author: Maximilian Vogel
 */

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>
#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/components/StronglyConnectedComponents.hpp>
#include <networkit/distance/APSP.hpp>
#include <networkit/distance/AStar.hpp>
#include <networkit/distance/AdamicAdarDistance.hpp>
#include <networkit/distance/AlgebraicDistance.hpp>
#include <networkit/distance/BFS.hpp>
#include <networkit/distance/BidirectionalBFS.hpp>
#include <networkit/distance/BidirectionalDijkstra.hpp>
#include <networkit/distance/Diameter.hpp>
#include <networkit/distance/Dijkstra.hpp>
#include <networkit/distance/DynPrunedLandmarkLabeling.hpp>
#include <networkit/distance/Eccentricity.hpp>
#include <networkit/distance/EffectiveDiameter.hpp>
#include <networkit/distance/EffectiveDiameterApproximation.hpp>
#include <networkit/distance/HopPlotApproximation.hpp>
#include <networkit/distance/IncompleteDijkstra.hpp>
#include <networkit/distance/JaccardDistance.hpp>
#include <networkit/distance/MultiTargetBFS.hpp>
#include <networkit/distance/MultiTargetDijkstra.hpp>
#include <networkit/distance/NeighborhoodFunction.hpp>
#include <networkit/distance/NeighborhoodFunctionApproximation.hpp>
#include <networkit/distance/NeighborhoodFunctionHeuristic.hpp>
#include <networkit/distance/PrunedLandmarkLabeling.hpp>
#include <networkit/distance/SPSP.hpp>
#include <networkit/distance/Volume.hpp>

#include <networkit/generators/DorogovtsevMendesGenerator.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>

#include "../DirectedEccentricityBounds.hpp"
#include "../VertexDiameterBound.hpp"

namespace NetworKit {

using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class DistanceGTest : public testing::TestWithParam<std::pair<bool, bool>> {

protected:
    static constexpr auto infdist = std::numeric_limits<edgeweight>::max();

    bool isDirected() const noexcept;
    bool isWeighted() const noexcept;

    Graph generateERGraph(count n, double p) const {
        auto G = ErdosRenyiGenerator(n, p, isDirected()).generate();
        if (isWeighted()) {
            G = GraphTools::toWeighted(G);
            G.forEdges([&G](node u, node v) { G.setWeight(u, v, Aux::Random::probability()); });
        }

        return G;
    }

    // Compares the distances of all ordered node pairs with APSP. forNodePairs only visits s < t,
    // which is not enough for directed graphs.
    static void expectExactDistances(const Graph &G, const PrunedLandmarkLabeling &pll) {
        APSP apsp(G);
        apsp.run();
        G.forNodes([&](node s) -> void {
            G.forNodes([&](node t) -> void {
                const double dist = apsp.getDistance(s, t);
                if (dist == std::numeric_limits<double>::max()) {
                    EXPECT_EQ(pll.query(s, t), none);
                } else {
                    EXPECT_EQ(pll.query(s, t), dist);
                }
            });
        });
    }

    Graph generatePathGraphWithoutNodeZero() const {
        Graph G(4, isWeighted(), isDirected());
        G.addEdge(1, 2);
        G.addEdge(2, 3);
        G.removeNode(0);
        return G;
    }
};

constexpr edgeweight DistanceGTest::infdist;

INSTANTIATE_TEST_SUITE_P(InstantiationName, DistanceGTest,
                         testing::Values(std::make_pair(false, false), std::make_pair(true, false),
                                         std::make_pair(false, true), std::make_pair(true, true)));

bool DistanceGTest::isWeighted() const noexcept {
    return GetParam().first;
}

bool DistanceGTest::isDirected() const noexcept {
    return GetParam().second;
}

TEST_F(DistanceGTest, testVertexDiameterPedantically) {
    DorogovtsevMendesGenerator generator(1000);
    Graph G1 = generator.generate();
    Graph G = Graph(G1, true, false);
    Diameter diam(G, DiameterAlgo::ESTIMATED_PEDANTIC);
    diam.run();
    count vd = diam.getDiameter().first;
    EXPECT_EQ(1000, vd);
}

TEST_F(DistanceGTest, testAStarEqualSourceAndTargetDistanceZero) {
    Graph G(5);
    std::vector<double> distanceHeu = {1.0, 2.0, 3.0, 4.0, 5.0};

    AStar astar(G, distanceHeu, /*source*/ 0, /*target*/ 0);
    astar.run();
    EXPECT_DOUBLE_EQ(astar.getDistance(), /* expected_result */ 0.0);
}

TEST_F(DistanceGTest, testAStarInvalidSourceNode) {
    Graph G(5);
    std::vector<double> distanceHeu = {1.0, 2.0, 3.0, 4.0, 5.0};

    EXPECT_THROW(
        { AStar astar(G, distanceHeu, /*invalid_source*/ 6, /*target*/ 0); }, std::runtime_error);
}

TEST_F(DistanceGTest, testAStarInvalidTargetNode) {
    Graph G(5);
    std::vector<double> distanceHeu = {1.0, 2.0, 3.0, 4.0, 5.0};

    EXPECT_THROW(
        { AStar astar(G, distanceHeu, /*source*/ 0, /*invalid_target*/ 6); }, std::runtime_error);
}

TEST_F(DistanceGTest, testAStarConstructorThrowsMismatchHeuristicAndNodeCount) {
    Graph G(5);
    std::vector<double> distanceHeu = {1.0, 2.0}; // size mismatch (2 instead of 5)

    EXPECT_THROW(
        { AStar astar_bad(G, distanceHeu, /*source*/ 0, /*target*/ 1); }, std::runtime_error);
}

TEST_F(DistanceGTest, testAStar) {
    // Builds a mesh graph with the given number of rows and columns
    auto buildMesh = [](count rows, count cols) -> Graph {
        Graph G(rows * cols, false, false);

        for (count i = 0; i < rows; ++i) {
            for (count j = 0; j < cols; ++j) {
                if (j < cols - 1) {
                    G.addEdge(i * cols + j, i * cols + j + 1);
                }
                if (i < rows - 1) {
                    G.addEdge(i * cols + j, (i + 1) * cols + j);
                }
            }
        }

        return G;
    };

    // Test AStar on a mesh for every pair of nodes (u, v), u != v.
    auto testMesh = [&](count rows, count cols) {
        auto G = buildMesh(rows, cols);

        // Test AStar for every pair.
        G.forNodePairs([&](node source, node target) {
            // Three distance heuristics
            std::vector<double> zeroDist(rows * cols, 0);
            std::vector<double> exactDist(rows * cols);
            std::vector<double> eucledianDist(rows * cols);
            for (node u = 0; u < rows * cols; ++u) {
                count rowU = u / cols;
                count colU = u % cols;
                count rowT = target / cols;
                count colT = target % cols;
                exactDist[u] = static_cast<double>((rowU > rowT ? rowU - rowT : rowT - rowU)
                                                   + (colU > colT ? colU - colT : colT - colU));
                double rowDiff =
                    std::abs(static_cast<double>(u / cols) - static_cast<double>(rowT));
                double colDiff =
                    std::abs(static_cast<double>(u % cols) - static_cast<double>(rowT));
                eucledianDist[u] = std::sqrt(std::pow(rowDiff, 2) + std::pow(colDiff, 2));
            };
            BFS bfs(G, source, true, false, target);
            bfs.run();

            for (const auto &heu : {zeroDist, exactDist, eucledianDist}) {
                AStar astar(G, heu, source, target, true);
                astar.run();
                EXPECT_EQ(astar.getDistance(), bfs.distance(target));

                auto path = astar.getPath();
                EXPECT_EQ(path.size(), bfs.getPath(target).size() - 2);

                if (!path.size()) {
                    return;
                }
                for (size_t i = 0; i < path.size() - 1; ++i) {
                    EXPECT_TRUE(G.hasEdge(path[i], path[i + 1]));
                }
            }
        });
    };

    // Test cases
    testMesh(10, 10);
    testMesh(1, 15);
    testMesh(25, 5);
}

TEST_F(DistanceGTest, testAlgebraicDistanceContructorThrowsForInvalidOmegaValues) {
    Graph G(5, true, false);

    EXPECT_THROW(
        { AlgebraicDistance AGD(G, 10UL, 30UL, /* invalid_omega*/ 1.1, 0UL, true); },
        std::invalid_argument);
    EXPECT_THROW(
        { AlgebraicDistance AGD(G, 10UL, 30UL, /* invalid_omega*/ -0.3, 0UL, true); },
        std::invalid_argument);
}

TEST_F(DistanceGTest, testAlgebraicDistanceContructorThrowsForEdgecoresWithoutEdgeIds) {
    Graph G(5, true, false, false);

    EXPECT_THROW({ AlgebraicDistance AGD(G, 10UL, 30UL, 0.5, 0UL, true); }, std::runtime_error);
}

TEST_F(DistanceGTest, testAlgebraicDistanceDistanceThrowsIfPreprocessNotCalled) {
    Graph G(5, true, false, true);
    AlgebraicDistance AGD(G, 10UL, 30UL, 0.5, 0UL, true);

    EXPECT_THROW(AGD.distance(/*source*/ 0, /*target*/ 2), std::runtime_error);
}

TEST_F(DistanceGTest, testAlgebraicDistanceThrowsIfGraphIsDirected) {
    Aux::Random::setSeed(42, false);
    Graph G(5, false, true);
    G.indexEdges();

    EXPECT_THROW(AlgebraicDistance AGD(G, 10UL, 30UL, 0.5, 0UL, true), std::invalid_argument);
}

TEST_P(DistanceGTest, testAdamicAdar) {
    Graph G(100, isWeighted(), isDirected());
    // arbitrary nodes
    node u = 0;
    node v = 42;

    // Generate an equivalent neighborhood for `u` and `v`.
    for (node i = 1; i < 10; ++i) {
        if (!G.hasEdge(u, i)) {
            G.addEdge(u, i);
        }
        if (!G.hasEdge(v, i)) {
            G.addEdge(v, i);
        }
        if (G.isDirected()) {
            G.addEdge(i, u);
            G.addEdge(i, v);
        }
    }

    // add (many) more edges to u
    for (node i = 10; i < 100; ++i) {
        if (!G.hasEdge(u, i)) {
            G.addEdge(u, i);
            if (G.isDirected())
                G.addEdge(i, u);
        }
    }
    G.indexEdges();

    AdamicAdarDistance AAD(G);
    AAD.preprocess();

    auto res = AAD.getEdgeScores();
    EXPECT_EQ(G.numberOfEdges(), res.size());

    // expect predictions of u (in common neighbourhoods) to be less significant
    for (node i = 1; i < 10; ++i) {
        EXPECT_LE(AAD.distance(u, i), AAD.distance(v, i));
    }
}

TEST_F(DistanceGTest, testAlgebraicDistance) {
    Aux::Random::setSeed(42, false);
    auto G_unweighted_undirected = METISGraphReader().read("input/celegans_metabolic.graph");
    auto G_weighted_undirected = METISGraphReader().read("input/lesmis.graph");

    G_unweighted_undirected.indexEdges();
    G_weighted_undirected.indexEdges();

    // Algebraic Distance only for undirected graphs
    AlgebraicDistance AGD_unweighted_undirected(G_unweighted_undirected, 10UL, 30UL, 0.5, 0UL,
                                                true);
    AlgebraicDistance AGD_weighted_undirected(G_weighted_undirected, 10UL, 30UL, 0.5, 0UL, true);

    AGD_unweighted_undirected.preprocess();
    AGD_weighted_undirected.preprocess();

    // 0 42
    node source = 25;
    node target = 345;
    EXPECT_GT(AGD_unweighted_undirected.distance(source, target), 0.037);
    auto res_unweighted_undirected = AGD_unweighted_undirected.getEdgeScores();
    for (auto dist : res_unweighted_undirected) {
        EXPECT_LE(dist, 1);
    }

    // 0 42
    source = 0;
    target = 42;
    EXPECT_GT(AGD_weighted_undirected.distance(source, target), 0.50);
    auto res_weighted_undirected = AGD_weighted_undirected.getEdgeScores();
    for (auto dist : res_weighted_undirected) {
        EXPECT_LE(dist, 1);
    }
}

TEST_F(DistanceGTest, testEccentricity) {
    auto G = ErdosRenyiGenerator(500, 0.03).generate();

    Diameter diam(G);
    diam.run();
    auto dia = diam.getDiameter();

    Eccentricity ecc;
    // expecting all longest distances(eccentricities) to be smaller than graph diameter
    G.forNodes([&](node v) {
        auto res = ecc.getValue(G, v);
        EXPECT_LE(res.second, dia.first);
    });
}

TEST_F(DistanceGTest, testEccentricityThrowsOnDeletedNode) {
    Graph G(3);
    G.addEdge(0, 1);
    G.removeNode(2);
    EXPECT_THAT(
        [&]() -> void { Eccentricity::getValue(G, 2); },
        testing::ThrowsMessage<std::invalid_argument>(testing::HasSubstr("node not in the graph")));
}

TEST_F(DistanceGTest, testJaccardDistance) {
    Graph G(5);
    G.addEdge(0, 1); // G:  0 - 1
    G.addEdge(0, 2); //     | \ |
    G.addEdge(0, 4); //     4   2
    G.addEdge(1, 2); //     |
    G.addEdge(3, 4); //     3
    G.indexEdges();
    // nodes 0,1,2 are part of one triangle, nodes 3 and 4 are not
    std::vector<count> tri = {1, 1, 1, 0, 0};
    JaccardDistance JD(G, tri);
    JD.preprocess();

    auto res = JD.getEdgeScores();
    std::vector<double> expectedRes = {0.75, 0.75, 0.66, 1, 1};

    EXPECT_EQ(G.numberOfEdges(), res.size());
    for (index i = 0; i < res.size(); ++i) {
        EXPECT_NEAR(res[i], expectedRes[i], 0.01);
    }
}

TEST_P(DistanceGTest, testVolume) {
    Aux::Random::setSeed(42, false);
    auto G = generateERGraph(500, 0.03);
    G.indexEdges();
    Volume vol;

    for (double radius = 1.0; radius <= 2.0; radius += 0.05) {
        for (int samples = 1; samples <= 10; ++samples) {
            auto res = vol.volume(G, radius, samples);
            EXPECT_GT(res, 1.0);
        }
    }
}

TEST_P(DistanceGTest, testIncompleteDijkstra) {
    Aux::Random::setSeed(42, false);
    auto G = generateERGraph(500, 0.05);

    G.forNodes([&](const node source) {
        Dijkstra dij(G, source, false, false);
        dij.run();
        const auto dists = dij.getDistances();
        const count reachable = std::count_if(
            dists.begin(), dists.end(), [](const edgeweight dist) { return dist != infdist; });

        const std::vector<node> sources({source});
        IncompleteDijkstra iDij(&G, sources);

        for (count i = 0; i < reachable; ++i) {
            EXPECT_TRUE(iDij.hasNext());
            const auto next = iDij.next();
            EXPECT_DOUBLE_EQ(next.second, dists[next.first]);
        }

        EXPECT_FALSE(iDij.hasNext());
    });
}

TEST_P(DistanceGTest, testBidirectionalBFS) {
    Aux::Random::setSeed(42, false);
    auto G = generateERGraph(500, isDirected() ? 0.05 : 0.02);

    for (int i = 0; i < 10; ++i) {
        node source = GraphTools::randomNode(G);
        node target = GraphTools::randomNode(G);
        while (source == target)
            target = GraphTools::randomNode(G);
        BFS bfs(G, source, true, false, target);
        bfs.run();
        BidirectionalBFS bbfs(G, source, target, true);
        bbfs.run();

        if (bfs.distance(target) < G.upperNodeIdBound()) {
            // Source reaches target
            EXPECT_EQ(bfs.distance(target), bbfs.getDistance());
            const auto path = bbfs.getPath();
            EXPECT_EQ(path.size(), bbfs.getDistance() - 1);

            if (!path.empty()) { // At least two edges in the path
                EXPECT_TRUE(G.hasEdge(source, path.front()));
                EXPECT_TRUE(G.hasEdge(path.back(), target));
                for (count i = 1; i < path.size() - 1; ++i)
                    EXPECT_TRUE(G.hasEdge(path[i], path[i + 1]));
            } else
                EXPECT_TRUE(G.hasEdge(source, target));
        } else
            EXPECT_EQ(infdist, bbfs.getDistance());
    };
}

TEST_F(DistanceGTest, testBidirectionalBFSTargetEqualSource) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(0, 2);

    BidirectionalBFS bbfs(G, 1, 1, false);
    bbfs.run();
    EXPECT_EQ(bbfs.getDistance(), 0);
}

TEST_F(DistanceGTest, testBidirectionalBFSGetPathIsEmpty) {
    Graph G(3, false, false);
    G.addEdge(0, 1);
    G.addEdge(0, 2);

    BidirectionalBFS bbfs(G, /*source*/ 1, /*target*/ 1, false);
    bbfs.run();
    EXPECT_THAT(bbfs.getPath(), testing::IsEmpty());
}

TEST_P(DistanceGTest, testBidirectionalDijkstra) {
    Aux::Random::setSeed(42, false);
    auto G = generateERGraph(500, isDirected() ? 0.05 : 0.02);

    for (int i = 0; i < 10; ++i) {
        node source = GraphTools::randomNode(G);
        node target = GraphTools::randomNode(G);
        while (source == target)
            target = GraphTools::randomNode(G);
        BidirectionalDijkstra bdij(G, source, target, true);
        bdij.run();
        Dijkstra dij(G, source, true, true, target);
        dij.run();

        EXPECT_DOUBLE_EQ(bdij.getDistance(), dij.distance(target));
        const auto path = bdij.getPath();

        if (dij.distance(target) != infdist) {
            // Source reaches target
            EXPECT_DOUBLE_EQ(dij.distance(target), bdij.getDistance());

            if (!path.empty()) { // At least two edges in the path
                EXPECT_TRUE(G.hasEdge(source, path.front()));
                for (size_t i = 0; i < path.size() - 1; ++i)
                    EXPECT_TRUE(G.hasEdge(path[i], path[i + 1]));
                EXPECT_TRUE(G.hasEdge(path.back(), target));
            } else
                EXPECT_TRUE(G.hasEdge(source, target));
        } else
            EXPECT_EQ(infdist, bdij.getDistance());
    };
}

TEST_F(DistanceGTest, testBidirectionalDijkstraTargetEqualSource) {
    Graph G(3, true, false);
    G.addEdge(0, 1, 1.0);
    G.addEdge(0, 2, 3.0);

    BidirectionalDijkstra bdij(G, 1, 1, false);
    bdij.run();
    EXPECT_EQ(bdij.getDistance(), 0);
}

TEST_F(DistanceGTest, testExactDiameter) {
    using namespace std;

    vector<pair<string, count>> testInstances = {pair<string, count>("lesmis", 14),
                                                 pair<string, count>("jazz", 6),
                                                 pair<string, count>("celegans_metabolic", 7)};

    for (auto testInstance : testInstances) {
        METISGraphReader reader;
        Graph G = reader.read("input/" + testInstance.first + ".graph");
        Diameter diam(G, DiameterAlgo::EXACT);
        diam.run();
        count diameter = diam.getDiameter().first;
        EXPECT_EQ(diameter, testInstance.second);
    }
}

namespace {

// Largest finite distance in the graph, found by running a shortest paths algorithm from each node.
template <class ShortestPaths>
edgeweight largestFiniteDistance(const Graph &G) {
    edgeweight largest = 0;
    G.forNodes([&](node source) -> void {
        ShortestPaths sssp(G, source);
        sssp.run();
        for (edgeweight dist : sssp.getDistances()) {
            if (dist != std::numeric_limits<edgeweight>::max()) {
                largest = std::max(largest, dist);
            }
        }
    });
    return largest;
}

std::vector<Graph> directedDiameterInstances() {
    std::vector<Graph> instances;

    Graph path(50, false, true);
    Graph cycle(50, false, true);
    for (node u = 0; u < 50; ++u) {
        if (u + 1 < 50) {
            path.addEdge(u, u + 1);
        }
        cycle.addEdge(u, (u + 1) % 50);
    }
    instances.push_back(path);
    instances.push_back(cycle);

    // A cycle with a path that leads into it and a path that leaves it.
    Graph tendrils(40, false, true);
    for (node u = 0; u < 39; ++u) {
        tendrils.addEdge(u, u + 1);
    }
    tendrils.addEdge(29, 10);
    instances.push_back(tendrils);

    // Two components without a path between them.
    Graph disconnected(10, false, true);
    disconnected.addEdge(0, 1);
    disconnected.addEdge(1, 2);
    disconnected.addEdge(2, 3);
    disconnected.addEdge(5, 6);
    disconnected.addEdge(6, 5);
    instances.push_back(disconnected);

    instances.emplace_back(5, false, true);

    Graph removedNode(6, false, true);
    removedNode.addEdge(0, 2);
    removedNode.addEdge(2, 3);
    removedNode.addEdge(3, 0);
    removedNode.addEdge(3, 4);
    removedNode.removeNode(1);
    instances.push_back(removedNode);

    // Both directions of a path. The pivot is next to an end, so the bounds need further sweeps.
    Graph bidirectedPath(20, false, true);
    for (node u = 0; u + 1 < 20; ++u) {
        bidirectedPath.addEdge(u, u + 1);
        bidirectedPath.addEdge(u + 1, u);
    }
    instances.push_back(bidirectedPath);

    // A DAG with shortcuts, where every node is its own component.
    Graph dag(12, false, true);
    for (node u = 0; u + 1 < 12; ++u) {
        dag.addEdge(u, u + 1);
        if (u % 3 == 0 && u + 3 < 12) {
            dag.addEdge(u, u + 3);
        }
    }
    instances.push_back(dag);

    return instances;
}

} // namespace

TEST_F(DistanceGTest, testDiameterDirectedExact) {
    for (const Graph &G : directedDiameterInstances()) {
        const auto expected = static_cast<count>(largestFiniteDistance<BFS>(G));

        Diameter exact(G, DiameterAlgo::EXACT);
        exact.run();
        EXPECT_EQ(exact.getDiameter().first, expected);

        Diameter range(G, DiameterAlgo::ESTIMATED_RANGE, 0.);
        range.run();
        EXPECT_EQ(range.getDiameter(), std::make_pair(expected, expected));
    }
}

TEST_F(DistanceGTest, testDiameterDirectedRange) {
    constexpr double error = 0.5;
    for (const Graph &G : directedDiameterInstances()) {
        const count expected = static_cast<count>(largestFiniteDistance<BFS>(G));

        Diameter range(G, DiameterAlgo::ESTIMATED_RANGE, error);
        range.run();
        const auto [lower, upper] = range.getDiameter();
        EXPECT_LE(lower, expected);
        EXPECT_GE(upper, expected);
        EXPECT_LE(static_cast<double>(upper), static_cast<double>(lower) * (1. + error));

        Graph weighted = GraphTools::toWeighted(G);
        weighted.forEdges([&](node u, node v) -> void {
            weighted.setWeight(u, v, 0.5 + static_cast<edgeweight>((u + 2 * v) % 5) / 2.);
        });
        Diameter weightedRange(weighted, DiameterAlgo::ESTIMATED_RANGE, error);
        weightedRange.run();
        const auto [wLower, wUpper] = weightedRange.getDiameter();
        EXPECT_LE(wLower, expected);
        EXPECT_GE(wUpper, expected);
        EXPECT_LE(static_cast<double>(wUpper), static_cast<double>(wLower) * (1. + error));
    }
}

TEST_F(DistanceGTest, testDiameterDirectedWeightedExact) {
    for (const Graph &unweighted : directedDiameterInstances()) {
        Graph G = GraphTools::toWeighted(unweighted);
        G.forEdges([&](node u, node v) -> void {
            G.setWeight(u, v, 0.5 + static_cast<edgeweight>((u + 2 * v) % 5) / 2.);
        });

        Diameter exact(G, DiameterAlgo::EXACT);
        exact.run();
        EXPECT_EQ(exact.getDiameter().first,
                  static_cast<count>(largestFiniteDistance<Dijkstra>(G)));
    }
}

TEST_F(DistanceGTest, testVertexDiameterDirected) {
    for (const Graph &G : directedDiameterInstances()) {
        const count vertexDiameter = static_cast<count>(largestFiniteDistance<BFS>(G)) + 1;

        Diameter pedantic(G, DiameterAlgo::ESTIMATED_PEDANTIC);
        pedantic.run();
        EXPECT_GE(pedantic.getDiameter().first, vertexDiameter);

        StronglyConnectedComponents scc(G);
        scc.run();
        if (scc.numberOfComponents() == 1) {
            Diameter samples(G, DiameterAlgo::ESTIMATED_SAMPLES, -1., 5);
            samples.run();
            EXPECT_GE(samples.getDiameter().first, vertexDiameter);
        }
    }
}

TEST_F(DistanceGTest, testVertexDiameterDirectedWeighted) {
    Graph G(6, true, true);
    G.addEdge(0, 1, 1.0);
    G.addEdge(1, 2, 1.0);
    G.addEdge(2, 3, 1.0);
    G.addEdge(0, 3, 10.0);
    G.addEdge(4, 5, 1.0);

    Diameter pedantic(G, DiameterAlgo::ESTIMATED_PEDANTIC);
    pedantic.run();
    EXPECT_EQ(pedantic.getDiameter().first, 4);

    Aux::Random::setSeed(42, false);
    Diameter disconnectedSamples(G, DiameterAlgo::ESTIMATED_SAMPLES, -1., 20);
    disconnectedSamples.run();
    EXPECT_EQ(disconnectedSamples.getDiameter().first, 4);

    for (bool directed : {true, false}) {
        Graph complete(6, true, directed);
        for (node u = 0; u < 6; ++u) {
            for (node v = directed ? 0 : u + 1; v < 6; ++v) {
                if (u == v) {
                    continue;
                }
                const bool onCycle = (v == (u + 1) % 6) || (!directed && u == 0 && v == 5);
                complete.addEdge(u, v, onCycle ? 1.0 : 100.0);
            }
        }

        Diameter samples(complete, DiameterAlgo::ESTIMATED_SAMPLES, -1., 1);
        samples.run();
        EXPECT_EQ(samples.getDiameter().first, 6);
    }
}

TEST_F(DistanceGTest, testDirectedEccentricityBoundsInvalidInput) {
    using ::testing::HasSubstr;
    using ::testing::ThrowsMessage;

    const Graph undirected(3, false, false);
    EXPECT_THAT([&]() { DiameterDetails::DirectedEccentricityBounds bounds(undirected); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("directed")));

    const Graph empty(0, false, true);
    EXPECT_THAT([&]() { DiameterDetails::DirectedEccentricityBounds bounds(empty); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("non-empty")));
}

TEST_F(DistanceGTest, testDiameterEmptyGraph) {
    Graph G(0);
    const auto expectedDiameter = std::make_pair<count, count>(0, 0);

    for (const auto algo :
         {DiameterAlgo::AUTOMATIC, DiameterAlgo::EXACT, DiameterAlgo::ESTIMATED_PEDANTIC}) {
        Diameter diam(G, algo);
        diam.run();
        EXPECT_TRUE(diam.hasFinished());
        EXPECT_EQ(diam.getDiameter(), expectedDiameter);
    }

    Diameter estimatedRange(G, DiameterAlgo::ESTIMATED_RANGE, 0.1);
    estimatedRange.run();
    EXPECT_TRUE(estimatedRange.hasFinished());
    EXPECT_EQ(estimatedRange.getDiameter(), expectedDiameter);

    Diameter estimatedSamples(G, DiameterAlgo::ESTIMATED_SAMPLES, -1., 1);
    estimatedSamples.run();
    EXPECT_TRUE(estimatedSamples.hasFinished());
    EXPECT_EQ(estimatedSamples.getDiameter(), expectedDiameter);
}

TEST_F(DistanceGTest, testVertexDiameterBound) {
    constexpr edgeweight infDist = std::numeric_limits<edgeweight>::max();
    // The second largest distance comes after the largest one, and unreachable nodes are ignored.
    const std::vector<edgeweight> distances{3, 0, 1, 2, infDist};
    EXPECT_EQ(DiameterDetails::vertexDiameterBound<edgeweight>(distances), 6);

    // Two nodes are equally far, with integral distances.
    const std::vector<count> tied{2, 0, 2, 1, none};
    EXPECT_EQ(DiameterDetails::vertexDiameterBound<count>(tied), 5);
}

TEST_F(DistanceGTest, testEstimatedDiameterRange) {
    using namespace std;

    vector<pair<string, count>> testInstances = {pair<string, count>("celegans_metabolic", 7),
                                                 pair<string, count>("jazz", 6)};

    for (auto testInstance : testInstances) {
        METISGraphReader reader;
        Graph G = reader.read("input/" + testInstance.first + ".graph");
        Diameter diam(G, DiameterAlgo::ESTIMATED_RANGE, 0.1);
        diam.run();
        std::pair<count, count> range = diam.getDiameter();
        EXPECT_GE(testInstance.second, range.first);
        EXPECT_LE(testInstance.second, range.second);
    }
}
TEST_F(DistanceGTest, testPedanticDiameterErdos) {
    count n = 5000;
    ErdosRenyiGenerator gen(n, 0.001);
    Graph G1 = gen.generate();
    Diameter diam(G1, DiameterAlgo::ESTIMATED_PEDANTIC);
    diam.run();
    count diameter = diam.getDiameter().first;
    ASSERT_LE(diameter, n);
}

TEST_F(DistanceGTest, testEffectiveDiameterMinimal) {
    // Minimal example from the paper
    Graph G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(4, 0);
    EffectiveDiameterApproximation aef(G);
    aef.run();
    double effective = aef.getEffectiveDiameter();
    Diameter diam(G, DiameterAlgo::EXACT);
    diam.run();
    count exact = diam.getDiameter().first;
    EXPECT_LE(effective, exact);
}

TEST_F(DistanceGTest, testEffectiveDiameter) {

    using namespace std;

    vector<string> testInstances = {"celegans_metabolic", "jazz", "lesmis"};

    for (auto testInstance : testInstances) {
        METISGraphReader reader;
        Graph G = reader.read("input/" + testInstance + ".graph");
        EffectiveDiameterApproximation aef(G);
        aef.run();
        double effective = aef.getEffectiveDiameter();
        Diameter diam(G, DiameterAlgo::EXACT);
        diam.run();
        count exact = diam.getDiameter().first;
        EXPECT_LE(effective, exact);
    }
}

TEST_F(DistanceGTest, testEffectiveDiameterExact) {

    using namespace std;

    vector<string> testInstances = {"celegans_metabolic", "jazz", "lesmis"};

    for (auto testInstance : testInstances) {
        METISGraphReader reader;
        Graph G = reader.read("input/" + testInstance + ".graph");
        EffectiveDiameter ed(G);
        ed.run();
        double effective = ed.getEffectiveDiameter();
        Diameter diam(G, DiameterAlgo::EXACT);
        diam.run();
        count exact = diam.getDiameter().first;
        EXPECT_LE(effective, exact);
    }

    const double tol = 1e-3;

    /* Graph: n=20, threshold: 20*0.9 = 18 nodes
        1--3--5--7---9
        |  |  |  |   |
        2--4--6--8--10
            |     |
            11----12
                |
            13--14--15
                |
            18--16--17--19
                    |
                    20
    Number of steps needed per node: (1-20)
    (7+6+6+5+6+5+5+4+6+5+4+4+5+4+5+5+6+6+7+7) / 20 = 5.4
    */
    count n1 = 20;
    Graph G1(n1);

    G1.addEdge(0, 1);
    G1.addEdge(0, 2);
    G1.addEdge(1, 3);
    G1.addEdge(2, 3);
    G1.addEdge(2, 4);
    G1.addEdge(3, 5);
    G1.addEdge(3, 10);
    G1.addEdge(4, 5);
    G1.addEdge(4, 6);
    G1.addEdge(5, 7);
    G1.addEdge(6, 8);
    G1.addEdge(6, 7);
    G1.addEdge(7, 9);
    G1.addEdge(7, 11);
    G1.addEdge(8, 9);
    G1.addEdge(10, 11);
    G1.addEdge(11, 13);
    G1.addEdge(12, 13);
    G1.addEdge(13, 14);
    G1.addEdge(13, 15);
    G1.addEdge(15, 16);
    G1.addEdge(15, 17);
    G1.addEdge(16, 18);
    G1.addEdge(16, 19);

    EffectiveDiameter ed(G1);
    ed.run();
    double effective1 = ed.getEffectiveDiameter();
    EXPECT_NEAR(5.4, effective1, tol);

    /* Graph: n=21, threshold: 21*0.9 = 18.9 => 19 nodes
                13---------------3
                    |               |
                ---14--12--|        |
                |   |   |  |        |
    1--21--18--16--15   |  |        |
                |       |  |        |
        20--17------10--8        |
                |       |  |        |
            19       9--7--5--6--4--11
                                    |
                                    2
Number of steps needed per node: (1-21)
(8+7+5+6+6+6+5+5+5+5+7+5+4+4+5+5+5+6+6+6+7) / 21 = 5.619047
*/
    count n2 = 21;
    Graph G2(n2);

    G2.addEdge(0, 20);
    G2.addEdge(1, 3);
    G2.addEdge(2, 3);
    G2.addEdge(2, 12);
    G2.addEdge(3, 5);
    G2.addEdge(3, 10);
    G2.addEdge(4, 5);
    G2.addEdge(4, 6);
    G2.addEdge(6, 7);
    G2.addEdge(6, 8);
    G2.addEdge(7, 9);
    G2.addEdge(7, 11);
    G2.addEdge(8, 9);
    G2.addEdge(9, 11);
    G2.addEdge(9, 16);
    G2.addEdge(11, 13);
    G2.addEdge(12, 13);
    G2.addEdge(13, 14);
    G2.addEdge(13, 15);
    G2.addEdge(14, 15);
    G2.addEdge(15, 16);
    G2.addEdge(15, 17);
    G2.addEdge(16, 18);
    G2.addEdge(16, 19);
    G2.addEdge(17, 20);

    EffectiveDiameter ed2(G2);
    ed2.run();
    double effective2 = ed2.getEffectiveDiameter();
    EXPECT_NEAR(5.619047, effective2, tol);
}

TEST_F(DistanceGTest, testEffectiveDiameterPath) {
    // 0 - 1 - 2 - 3 - 4
    Graph G(5);
    for (node u = 0; u < 4; ++u) {
        G.addEdge(u, u + 1);
    }
    // One node: the first level counts even if a node reaches enough nodes on its own.
    EffectiveDiameter oneNode(G, 0.1);
    oneNode.run();
    EXPECT_DOUBLE_EQ(oneNode.getEffectiveDiameter(), 1.);
    // Three nodes: one hop from 1, 2 and 3, two hops from 0 and 4.
    EffectiveDiameter half(G, 0.5);
    half.run();
    EXPECT_DOUBLE_EQ(half.getEffectiveDiameter(), 7. / 5.);
    // All nodes: the eccentricities 4, 3, 2, 3, 4.
    EffectiveDiameter all(G, 1.);
    all.run();
    EXPECT_DOUBLE_EQ(all.getEffectiveDiameter(), 16. / 5.);
}

TEST_F(DistanceGTest, testEffectiveDiameterDeletedNode) {
    // 1 - 2 - 3 - 4 - 5, node 0 deleted: the largest node id is not below the number of nodes.
    Graph G(6);
    G.removeNode(0);
    for (node u = 1; u < 5; ++u) {
        G.addEdge(u, u + 1);
    }
    EffectiveDiameter ed(G, 0.5);
    ed.run();
    EXPECT_DOUBLE_EQ(ed.getEffectiveDiameter(), 7. / 5.);
}

TEST_F(DistanceGTest, testEffectiveDiameterInvalidRatio) {
    Graph G(2);
    G.addEdge(0, 1);
    for (double ratio : {0., -0.5, 1.5, std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THAT([&]() -> void { EffectiveDiameter ed(G, ratio); },
                    ThrowsMessage<std::invalid_argument>(HasSubstr("ratio must be in (0, 1]")))
            << "ratio " << ratio;
    }
}

TEST_F(DistanceGTest, testHopPlotApproximation) {
    using namespace std;

    vector<string> testInstances = {"celegans_metabolic", "lesmis"};

    const double tol = 1e-2;

    for (auto &testInstance : testInstances) {
        METISGraphReader reader;
        Graph G = reader.read("input/" + testInstance + ".graph");
        HopPlotApproximation hp(G);
        hp.run();
        map<count, double> hopPlot = hp.getHopPlot();
        for (count i = 1; i < hopPlot.size(); i++) {
            EXPECT_LE(hopPlot[i - 1], hopPlot[i] + tol);
        }
    }
}

TEST_F(DistanceGTest, testNeighborhoodFunctionApproximation) {
    METISGraphReader reader;
    Graph G = GraphTools::toUnweighted(reader.read("input/lesmis.graph"));
    NeighborhoodFunction nf(G);
    nf.run();
    auto exact = nf.getNeighborhoodFunction();
    NeighborhoodFunctionApproximation anf(G);
    anf.run();
    auto approximated = anf.getNeighborhoodFunction();
    EXPECT_EQ(exact.size(), approximated.size());
}

TEST_F(DistanceGTest, testNeighborhoodFunctionApproximationSingleton) {
    // Node 3 is the only node: ids 0..2 are deleted.
    Graph G(4);
    for (node u = 0; u < 3; ++u) {
        G.removeNode(u);
    }

    NeighborhoodFunctionApproximation anf(G);
    anf.run();

    ASSERT_TRUE(anf.hasFinished());
    // With its own mask initialized, the singleton converges in one round.
    EXPECT_THAT(anf.getNeighborhoodFunction(), testing::SizeIs(1));
}

TEST_F(DistanceGTest, testNeighborhoodFunctionHeuristic) {
    METISGraphReader reader;
    Graph G = GraphTools::toUnweighted(reader.read("input/lesmis.graph"));
    NeighborhoodFunction nf(G);
    nf.run();
    auto exact = nf.getNeighborhoodFunction();
    NeighborhoodFunctionHeuristic anf(G);
    anf.run();
    auto heuristic = anf.getNeighborhoodFunction();
    EXPECT_EQ(exact.size(), heuristic.size());
}

TEST_F(DistanceGTest, testNeighborhoodFunctionHeuristicSingleNode) {
    // A diameter of 0 made end = dia - 1 wrap around, so run() never terminated for
    // Graph(1) (and result[0]/result.back() were written on an empty vector).
    Graph G(1);
    NeighborhoodFunctionHeuristic nfh(G);
    nfh.run();
    EXPECT_THAT(nfh.getNeighborhoodFunction(), testing::IsEmpty());
}

TEST_F(DistanceGTest, testNeighborhoodFunctionHeuristicEmptyGraph) {
    // An empty graph has zero samples, so split() divided by zero.
    Graph G(0);
    NeighborhoodFunctionHeuristic nfh(G);
    nfh.run();
    EXPECT_THAT(nfh.getNeighborhoodFunction(), testing::IsEmpty());
}

TEST_P(DistanceGTest, testAPSPWithRemovedNodeZero) {
    const auto G = generatePathGraphWithoutNodeZero();

    APSP apsp(G);
    apsp.run();

    EXPECT_DOUBLE_EQ(apsp.getDistance(1, 1), 0);
    EXPECT_DOUBLE_EQ(apsp.getDistance(1, 2), 1);
    EXPECT_DOUBLE_EQ(apsp.getDistance(1, 3), 2);
    EXPECT_DOUBLE_EQ(apsp.getDistance(2, 3), 1);
    EXPECT_DOUBLE_EQ(apsp.getDistance(3, 1), isDirected() ? infdist : 2);
}

TEST_P(DistanceGTest, testSPSP) {
    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, true);
        auto G = generateERGraph(100, 0.15);

        APSP apsp(G);
        apsp.run();
        const auto gt = apsp.getDistances();

        for (count nSources : {1, 10, 50, 100}) {
            auto sources = GraphTools::randomNodes(G, nSources);

            SPSP spsp(G, sources.begin(), sources.end());
            spsp.run();
            const auto nodemap = spsp.getSourceIndexMap();
            const auto distances = spsp.getDistances();

            for (node source : sources) {
                const auto &curDist = distances[nodemap.at(source)];
                G.forNodes([&](node target) {
                    EXPECT_DOUBLE_EQ(gt[source][target], spsp.getDistance(source, target));
                    EXPECT_DOUBLE_EQ(gt[source][target], curDist[target]);
                });
            }
        }
    }
}

TEST_P(DistanceGTest, testSPSPWithRemovedNodeZero) {
    const auto G = generatePathGraphWithoutNodeZero();
    const std::vector<node> sources = {1, 2};

    SPSP spsp(G, sources.begin(), sources.end());
    spsp.run();

    EXPECT_DOUBLE_EQ(spsp.getDistance(1, 1), 0);
    EXPECT_DOUBLE_EQ(spsp.getDistance(1, 2), 1);
    EXPECT_DOUBLE_EQ(spsp.getDistance(1, 3), 2);
    EXPECT_DOUBLE_EQ(spsp.getDistance(2, 3), 1);
    EXPECT_DOUBLE_EQ(spsp.getDistance(2, 1), isDirected() ? infdist : 1);
}

TEST_P(DistanceGTest, testSPSPWithTargets) {
    Aux::Random::setSeed(42, true);
    const auto G = generateERGraph(100, 0.15);

    APSP apsp(G);
    apsp.run();

    for (count nSources : {1, 10, 100}) {
        const auto sources = GraphTools::randomNodes(G, nSources);
        for (count nTargets : {1, 50, 100}) {
            const auto targets = GraphTools::randomNodes(G, nTargets);

            SPSP spsp(G, sources.begin(), sources.end(), targets.begin(), targets.end());
            spsp.run();
            const auto sourceMap = spsp.getSourceIndexMap(), targetMap = spsp.getTargetIndexMap();
            const auto distances = spsp.getDistances();
            EXPECT_EQ(distances.size(), nSources);
            EXPECT_EQ(distances.front().size(), nTargets);

            for (node source : sources)
                for (node target : targets)
                    EXPECT_EQ(apsp.getDistance(source, target), spsp.getDistance(source, target));
        }
    }
}

TEST_P(DistanceGTest, testSPSPWithTargetsAndRemovedNodeZero) {
    const auto G = generatePathGraphWithoutNodeZero();
    const std::vector<node> sources = {1, 2};
    const std::vector<node> targets = {2, 3};

    SPSP spsp(G, sources.begin(), sources.end(), targets.begin(), targets.end());
    spsp.run();

    EXPECT_DOUBLE_EQ(spsp.getDistance(1, 2), 1);
    EXPECT_DOUBLE_EQ(spsp.getDistance(1, 3), 2);
    EXPECT_DOUBLE_EQ(spsp.getDistance(2, 2), 0);
    EXPECT_DOUBLE_EQ(spsp.getDistance(2, 3), 1);
}

TEST_P(DistanceGTest, testSPSPWithEmptySources) {
    const auto G = generatePathGraphWithoutNodeZero();
    const std::vector<node> sources;

    SPSP spsp(G, sources.begin(), sources.end());
    spsp.run();

    EXPECT_THAT(spsp.getDistances(), testing::IsEmpty());
}

TEST_P(DistanceGTest, testSPSPWithUnreachableTarget) {
    Aux::Random::setSeed(42, true);
    auto G = generateERGraph(100, 0.15);
    const node unreachable = G.addNode();

    APSP apsp(G);
    apsp.run();

    const std::vector<node> sources = {0}, targets = {unreachable};
    SPSP spsp(G, sources.begin(), sources.end(), targets.begin(), targets.end());
    spsp.run();

    for (node source : sources)
        for (node target : targets)
            EXPECT_DOUBLE_EQ(apsp.getDistance(source, target), spsp.getDistance(source, target));
}

TEST_F(DistanceGTest, testMultiTargetBFSThrowsInvalidSourceWithTargetRange) {
    Graph G(5);
    std::vector<node> targets = {0, 1, 2, 3};
    EXPECT_THROW(
        { MultiTargetBFS astar(G, /*invalid_source*/ 6, targets.begin(), targets.end()); },
        std::runtime_error);
}

TEST_F(DistanceGTest, testMultiTargetBFSThrowsWithOneInvalidTargetInTargetRange) {
    Graph G(5);
    std::vector<node> targets_with_one_invalid = {0, 1, 2, 6};
    EXPECT_THROW(
        {
            MultiTargetBFS astar(G, /*source*/ 0, targets_with_one_invalid.begin(),
                                 targets_with_one_invalid.end());
        },
        std::runtime_error);
}

TEST_P(DistanceGTest, testMultiTargetBFS) {
    Aux::Random::setSeed(42, true);
    const auto G = generateERGraph(100, 0.15);
    const auto source = GraphTools::randomNode(G);

    BFS bfs(G, source, false);
    bfs.run();
    const auto distances = bfs.getDistances();

    for (count nTargets : {1, 10, 20}) {
        const auto targets = GraphTools::randomNodes(G, nTargets);
        MultiTargetBFS mtBFS(G, source, targets.begin(), targets.end());
        mtBFS.run();
        const auto tgtDists = mtBFS.getDistances();
        const auto tgtIdx = mtBFS.getTargetIndexMap();

        for (node target : targets)
            EXPECT_EQ(distances[target], tgtDists[tgtIdx.at(target)]);
    }
}

TEST_P(DistanceGTest, testMultiTargetBFSStopsWithinLevel) {
    // Both targets are found before the search has expanded all nodes at distance 1.
    Graph G(6, isWeighted(), isDirected());
    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(1, 3);
    G.addEdge(1, 4);
    G.addEdge(2, 5);
    const std::vector<node> targets{1, 3};
    MultiTargetBFS mtBFS(G, 0, targets.begin(), targets.end());
    mtBFS.run();
    EXPECT_THAT(mtBFS.getDistances(), ElementsAre(1, 2));
}

TEST_P(DistanceGTest, testMultiTargetDijkstra) {
    Aux::Random::setSeed(42, true);
    const auto G = generateERGraph(100, 0.15);
    const auto source = GraphTools::randomNode(G);

    Dijkstra dij(G, source, false);
    dij.run();
    const auto distances = dij.getDistances();

    for (count nTargets : {1, 10, 20}) {
        const auto targets = GraphTools::randomNodes(G, nTargets);
        MultiTargetDijkstra mtDij(G, source, targets.begin(), targets.end());
        mtDij.run();
        const auto tgtDists = mtDij.getDistances();
        const auto tgtIdx = mtDij.getTargetIndexMap();

        for (node target : targets)
            EXPECT_DOUBLE_EQ(distances[target], tgtDists[tgtIdx.at(target)]);
    }
}

TEST_F(DistanceGTest, testMultiTargetGetDistance) {
    // getDistance() returned an uninitialized value for multi-target searches:
    // always 0.0, even when no target was reachable.
    Graph H(4);
    H.addEdge(0, 1);
    H.addEdge(1, 2);

    std::vector<node> targets{2, 3}; // 2 reachable with distance 2, 3 unreachable
    MultiTargetBFS mtBFS(H, 0, targets.begin(), targets.end());
    mtBFS.run();
    EXPECT_DOUBLE_EQ(2.0, mtBFS.getDistance());

    std::vector<node> unreachable{3};
    MultiTargetBFS mtBFS2(H, 0, unreachable.begin(), unreachable.end());
    mtBFS2.run();
    EXPECT_EQ(std::numeric_limits<edgeweight>::max(), mtBFS2.getDistance());

    std::vector<node> empty;
    MultiTargetBFS mtBFS3(H, 0, empty.begin(), empty.end());
    mtBFS3.run();
    EXPECT_EQ(std::numeric_limits<edgeweight>::max(), mtBFS3.getDistance());

    MultiTargetDijkstra mtDij(H, 0, unreachable.begin(), unreachable.end());
    mtDij.run();
    EXPECT_EQ(std::numeric_limits<edgeweight>::max(), mtDij.getDistance());

    MultiTargetDijkstra mtDij2(H, 0, targets.begin(), targets.end());
    mtDij2.run();
    EXPECT_DOUBLE_EQ(2.0, mtDij2.getDistance());
}

TEST_P(DistanceGTest, testPrunedLandmarkLabeling) {
    Aux::Random::setSeed(42, false);
    Graph G = ErdosRenyiGenerator{500, 0.01, isDirected()}.generate();
    PrunedLandmarkLabeling pll(G);
    pll.run();

    ASSERT_TRUE(pll.hasFinished());

    APSP apsp(G);
    apsp.run();

    const count infDistInt = std::numeric_limits<count>::max();
    const double infDistDouble = std::numeric_limits<double>::max();

    G.forNodePairs([&](node u, node v) {
        double distUV = apsp.getDistance(u, v);
        if (distUV == infDistDouble)
            EXPECT_EQ(pll.query(u, v), infDistInt);
        else
            EXPECT_EQ(pll.query(u, v), distUV);
    });
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingThrowsWithUnsupportedEvent) {
    Graph G(2, isWeighted(), isDirected());
    G.addEdge(0, 1);

    DynPrunedLandmarkLabeling pll(G);
    pll.run();

    EXPECT_THROW(pll.update(GraphEvent(GraphEvent::EDGE_WEIGHT_UPDATE, 0, 1, 2)),
                 std::runtime_error);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingThrowsOnStaleGraph) {
    Graph G(4, isWeighted(), isDirected());
    const auto addEdge = [&](node u, node v) -> void {
        G.addEdge(u, v);
        if (isDirected()) {
            G.addEdge(v, u);
        }
    };
    addEdge(0, 2);
    addEdge(1, 2);
    addEdge(0, 3);
    addEdge(1, 3);
    addEdge(2, 3);

    DynPrunedLandmarkLabeling pll(G);
    pll.run();

    using ::testing::HasSubstr;
    using ::testing::ThrowsMessage;

    G.removeEdge(2, 0);
    G.removeEdge(3, 2);
    if (isDirected()) {
        G.removeEdge(0, 2);
        G.removeEdge(2, 3);
    }
    EXPECT_THAT([&]() -> void { pll.update(GraphEvent(GraphEvent::EDGE_REMOVAL, 2, 0)); },
                ThrowsMessage<std::runtime_error>(
                    HasSubstr("Graph differs from the labels by more than this event")));
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingRemoveEdge) {
    /**	 0---1
     *	 |   |
     *	 3---2---4
     */

    // Directed graphs get both orientations of every edge.
    Graph G(5, isWeighted(), isDirected());
    DynPrunedLandmarkLabeling pll(G);
    const auto addEdge = [&](node u, node v) -> void {
        G.addEdge(u, v);
        if (isDirected()) {
            G.addEdge(v, u);
        }
    };
    const auto removeEdge = [&](node u, node v) -> void {
        G.removeEdge(u, v);
        pll.update(GraphEvent(GraphEvent::EDGE_REMOVAL, u, v));
        if (isDirected()) {
            G.removeEdge(v, u);
            pll.update(GraphEvent(GraphEvent::EDGE_REMOVAL, v, u));
        }
    };

    addEdge(0, 1);
    addEdge(1, 2);
    addEdge(2, 3);
    addEdge(3, 0);
    addEdge(2, 4);

    pll.run();

    EXPECT_EQ(pll.query(0, 2), 2);
    EXPECT_EQ(pll.query(0, 4), 3);

    // The distances increase but the nodes stay connected.
    removeEdge(1, 2);
    EXPECT_EQ(pll.query(0, 2), 2);
    EXPECT_EQ(pll.query(1, 2), 3);
    EXPECT_EQ(pll.query(1, 4), 4);

    // The graph becomes disconnected.
    removeEdge(2, 3);
    EXPECT_EQ(pll.query(0, 2), none);
    EXPECT_EQ(pll.query(0, 4), none);
    EXPECT_EQ(pll.query(2, 4), 1);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingRemoveEdgeGreedyRestore) {
    /**	     0---1---2
     *	    /         \
     *	7--6           3
     *	    \         /
     *	     5-------4
     */

    // Directed graphs get both orientations of every edge.
    Graph G(8, isWeighted(), isDirected());
    const auto addEdge = [&](node u, node v) -> void {
        G.addEdge(u, v);
        if (isDirected()) {
            G.addEdge(v, u);
        }
    };

    for (node u = 0; u < 7; ++u) {
        addEdge(u, (u + 1) % 7);
    }
    addEdge(6, 7);

    DynPrunedLandmarkLabeling pll(G);
    pll.run();

    const auto updateEdge = [&](GraphEvent::Type type, node u, node v) -> void {
        for (const auto &[s, t] : {std::pair{u, v}, std::pair{v, u}}) {
            if (type == GraphEvent::EDGE_ADDITION) {
                G.addEdge(s, t);
            } else {
                G.removeEdge(s, t);
            }
            pll.update(GraphEvent(type, s, t));
            if (!isDirected()) {
                break;
            }
        }
    };

    // Removing {0, 1} affects {0, 5, 6, 7} on the side of 0 and {1, 2, 3} on the side of 1. Both
    // sets are larger than n / log2(n), so the cover is restored from the smaller set: the one of
    // the target when removing (0, 1), the one of the source when removing (1, 0). In directed
    // graphs, each removal covers both cases.
    updateEdge(GraphEvent::EDGE_REMOVAL, 0, 1);
    expectExactDistances(G, pll);

    updateEdge(GraphEvent::EDGE_ADDITION, 0, 1);
    expectExactDistances(G, pll);

    updateEdge(GraphEvent::EDGE_REMOVAL, 1, 0);
    expectExactDistances(G, pll);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingRemoveAsymmetricEdges) {
    // Edges: 0->1, 1->2, 1->4, 2->3, 2->6, 3->0, 3->5, 4->5, 5->2, 6->7, 7->1. In directed
    // graphs, most nodes reach each other only along the orientation of the edges.
    Graph G(8, isWeighted(), isDirected());
    for (const auto &[u, v] : {std::pair<node, node>{0, 1},
                               {1, 2},
                               {1, 4},
                               {2, 3},
                               {2, 6},
                               {3, 0},
                               {3, 5},
                               {4, 5},
                               {5, 2},
                               {6, 7},
                               {7, 1}}) {
        G.addEdge(u, v);
    }

    DynPrunedLandmarkLabeling pll(G);
    pll.run();
    expectExactDistances(G, pll);

    const auto updateEdge = [&](GraphEvent::Type type, node u, node v) -> void {
        if (type == GraphEvent::EDGE_ADDITION) {
            G.addEdge(u, v);
        } else {
            G.removeEdge(u, v);
        }
        pll.update(GraphEvent(type, u, v));
        expectExactDistances(G, pll);
    };

    // 1 still reaches 2 through 4 and 5.
    updateEdge(GraphEvent::EDGE_REMOVAL, 1, 2);
    updateEdge(GraphEvent::EDGE_ADDITION, 1, 2);
    // In directed graphs, the other nodes do not reach 6 and 7 anymore.
    updateEdge(GraphEvent::EDGE_REMOVAL, 2, 6);
    // In directed graphs, no node reaches 0 anymore.
    updateEdge(GraphEvent::EDGE_REMOVAL, 3, 0);
    // 7 reaches 4 directly instead of through 1.
    updateEdge(GraphEvent::EDGE_ADDITION, 7, 4);
    updateEdge(GraphEvent::EDGE_REMOVAL, 1, 4);
    updateEdge(GraphEvent::EDGE_REMOVAL, 5, 2);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingAddEdgeFollowsHubOrder) {
    // Node 2 has the largest degree, so it is the hub with the smallest rank. In directed graphs,
    // adding (3, 2) needs a search from 2 to the nodes that reach 3, and a search from 3 to the
    // nodes that 2 reaches. If the search from 3 runs first, 3 becomes a hub of 2, and removing
    // (4, 1) then gives wrong distances.
    Graph G(5, isWeighted(), isDirected());
    for (const auto &[u, v] : {std::pair<node, node>{0, 3},
                               {1, 2},
                               {1, 3},
                               {1, 4},
                               {2, 0},
                               {2, 1},
                               {2, 3},
                               {2, 4},
                               {3, 0},
                               {3, 4},
                               {4, 1},
                               {4, 3}}) {
        G.addEdge(u, v);
    }

    DynPrunedLandmarkLabeling pll(G);
    pll.run();

    G.addEdge(3, 2);
    pll.update(GraphEvent(GraphEvent::EDGE_ADDITION, 3, 2));
    expectExactDistances(G, pll);

    G.removeEdge(4, 1);
    pll.update(GraphEvent(GraphEvent::EDGE_REMOVAL, 4, 1));
    expectExactDistances(G, pll);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingUpdateBeforeRun) {
    Graph G(3, isWeighted(), isDirected());
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(0, 2);

    DynPrunedLandmarkLabeling pll(G);

    // The labels are still empty, and run() computes them on the updated graph. The distance from
    // 0 to 2 does not change, so a removal on empty labels would look for a hub of (0, 2).
    G.removeEdge(1, 2);
    pll.update(GraphEvent(GraphEvent::EDGE_REMOVAL, 1, 2));
    G.addEdge(2, 1);
    pll.update(GraphEvent(GraphEvent::EDGE_ADDITION, 2, 1));

    pll.run();
    expectExactDistances(G, pll);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingAddEdge) {
    /**	 0       3
     *	  \     / \
     *	   1---2   4
     */

    Graph G(5, isWeighted(), isDirected());

    G.addEdge(0, 1);
    G.addEdge(2, 3);
    G.addEdge(3, 4);

    DynPrunedLandmarkLabeling pll(G);
    pll.run();

    EXPECT_EQ(pll.query(0, 1), 1);
    EXPECT_EQ(pll.query(2, 3), 1);
    EXPECT_EQ(pll.query(2, 4), 2);

    EXPECT_EQ(pll.query(0, 2), none);
    EXPECT_EQ(pll.query(1, 2), none);

    G.addEdge(1, 2);
    pll.update(GraphEvent(GraphEvent::EDGE_ADDITION, 1, 2, 1));

    EXPECT_EQ(pll.query(0, 1), 1);
    EXPECT_EQ(pll.query(2, 3), 1);
    EXPECT_EQ(pll.query(2, 4), 2);

    EXPECT_EQ(pll.query(0, 2), 2);
    EXPECT_EQ(pll.query(1, 2), 1);

    EXPECT_EQ(pll.query(0, 3), 3);
    EXPECT_EQ(pll.query(1, 3), 2);

    EXPECT_EQ(pll.query(0, 4), 4);
    EXPECT_EQ(pll.query(1, 4), 3);
}

TEST_P(DistanceGTest, testDynPrunedLandmarkLabelingBuildClique) {
    const count n = 50;
    Graph G(n, isWeighted(), isDirected());
    DynPrunedLandmarkLabeling pll(G);
    pll.run();

    APSP apsp(G);

    auto checkDistances = [&apsp, &G, &pll]() -> void {
        G.parallelForNodePairs([&apsp, &pll](node u, node v) {
            double distUV = apsp.getDistance(u, v);
            if (distUV == std::numeric_limits<double>::max())
                EXPECT_EQ(pll.query(u, v), std::numeric_limits<count>::max());
            else
                EXPECT_EQ(pll.query(u, v), distUV);
        });
    };

    auto testAddEdge = [&](node s, node t) -> void {
        G.addEdge(s, t);
        pll.update(GraphEvent(GraphEvent::EDGE_ADDITION, s, t));

        apsp.run();
        checkDistances();
    };

    for (node s = 0; s < n - 1; ++s) {
        for (node t = s + 1; t < n; ++t) {
            testAddEdge(s, t);
            if (isDirected())
                testAddEdge(t, s);
        }
    }
}

TEST_F(DistanceGTest, testSTSPSetSourceThrowsOnNodeAboveUpperBound) {
    Graph G(2);
    G.addEdge(0, 1);
    BidirectionalDijkstra dijkstra(G, 0, 1);
    EXPECT_THAT([&]() -> void { dijkstra.setSource(2); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("source node not in the graph")));
}

TEST_F(DistanceGTest, testSTSPSetTargetThrowsOnNodeAboveUpperBound) {
    Graph G(2);
    G.addEdge(0, 1);
    BidirectionalDijkstra dijkstra(G, 0, 1);
    EXPECT_THAT([&]() -> void { dijkstra.setTarget(2); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("target node not in the graph")));
}

TEST_F(DistanceGTest, testSTSPSetTargetsThrowsOnNodeAboveUpperBound) {
    Graph G(2);
    G.addEdge(0, 1);
    BidirectionalDijkstra dijkstra(G, 0, 1);
    const std::vector<node> targets{1, 2};
    EXPECT_THAT([&]() -> void { dijkstra.setTargets(targets.begin(), targets.end()); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("target node not in the graph")));
}

} /* namespace NetworKit */
