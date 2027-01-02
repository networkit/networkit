/*
 * CentralityGTest.cpp
 *
 *  Created on: 19.02.2014
 *      Author: cls
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <unordered_set>

#include <gmock/gmock-more-matchers.h>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Parallelism.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/centrality/ApproxBetweenness.hpp>
#include <networkit/centrality/ApproxCloseness.hpp>
#include <networkit/centrality/ApproxElectricalCloseness.hpp>
#include <networkit/centrality/ApproxGroupBetweenness.hpp>
#include <networkit/centrality/ApproxSpanningEdge.hpp>
#include <networkit/centrality/Betweenness.hpp>
#include <networkit/centrality/Closeness.hpp>
#include <networkit/centrality/ComplexPaths.hpp>
#include <networkit/centrality/CoreDecomposition.hpp>
#include <networkit/centrality/DegreeCentrality.hpp>
#include <networkit/centrality/DynApproxBetweenness.hpp>
#include <networkit/centrality/DynKatzCentrality.hpp>
#include <networkit/centrality/DynTopHarmonicCloseness.hpp>
#include <networkit/centrality/EigenvectorCentrality.hpp>
#include <networkit/centrality/EstimateBetweenness.hpp>
#include <networkit/centrality/ForestCentrality.hpp>
#include <networkit/centrality/GedWalk.hpp>
#include <networkit/centrality/GroupCloseness.hpp>
#include <networkit/centrality/GroupClosenessGrowShrink.hpp>
#include <networkit/centrality/GroupClosenessLocalSearch.hpp>
#include <networkit/centrality/GroupClosenessLocalSwaps.hpp>
#include <networkit/centrality/GroupDegree.hpp>
#include <networkit/centrality/GroupHarmonicCloseness.hpp>
#include <networkit/centrality/HarmonicCloseness.hpp>
#include <networkit/centrality/KPathCentrality.hpp>
#include <networkit/centrality/KadabraBetweenness.hpp>
#include <networkit/centrality/KatzCentrality.hpp>
#include <networkit/centrality/LaplacianCentrality.hpp>
#include <networkit/centrality/LocalClusteringCoefficient.hpp>
#include <networkit/centrality/LocalPartitionCoverage.hpp>
#include <networkit/centrality/LocalSquareClusteringCoefficient.hpp>
#include <networkit/centrality/PageRank.hpp>
#include <networkit/centrality/PercolationCentrality.hpp>
#include <networkit/centrality/PermanenceCentrality.hpp>
#include <networkit/centrality/Sfigality.hpp>
#include <networkit/centrality/SpanningEdgeCentrality.hpp>
#include <networkit/community/ClusteringGenerator.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/distance/Dijkstra.hpp>
#include <networkit/generators/DorogovtsevMendesGenerator.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/generators/HyperbolicGenerator.hpp>
#include <networkit/graph/BFS.hpp>
#include <networkit/graph/Dijkstra.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/EdgeListReader.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/io/SNAPGraphReader.hpp>
#include <networkit/structures/Cover.hpp>
#include <networkit/structures/Partition.hpp>

namespace NetworKit {

using ::testing::ElementsAre;
using ::testing::ElementsAreArray;
using ::testing::HasSubstr;
using ::testing::Pair;
using ::testing::ThrowsMessage;

class CentralityGTest : public testing::TestWithParam<std::pair<bool, bool>> {
protected:
    bool isDirected() const noexcept;
    bool isWeighted() const noexcept;
};

INSTANTIATE_TEST_SUITE_P(InstantiationName, CentralityGTest,
                         testing::Values(std::make_pair(false, false), std::make_pair(true, false),
                                         std::make_pair(false, true), std::make_pair(true, true)));

bool CentralityGTest::isWeighted() const noexcept {
    return GetParam().first;
}

bool CentralityGTest::isDirected() const noexcept {
    return GetParam().second;
}

TEST_F(CentralityGTest, testBetweennessCentrality) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    Betweenness centrality(G);
    centrality.run();
    std::vector<double> bc = centrality.scores();
    std::vector<double> result = {0., 0., 15., 3., 3., 1.};

    const double tol = 1e-3;
    G.forNodes([&](node u) { EXPECT_NEAR(result[u], bc[u], tol); });

    Betweenness centralityNorm(G, true);
    centralityNorm.run();
    bc = centralityNorm.scores();
    const double pairs = (n - 1) * (n - 2);
    G.forNodes([&](node u) { EXPECT_NEAR(result[u] / pairs, bc[u], tol); });
}

TEST_F(CentralityGTest, testBetweennessCentralityNormalizationSmallN) {
    // Normalization divided the scores by (n - 1) * (n - 2), which is 0 for n < 3,
    // turning every normalized score into NaN (0/0).
    Graph single(1);
    Betweenness bcSingle(single, true);
    bcSingle.run();
    EXPECT_THAT(bcSingle.scores(), testing::ElementsAre(0.0));

    Graph pair(2);
    pair.indexEdges();
    pair.addEdge(0, 1);
    Betweenness bcPair(pair, true, true);
    bcPair.run();
    EXPECT_THAT(bcPair.scores(), testing::ElementsAre(0.0, 0.0));

    // Weighted graph: covers the Dijkstra branch of Betweenness::run().
    Graph pairW(2, true);
    pairW.addEdge(0, 1, 2.0);
    Betweenness bcPairW(pairW, true);
    bcPairW.run();
    EXPECT_THAT(bcPairW.scores(), testing::ElementsAre(0.0, 0.0));
}

TEST_F(CentralityGTest, testBetweennessEmptyAndDeletedSourceGraphs) {
    // The per-thread placeholder SSSPs used literal source 0, which the validated SSSP
    // constructor rejects inside the OpenMP region -> std::terminate.
    Graph empty(0);
    Betweenness bcEmpty(empty);
    bcEmpty.run();
    EXPECT_THAT(bcEmpty.scores(), testing::IsEmpty());

    ApproxBetweenness abcEmpty(empty, 0.1);
    abcEmpty.run();
    EXPECT_THAT(abcEmpty.scores(), testing::IsEmpty());

    // Path 1-2-3-4 without node 0; its diameter of 3 makes ApproxBetweenness sample paths.
    Graph unweighted(5);
    unweighted.removeNode(0);
    unweighted.addEdge(1, 2);
    unweighted.addEdge(2, 3);
    unweighted.addEdge(3, 4);
    const Graph weighted(unweighted, true, false); // Dijkstra instead of BFS

    const auto expectScores = [](const Graph &G) -> void {
        Betweenness bc(G);
        bc.run();
        // Unnormalized scores count both (s, t) and (t, s) on undirected graphs.
        EXPECT_THAT(bc.scores(), testing::ElementsAre(0.0, 0.0, 4.0, 4.0, 0.0));

        ApproxBetweenness abc(G, 0.1);
        abc.run();
        EXPECT_THAT(abc.scores(),
                    testing::ElementsAre(0.0, 0.0, testing::Ge(0.0), testing::Ge(0.0), 0.0));
    };
    expectScores(unweighted);
    expectScores(weighted);
}

TEST_F(CentralityGTest, testBetweenness2Centrality) {
    /* Graph:
          0    3
          \  / \
          2    5
          /  \ /
          1    4
    */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    Betweenness centrality(G);
    centrality.run();
    std::vector<double> bc = centrality.scores();

    const double tol = 1e-3;
    EXPECT_NEAR(0.0, bc[0], tol);
    EXPECT_NEAR(0.0, bc[1], tol);
    EXPECT_NEAR(15.0, bc[2], tol);
    EXPECT_NEAR(3.0, bc[3], tol);
    EXPECT_NEAR(3.0, bc[4], tol);
    EXPECT_NEAR(1.0, bc[5], tol);
}

TEST_F(CentralityGTest, testBetweennessCompactScores) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    G.removeNode(4); // remove a node to test compactScores

    Betweenness centrality(G);
    centrality.run();
    std::vector<double> bc = centrality.compactScores();

    Graph G2(n - 1);

    G2.addEdge(0, 2);
    G2.addEdge(1, 2);
    G2.addEdge(2, 3);
    G2.addEdge(3, 4);

    Betweenness centrality2(G);
    centrality2.run();
    std::vector<double> bc2 = centrality2.scores();
    for (size_t i = 0; i < bc.size(); i++) {
        EXPECT_EQ(bc[i], bc2[i]);
    }
}

TEST_F(CentralityGTest, testBetweennessCompactEdgeScores) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n);

    G.indexEdges();

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    G.removeEdge(2, 4); // remove an edge to test compactEdgeScores

    Betweenness centrality(G, false, true);
    centrality.run();
    std::vector<double> bc = centrality.compactEdgeScores();

    Graph G2(n);

    G2.indexEdges();

    G2.addEdge(0, 2);
    G2.addEdge(1, 2);
    G2.addEdge(2, 3);
    G2.addEdge(3, 5);
    G2.addEdge(4, 5);

    Betweenness centrality2(G2, false, true);
    centrality2.run();
    std::vector<double> bc2 = centrality2.edgeScores();
    for (size_t i = 0; i < bc.size(); i++) {
        EXPECT_EQ(bc[i], bc2[i]);
    }
}

TEST_F(CentralityGTest, runApproxBetweennessSmallGraph) {
    /* Graph:
     0    3
      \  / \
       2   5
      / \ /
     1   4
    */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    double epsilon = 0.1; // error
    double delta = 0.1;   // confidence
    ApproxBetweenness centrality(G, epsilon, delta);
    centrality.run();
    std::vector<double> bc = centrality.scores();

    ASSERT_LE(centrality.scores().size(), 1.0 / (epsilon * epsilon));

    DEBUG("scores: ", bc);
}

TEST_F(CentralityGTest, runApproxBetweenness) {
    DorogovtsevMendesGenerator generator(100);
    Graph G1 = generator.generate();
    Graph G(G1, true, false);
    ApproxBetweenness bc(G, 0.1, 0.1);
    bc.run();
    ApproxBetweenness bc1(G1, 0.1, 0.1);
    bc1.run();
}

TEST_F(CentralityGTest, testApproxBetweennessDirected) {
    Aux::Random::setSeed(42, true);
    const Graph unweighted = ErdosRenyiGenerator(100, 0.05, true).generate();
    Graph weighted = GraphTools::toWeighted(unweighted);
    weighted.forEdges([&](node u, node v) -> void {
        weighted.setWeight(u, v, 1. + static_cast<edgeweight>((u + 2 * v) % 4));
    });

    const double epsilon = 0.025;
    for (const Graph *G : std::array<const Graph *, 2>{&unweighted, &weighted}) {
        Betweenness exact(*G, true);
        exact.run();
        ApproxBetweenness approximate(*G, epsilon, 0.1);
        approximate.run();

        double largestExact = 0;
        G->forNodes([&](node u) -> void {
            largestExact = std::max(largestExact, exact.score(u));
            EXPECT_NEAR(approximate.score(u), exact.score(u), epsilon);
        });
        EXPECT_GT(largestExact, epsilon);
    }
}

TEST_F(CentralityGTest, testBetweennessCentralityWeighted) {
    /* Graph:
     0    3   6
      \  / \ /
       2 -- 5
      /  \ / \
     1    4   7

     Edges in the upper row have weight 3,
     the edge in the middle row has weight 1.5,
     edges in the lower row have weight 2.
    */
    count n = 8;
    Graph G(n, true);

    G.addEdge(0, 2, 3);
    G.addEdge(1, 2, 2);
    G.addEdge(2, 3, 3);
    G.addEdge(2, 4, 2);
    G.addEdge(2, 5, 1.5);
    G.addEdge(3, 5, 3);
    G.addEdge(4, 5, 2);
    G.addEdge(5, 6, 3);
    G.addEdge(5, 7, 2);

    Betweenness centrality(G);
    centrality.run();
    std::vector<double> bc = centrality.scores();

    const double tol = 1e-3;
    EXPECT_NEAR(0.0, bc[0], tol);
    EXPECT_NEAR(0.0, bc[1], tol);
    EXPECT_NEAR(23.0, bc[2], tol);
    EXPECT_NEAR(0.0, bc[3], tol);
    EXPECT_NEAR(0.0, bc[4], tol);
    EXPECT_NEAR(23.0, bc[5], tol);
    EXPECT_NEAR(0.0, bc[6], tol);
    EXPECT_NEAR(0.0, bc[7], tol);
}

TEST_F(CentralityGTest, testPercolationCentrality) {
    /* Graph:
     0 - 1 - 2 - 3
    Only node 0 has a positive state, so only paths starting at node 0 count.
    */
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);

    PercolationCentrality pc(G, {1.0, 0.0, 0.0, 0.0});
    pc.run();
    const std::vector<double> expected = {0.0, 1.0, 0.5, 0.0};
    G.forNodes([&](node u) { EXPECT_DOUBLE_EQ(pc.score(u), expected[u]); });
    EXPECT_DOUBLE_EQ(pc.maximum(), 1.0);
}

TEST_P(CentralityGTest, testPercolationCentralityUniformStatesEqualBetweenness) {
    /* Graph:
        1
       / \
      0 - 3 - 4     5 (deleted)     6 (isolated)
       \ /
        2
    Unweighted, the edge 0 - 3 is the only shortest path from 0 to 3. With the
    weights below, the paths through 1 and through 2 are as short as that edge.
    */
    Graph G(7, isWeighted(), isDirected());
    G.addEdge(0, 1, 1.0);
    G.addEdge(0, 2, 2.0);
    G.addEdge(0, 3, 3.0);
    G.addEdge(1, 3, 2.0);
    G.addEdge(2, 3, 1.0);
    G.addEdge(3, 4, 1.5);
    G.removeNode(5);
    // The state of the deleted node is ignored.
    std::vector<double> states(G.upperNodeIdBound(), 0.5);
    states[5] = 1.0;

    PercolationCentrality pc(G, states);
    pc.run();
    Betweenness bc(G, true);
    bc.run();
    G.forNodes([&](node u) { EXPECT_NEAR(pc.score(u), bc.score(u), 1e-12); });
    EXPECT_GT(pc.score(3), 0.0);
}

TEST_F(CentralityGTest, testPercolationCentralityWeighted) {
    /* Graph:
     0 - 1 - 2, edges of weight 1, plus an edge 0 - 2 of weight w.
    Only node 0 has a positive state. Node 1 lies on the only shortest path from
    0 to 2 if w > 2, on one of two if w = 2, and on none if w < 2.
    */
    for (const auto &[weight, expected] :
         std::array{std::pair{3.0, 1.0}, std::pair{2.0, 0.5}, std::pair{1.0, 0.0}}) {
        Graph G(3, true);
        G.addEdge(0, 1, 1.0);
        G.addEdge(1, 2, 1.0);
        G.addEdge(0, 2, weight);

        PercolationCentrality pc(G, {1.0, 0.0, 0.0});
        pc.run();
        EXPECT_DOUBLE_EQ(pc.score(0), 0.0);
        EXPECT_DOUBLE_EQ(pc.score(1), expected);
        EXPECT_DOUBLE_EQ(pc.score(2), 0.0);
    }
}

TEST_F(CentralityGTest, testPercolationCentralityDegenerateInput) {
    using testing::ElementsAre;
    using testing::HasSubstr;
    using testing::ThrowsMessage;
    // Fewer than three nodes: no node lies between two others.
    Graph G(2);
    G.addEdge(0, 1);
    PercolationCentrality twoNodes(G, {1.0, 1.0});
    twoNodes.run();
    EXPECT_THAT(twoNodes.scores(), ElementsAre(0.0, 0.0));

    // No positive state: no path counts.
    G.addNode();
    G.addEdge(1, 2);
    PercolationCentrality noSources(G, {0.0, 0.0, 0.0});
    noSources.run();
    EXPECT_THAT(noSources.scores(), ElementsAre(0.0, 0.0, 0.0));

    // A node was added to the graph after the states were given.
    G.addNode();
    EXPECT_THAT([&]() -> void { noSources.run(); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("upperNodeIdBound")));
}

TEST_F(CentralityGTest, testPercolationCentralityInvalidInput) {
    using testing::HasSubstr;
    using testing::ThrowsMessage;
    Graph G(3);
    EXPECT_THAT([&]() -> void { PercolationCentrality pc(G, {0.0, 0.0}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("upperNodeIdBound")));
    EXPECT_THAT([&]() -> void { PercolationCentrality pc(G, {0.0, 0.0, -0.1}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("[0, 1]")));
    EXPECT_THAT([&]() -> void { PercolationCentrality pc(G, {0.0, 0.0, 1.1}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("[0, 1]")));
    EXPECT_THAT([&]() -> void { PercolationCentrality pc(G, {0.0, 0.0, std::nan("")}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("[0, 1]")));
}

// TODO: replace by smaller graph
TEST_F(CentralityGTest, testKatzCentralityDirected) {
    Aux::Log::setLogLevel("QUIET");
    const auto G = SNAPGraphReader{}.read("input/wiki-Vote.txt");
    KatzCentrality kc(G, 5e-4);
    kc.run();
    EXPECT_EQ(kc.ranking().front().first, 699);
}

TEST_F(CentralityGTest, testKatzTopk) {
    Aux::Log::setLogLevel("QUIET");
    const auto G = METISGraphReader{}.read("input/caidaRouterLevel.graph");

    KatzCentrality exactAlgo(G, 0, 1.0);
    DynKatzCentrality topAlgo(G, 100);
    exactAlgo.run();
    topAlgo.run();

    // We cannot compare the ranking as the algorithms might return different
    // rankings for nodes that have equal/nearly equal scores. Instead,
    // epsilon-compare the exact scores of the i-th node and the expected i-th
    // node.
    auto exactRanking = exactAlgo.ranking();
    auto topRanking = topAlgo.ranking();
    for (count i = 0; i < std::min(G.numberOfNodes(), static_cast<count>(100)); i++)
        EXPECT_NEAR(exactAlgo.score(topRanking[i].first), exactRanking[i].second, 1e-6);
}

TEST_F(CentralityGTest, testKatzDynamicAddition) {
    Graph G = METISGraphReader{}.read("input/caidaRouterLevel.graph");
    DynKatzCentrality kc(G, 100);
    DEBUG("start kc run");
    kc.run();
    DEBUG("finish kc");
    Aux::Random::setSeed(42, false);
    node u, v;
    do {
        u = GraphTools::randomNode(G);
        v = GraphTools::randomNode(G);
    } while (G.hasEdge(u, v));
    GraphEvent e(GraphEvent::EDGE_ADDITION, u, v, 1.0);
    kc.update(e);
    G.addEdge(u, v);
    DynKatzCentrality kc2(G, 100);
    kc2.run();
    const edgeweight tol = 1e-9;
    for (count i = 0; i <= std::min(kc.levelReached, kc2.levelReached); i++) {
        INFO("i = ", i);
        G.forNodes([&](node u) { EXPECT_EQ(kc.nPaths[i][u], kc2.nPaths[i][u]); });
    }
    G.forNodes([&](node u) {
        EXPECT_NEAR(kc.score(u), kc2.score(u), tol);
        EXPECT_NEAR(kc.bound(u), kc2.bound(u), tol);
    });

    INFO("Level reached: ", kc.levelReached, ", ", kc2.levelReached);
}

TEST_F(CentralityGTest, testKatzDynamicDeletion) {
    Graph G = METISGraphReader{}.read("input/caidaRouterLevel.graph");
    DynKatzCentrality kc(G, 100);
    DEBUG("start kc run");
    kc.run();
    DEBUG("finish kc");
    std::pair<node, node> p = GraphTools::randomEdge(G);
    node u = p.first;
    node v = p.second;
    INFO("Deleting edge ", u, ", ", v);
    GraphEvent e(GraphEvent::EDGE_REMOVAL, u, v, 1.0);
    G.removeEdge(u, v);
    kc.update(e);
    DynKatzCentrality kc2(G, 100);
    kc2.run();
    const edgeweight tol = 1e-9;
    for (count i = 0; i <= std::min(kc.levelReached, kc2.levelReached); i++) {
        INFO("i = ", i);
        G.forNodes([&](node u) {
            if (kc.nPaths[i][u] != kc2.nPaths[i][u]) {
                INFO("i = ", i, ", node ", u, ", dyn kc paths: ", kc.nPaths[i][u],
                     ", stat paths: ", kc2.nPaths[i][u]);
            }
            EXPECT_EQ(kc.nPaths[i][u], kc2.nPaths[i][u]);
        });
    }
    G.forNodes([&](node u) {
        EXPECT_NEAR(kc.score(u), kc2.score(u), tol);
        EXPECT_NEAR(kc.bound(u), kc2.bound(u), tol);
    });

    INFO("Level reached: ", kc.levelReached, ", ", kc2.levelReached);
}

TEST_F(CentralityGTest, testKatzDynamicBuilding) {
    Graph GIn = METISGraphReader{}.read("input/hep-th.graph");

    // Find a single max-degree node and add its edges to G.
    // (This guarantees that alpha is correct.)
    node maxNode = 0;
    GIn.forNodes([&](node u) {
        if (GIn.degree(u) > GIn.degree(maxNode))
            maxNode = u;
    });

    Graph G(GIn.upperNodeIdBound());

    GIn.forEdgesOf(maxNode, [&](node u, edgeweight) { G.addEdge(maxNode, u); });

    // Now run the algo. and add other some edges to check the correctness of
    // the dynamic part.
    DynKatzCentrality dynAlgo(G, 100);
    dynAlgo.run();

    count edgesProcessed = 0;
    GIn.forEdges([&](node u, node v) {
        if (u == maxNode || v == maxNode)
            return;
        if (edgesProcessed > 1000)
            return;
        GraphEvent e(GraphEvent::EDGE_ADDITION, u, v, 1.0);
        dynAlgo.update(e);
        G.addEdge(u, v);
        edgesProcessed++;
    });

    DynKatzCentrality topAlgo(G, 100);
    topAlgo.run();

    auto topRanking = topAlgo.ranking();
    auto dynRanking = dynAlgo.ranking();
    for (count i = 0; i < std::min(G.numberOfNodes(), count{100}); i++)
        EXPECT_FALSE(dynAlgo.areDistinguished(topRanking[i].first, dynRanking[i].first))
            << "Nodes " << topRanking[i].first << " and " << dynRanking[i].first
            << " should not be distinguished!";
}

TEST_F(CentralityGTest, testKatzDirectedAddition) {
    // Same graph as in testCoreDecompositionDirected.
    count n = 16;
    Graph G(n, false, true);

    G.addEdge(2, 4);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 7);
    G.addEdge(6, 7);

    G.addEdge(6, 8);
    G.addEdge(6, 9);
    G.addEdge(6, 11);
    G.addEdge(7, 12);
    G.addEdge(8, 9);

    G.addEdge(8, 10);
    G.addEdge(8, 11);
    G.addEdge(8, 13);
    G.addEdge(9, 10);
    G.addEdge(9, 11);

    G.addEdge(9, 13);
    G.addEdge(10, 11);
    G.addEdge(10, 13);
    G.addEdge(10, 14);
    G.addEdge(11, 13);

    G.addEdge(11, 14);
    G.addEdge(12, 15);
    G.addEdge(13, 14);
    G.addEdge(14, 15);

    DynKatzCentrality kc(G, 5);
    kc.run();

    node u, v;
    Aux::Random::setSeed(42, false);
    do {
        u = GraphTools::randomNode(G);
        v = GraphTools::randomNode(G);
    } while (G.hasEdge(u, v));
    GraphEvent e(GraphEvent::EDGE_ADDITION, u, v, 1.0);
    kc.update(e);
    G.addEdge(u, v);

    DynKatzCentrality kc2(G, 5);
    kc2.run();

    for (count i = 0; i <= std::min(kc.levelReached, kc2.levelReached); i++) {
        G.forNodes([&](node u) { EXPECT_EQ(kc.nPaths[i][u], kc2.nPaths[i][u]); });
    }
    const edgeweight tol = 1e-9;
    G.forNodes([&](node u) {
        EXPECT_NEAR(kc.score(u), kc2.score(u), tol);
        EXPECT_NEAR(kc.bound(u), kc2.bound(u), tol);
    });

    INFO("Level reached: ", kc.levelReached, ", ", kc2.levelReached);
}

TEST_F(CentralityGTest, testKatzDirectedDeletion) {
    // Same graph as in testCoreDecompositionDirected.
    count n = 16;
    Graph G(n, false, true);

    G.addEdge(2, 4);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 7);
    G.addEdge(6, 7);

    G.addEdge(6, 8);
    G.addEdge(6, 9);
    G.addEdge(6, 11);
    G.addEdge(7, 12);
    G.addEdge(8, 9);

    G.addEdge(8, 10);
    G.addEdge(8, 11);
    G.addEdge(8, 13);
    G.addEdge(9, 10);
    G.addEdge(9, 11);

    G.addEdge(9, 13);
    G.addEdge(10, 11);
    G.addEdge(10, 13);
    G.addEdge(10, 14);
    G.addEdge(11, 13);

    G.addEdge(11, 14);
    G.addEdge(12, 15);
    G.addEdge(13, 14);
    G.addEdge(14, 15);

    DynKatzCentrality kc(G, 5);
    kc.run();

    Aux::Random::setSeed(42, false);
    std::pair<node, node> p = GraphTools::randomEdge(G);
    node u = p.first;
    node v = p.second;
    INFO("Removing ", u, " -> ", v);
    GraphEvent e(GraphEvent::EDGE_REMOVAL, u, v, 1.0);
    G.removeEdge(u, v);
    kc.update(e);

    DynKatzCentrality kc2(G, 5);
    kc2.run();

    for (count i = 0; i <= std::min(kc.levelReached, kc2.levelReached); i++) {
        G.forNodes([&](node u) {
            EXPECT_EQ(kc.nPaths[i][u], kc2.nPaths[i][u])
                << i << "-length paths ending in " << u << " do not match!";
        });
    }
    const edgeweight tol = 1e-9;
    G.forNodes([&](node u) {
        EXPECT_NEAR(kc.score(u), kc2.score(u), tol);
        EXPECT_NEAR(kc.bound(u), kc2.bound(u), tol);
    });

    INFO("Level reached: ", kc.levelReached, ", ", kc2.levelReached);
}

TEST_P(CentralityGTest, testPageRank) {
    SNAPGraphReader reader(isDirected());
    auto G = reader.read("input/wiki-Vote.txt");

    auto doTest = [&G](PageRank::Norm norm) {
        PageRank pr(G);
        pr.norm = norm;
        pr.run();

        auto pr_ranking = pr.ranking();
        constexpr double eps = 1e-3;
        if (G.isDirected()) {
            EXPECT_EQ(pr_ranking[0].first, 326);
            EXPECT_NEAR(pr_ranking[0].second, 0.00460, eps);
        } else {
            EXPECT_EQ(pr_ranking[0].first, 699);
            EXPECT_NEAR(pr_ranking[0].second, 0.00432, eps);
        }

        constexpr count maxIterations = 2;
        pr.maxIterations = maxIterations;
        pr.run();
        EXPECT_LE(pr.numberOfIterations(), maxIterations);
    };

    doTest(PageRank::Norm::L1_NORM);
    doTest(PageRank::Norm::L2_NORM);
}

TEST_F(CentralityGTest, testPageRankOnEmptyGraph) {
    const Graph G(0);

    PageRank pr(G);
    pr.run();

    EXPECT_THAT(pr.scores(), testing::IsEmpty());
    EXPECT_THAT(pr.ranking(), testing::IsEmpty());
    EXPECT_EQ(pr.numberOfIterations(), 0);
    EXPECT_DOUBLE_EQ(pr.maximum(), 0.0);
}

TEST_F(CentralityGTest, testPageRankInvalidDampingFactor) {
    const Graph G(3);
    const auto throwsDamping =
        testing::ThrowsMessage<std::invalid_argument>(testing::HasSubstr("damping factor"));
    for (double damp : {-0.1, 1.0, 1.5, std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THAT([&]() -> void { PageRank(G, damp); }, throwsDamping);
    }
    EXPECT_NO_THROW(PageRank(G, 0.0));
}

TEST_F(CentralityGTest, testPageRankInvalidTolerance) {
    const Graph G(3);
    const auto throwsTolerance =
        testing::ThrowsMessage<std::invalid_argument>(testing::HasSubstr("tolerance"));
    for (double tol : {0.0, -1e-8, std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THAT([&]() -> void { PageRank(G, 0.85, tol); }, throwsTolerance);
    }
}

TEST_P(CentralityGTest, testNormalizedPageRank) {
    /* Graph:
     0 <---> 1
     \-> 2 <-/
     3       4

     Node 0,1 have directed edges to each other. Both have also an
     edge to node 2. Node 3 and 4 are isolated from the rest (sinks).
     This example is taken from "Comparing Apples and Oranges:
     Normalized PageRank for Evolving Graphs" by Berberich et al.
    */
    count n = 5;
    Graph G(n, isWeighted(), isDirected());
    G.addEdge(0, 1);
    G.addEdge(1, 0);
    G.addEdge(0, 2);
    G.addEdge(1, 2);

    auto doTest = [&G](PageRank::Norm norm) {
        PageRank pr(G, 0.85, 1e-8, true, PageRank::SinkHandling::DISTRIBUTE_SINKS);
        pr.norm = norm;
        pr.run();

        auto pr_scores = pr.scores();
        const double tol = 2e-4;

        // Values should be the same as in the original paper
        if (G.isDirected()) {
            EXPECT_NEAR(pr_scores[0], 1.7391, tol);
            EXPECT_NEAR(pr_scores[1], 1.7391, tol);
            EXPECT_NEAR(pr_scores[2], 2.4781, tol);
            EXPECT_NEAR(pr_scores[3], 1.0, tol);
            EXPECT_NEAR(pr_scores[4], 1.0, tol);
        } else {
            EXPECT_NEAR(pr_scores[0], 7.4026, tol);
            EXPECT_NEAR(pr_scores[1], 7.4026, tol);
            EXPECT_NEAR(pr_scores[2], 5.1948, tol);
            EXPECT_NEAR(pr_scores[3], 1.0, tol);
            EXPECT_NEAR(pr_scores[4], 1.0, tol);
        }
    };

    doTest(PageRank::Norm::L1_NORM);
    doTest(PageRank::Norm::L2_NORM);
}

TEST_F(CentralityGTest, testEigenvectorCentrality) {
    /* Graph:
     0    3   6
      \  / \ /
       2 -- 5
      /  \ / \
     1    4   7

     Edges in the upper row have weight 3,
     the edge in the middle row has weight 1.5,
     edges in the lower row have weight 2.
    */
    count n = 8;
    Graph G(n, true);

    G.addEdge(0, 2, 3);
    G.addEdge(1, 2, 2);
    G.addEdge(2, 3, 3);
    G.addEdge(2, 4, 2);
    G.addEdge(2, 5, 1.5);
    G.addEdge(3, 5, 3);
    G.addEdge(4, 5, 2);
    G.addEdge(5, 6, 3);
    G.addEdge(5, 7, 2);

    EigenvectorCentrality centrality(G);
    centrality.run();
    std::vector<double> cen = centrality.scores();

    // computed with Matlab
    const double tol = 1e-4;
    EXPECT_NEAR(0.2254, std::fabs(cen[0]), tol);
    EXPECT_NEAR(0.1503, std::fabs(cen[1]), tol);
    EXPECT_NEAR(0.5290, std::fabs(cen[2]), tol);
    EXPECT_NEAR(0.4508, std::fabs(cen[3]), tol);
    EXPECT_NEAR(0.3006, std::fabs(cen[4]), tol);
    EXPECT_NEAR(0.5290, std::fabs(cen[5]), tol);
    EXPECT_NEAR(0.2254, std::fabs(cen[6]), tol);
    EXPECT_NEAR(0.1503, std::fabs(cen[7]), tol);
}

TEST_F(CentralityGTest, testEigenvectorCentralityEmptyGraph) {
    Graph G(0);

    EigenvectorCentrality centrality(G);
    centrality.run();

    EXPECT_TRUE(centrality.scores().empty());
}

TEST_P(CentralityGTest, testEigenvectorCentralityNoEdges) {
    for (count n : {1, 2, 5}) {
        Graph G(n, isWeighted(), isDirected());

        EigenvectorCentrality centrality(G);
        centrality.run();
        const std::vector<double> cen = centrality.scores();

        ASSERT_EQ(n, cen.size());

        double squaredNorm = 0.0;
        for (node u = 0; u < n; ++u) {
            EXPECT_TRUE(std::isfinite(cen[u]));
            EXPECT_NEAR(1.0 / std::sqrt(static_cast<double>(n)), cen[u], 1e-12);
            squaredNorm += cen[u] * cen[u];
        }
        EXPECT_NEAR(1.0, squaredNorm, 1e-12);
    }
}

TEST_F(CentralityGTest, testEigenvectorCentralityIsolatedNode) {
    count n = 9;
    Graph G(n, true);

    G.addEdge(0, 2, 3);
    G.addEdge(1, 2, 2);
    G.addEdge(2, 3, 3);
    G.addEdge(2, 4, 2);
    G.addEdge(2, 5, 1.5);
    G.addEdge(3, 5, 3);
    G.addEdge(4, 5, 2);
    G.addEdge(5, 6, 3);
    G.addEdge(5, 7, 2);

    EigenvectorCentrality centrality(G);
    centrality.run();
    std::vector<double> cen = centrality.scores();

    const double tol = 1e-4;
    EXPECT_NEAR(0.2254, std::fabs(cen[0]), tol);
    EXPECT_NEAR(0.1503, std::fabs(cen[1]), tol);
    EXPECT_NEAR(0.5290, std::fabs(cen[2]), tol);
    EXPECT_NEAR(0.4508, std::fabs(cen[3]), tol);
    EXPECT_NEAR(0.3006, std::fabs(cen[4]), tol);
    EXPECT_NEAR(0.5290, std::fabs(cen[5]), tol);
    EXPECT_NEAR(0.2254, std::fabs(cen[6]), tol);
    EXPECT_NEAR(0.1503, std::fabs(cen[7]), tol);
    EXPECT_NEAR(0.0, cen[8], tol);
}

TEST_F(CentralityGTest, testEigenvectorCentralityDirectedAcyclic) {
    Graph G(2, false, true);
    G.addEdge(0, 1);

    EigenvectorCentrality centrality(G);
    centrality.run();
    const std::vector<double> cen = centrality.scores();

    ASSERT_EQ(2u, cen.size());
    EXPECT_TRUE(std::isfinite(cen[0]));
    EXPECT_TRUE(std::isfinite(cen[1]));
}

TEST_F(CentralityGTest, testPageRankCentrality) {
    /* Graph:
     0    3   6
      \  / \ /
       2 -- 5
      /  \ / \
     1    4   7

     Edges in the upper row have weight 3,
     the edge in the middle row has weight 1.5,
     edges in the lower row have weight 2.
    */
    count n = 8;
    Graph G(n, true);

    G.addEdge(0, 2, 3);
    G.addEdge(1, 2, 2);
    G.addEdge(2, 3, 3);
    G.addEdge(2, 4, 2);
    G.addEdge(2, 5, 1.5);
    G.addEdge(3, 5, 3);
    G.addEdge(4, 5, 2);
    G.addEdge(5, 6, 3);
    G.addEdge(5, 7, 2);

    double damp = 0.85;
    PageRank centrality(G, damp);
    centrality.run();
    std::vector<double> cen = centrality.scores();

    // compare to Matlab results
    const double tol = 1e-4;
    EXPECT_NEAR(0.0753, std::fabs(cen[0]), tol);
    EXPECT_NEAR(0.0565, std::fabs(cen[1]), tol);
    EXPECT_NEAR(0.2552, std::fabs(cen[2]), tol);
    EXPECT_NEAR(0.1319, std::fabs(cen[3]), tol);
    EXPECT_NEAR(0.0942, std::fabs(cen[4]), tol);
    EXPECT_NEAR(0.2552, std::fabs(cen[5]), tol);
    EXPECT_NEAR(0.0753, std::fabs(cen[6]), tol);
    EXPECT_NEAR(0.0565, std::fabs(cen[7]), tol);
}

TEST_F(CentralityGTest, benchSequentialBetweennessCentralityOnRealGraph) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");
    Betweenness bc(G);
    bc.run();
    std::vector<std::pair<node, double>> ranking = bc.ranking();
    INFO("Highest rank: ", ranking[0].first, " with score ", ranking[0].second);
}

TEST_F(CentralityGTest, benchParallelBetweennessCentralityOnRealGraph) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");
    Betweenness bc(G);
    bc.run();
    std::vector<std::pair<node, double>> ranking = bc.ranking();
    INFO("Highest rank: ", ranking[0].first, " with score ", ranking[0].second);
}

TEST_F(CentralityGTest, benchEigenvectorCentralityOnRealGraph) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");
    EigenvectorCentrality cen(G);
    cen.run();
    std::vector<std::pair<node, double>> ranking = cen.ranking();
    INFO("Highest rank: ", ranking[0].first, " with score ", ranking[0].second);
}

TEST_F(CentralityGTest, benchPageRankCentralityOnRealGraph) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");
    double damp = 0.85;
    PageRank cen(G, damp);
    cen.run();
    std::vector<std::pair<node, double>> ranking = cen.ranking();
    INFO("Highest rank: ", ranking[0].first, " with score ", ranking[0].second);
}

TEST_F(CentralityGTest, benchNormalizedPageRankCentralityOnRealGraph) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");
    double damp = 0.85;
    PageRank cen(G, damp, 1e-8, true);
    cen.run();
    std::vector<std::pair<node, double>> ranking = cen.ranking();
    INFO("Highest rank: ", ranking[0].first, " with score ", ranking[0].second);
}

TEST_F(CentralityGTest, runEstimateBetweenness) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");

    EstimateBetweenness abc2(G, 100);
    abc2.run();

    DEBUG("approximated betweenness scores: ", abc2.scores());
}

// FIXME look out for tolerance limit in paper sample nodes
TEST_F(CentralityGTest, testApproxClosenessCentralityOnRealGraph) {
    METISGraphReader reader;
    Graph G = reader.read("input/celegans_metabolic.graph");

    ApproxCloseness acc(G, 453, 0, true);
    acc.run();

    std::vector<double> acc_scores = acc.scores();

    ASSERT_EQ(acc_scores.size(), 453);

    // compare sampled approx closeness values vs real closeness values
    // its a good compromise to not let the exact closness algorithm run
    ASSERT_NEAR(acc_scores[0], 0.416206, 0.000001);
    ASSERT_NEAR(acc_scores[10], 0.355906, 0.000001);
    ASSERT_NEAR(acc_scores[87], 0.420465, 0.000001);
    ASSERT_NEAR(acc_scores[121], 0.38865, 0.000001);
    ASSERT_NEAR(acc_scores[178], 0.4, 0.000001);
    ASSERT_NEAR(acc_scores[254], 0.397188, 0.000001);
    ASSERT_NEAR(acc_scores[307], 0.398238, 0.000001);
    ASSERT_NEAR(acc_scores[398], 0.37604, 0.000001);
    ASSERT_NEAR(acc_scores[406], 0.360734, 0.000001);
    ASSERT_NEAR(acc_scores[446], 0.396491, 0.000001);
}

TEST_F(CentralityGTest, testApproxClosenessCentralityOnToyGraph) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    ApproxCloseness acc(G, 6, 0.1, false);
    acc.run();
    std::vector<double> cc = acc.scores();

    double maximum = acc.maximum();

    const double tol = 0.2;
    EXPECT_NEAR(0.1, cc[0], tol);
    EXPECT_NEAR(0.1, cc[1], tol);
    EXPECT_NEAR(0.166667, cc[2], tol);
    EXPECT_NEAR(0.125, cc[3], tol);
    EXPECT_NEAR(0.125, cc[4], tol);
    EXPECT_NEAR(0.1, cc[5], tol);
    EXPECT_NEAR(0.2, maximum, tol);

    ApproxCloseness acc2(G, 4, 0.1, true);
    acc2.run();
    std::vector<double> cc2 = acc2.scores();

    double maximum2 = acc2.maximum();

    EXPECT_NEAR(0.5, cc2[0], tol);
    EXPECT_NEAR(0.5, cc2[1], tol);
    EXPECT_NEAR(0.833335, cc2[2], tol);
    EXPECT_NEAR(0.625, cc2[3], tol);
    EXPECT_NEAR(0.625, cc2[4], tol);
    EXPECT_NEAR(0.5, cc2[5], tol);
    EXPECT_NEAR(0.2, maximum2, tol);
}

TEST_F(CentralityGTest, testApproxClosenessInvalidParameters) {
    // Zero samples were only guarded by an assert; in release builds the score
    // normalization divides by zero.
    Graph G(6, false, false);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    EXPECT_THAT([&]() -> void { ApproxCloseness(G, 0, 0.1, false); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("at least one sample is required")));
    EXPECT_THAT([&]() -> void { ApproxCloseness(G, 6, -1.0, false); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("epsilon must not be negative")));
}

TEST_F(CentralityGTest, testEstimateBetweennessInvalidSampleCount) {
    // Zero samples made the normalization divide by zero, yielding NaN scores.
    Graph G(6, false, false);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    EXPECT_THAT([&]() -> void { EstimateBetweenness(G, 0); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("at least one sample is required")));
}

TEST_F(CentralityGTest, testApproxClosenessCentralityOnDirectedToyGraph) {
    /* Graph:
     0 -> 3
     ^   /
      \ /
       2    5
      /  \ /
     1    4
    */
    Graph G(6, false, true);

    G.addEdge(0, 3);
    G.addEdge(2, 0);
    G.addEdge(1, 2);
    G.addEdge(2, 1);
    G.addEdge(3, 2);
    G.addEdge(2, 3);
    G.addEdge(4, 2);
    G.addEdge(2, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 4);

    ApproxCloseness acc(G, 6, 0.1, true);
    acc.run();
    std::vector<double> cc = acc.scores();
    double tol = 0.01;

    EXPECT_NEAR(acc.maximum(), 0.2, tol);
    EXPECT_NEAR(cc[0], 0.38, tol);
    EXPECT_NEAR(cc[1], 0.50, tol);
    EXPECT_NEAR(cc[2], 0.83, tol);
    EXPECT_NEAR(cc[3], 0.50, tol);
    EXPECT_NEAR(cc[4], 0.62, tol);
    EXPECT_NEAR(cc[5], 0.41, tol);
}

TEST_F(CentralityGTest, testApproxClosenessSingleNodeAndEmptyGraph) {
    for (bool directed : {false, true}) {
        for (bool normalized : {false, true}) {
            Graph G(1, false, directed);
            ApproxCloseness acc(G, 1, 0.1, normalized);
            acc.run();

            EXPECT_DOUBLE_EQ(acc.score(0), 0.0);
            EXPECT_DOUBLE_EQ(acc.maximum(), 0.0);
            if (!directed) {
                EXPECT_DOUBLE_EQ(acc.getSquareErrorEstimates()[0], 0.0);
            }
        }
    }

    Graph emptyGraph(0, false, false);
    ApproxCloseness emptyAcc(emptyGraph, 1, 0.1, false);
    emptyAcc.run();
    EXPECT_THAT(emptyAcc.scores(), testing::IsEmpty());
    EXPECT_DOUBLE_EQ(emptyAcc.maximum(), 0.0);

    Graph deletedGraph(2, false, false);
    deletedGraph.removeNode(1);
    for (bool normalized : {false, true}) {
        ApproxCloseness acc(deletedGraph, 1, 0.1, normalized);
        acc.run();
        EXPECT_DOUBLE_EQ(acc.score(0), 0.0);
        EXPECT_DOUBLE_EQ(acc.maximum(), 0.0);
    }
}

TEST_F(CentralityGTest, testApproxClosenessIsolatedNodes) {
    for (bool weighted : {false, true}) {
        Graph G(3, weighted, false);
        if (weighted) {
            G.addEdge(0, 1, 2.0);
        } else {
            G.addEdge(0, 1);
        }
        const double edgeWeight = weighted ? 2.0 : 1.0;

        for (bool normalized : {false, true}) {
            ApproxCloseness allSampled(G, 3, 0.1, normalized);
            allSampled.run();

            EXPECT_DOUBLE_EQ(allSampled.maximum(), 0.5);
            EXPECT_DOUBLE_EQ(allSampled.score(2), 0.0);
            const double expectedConnected = (normalized ? 2.0 : 1.0) / edgeWeight;
            EXPECT_DOUBLE_EQ(allSampled.score(0), expectedConnected);
            EXPECT_DOUBLE_EQ(allSampled.score(1), expectedConnected);
        }

        Graph twoIsolated(2, weighted, false);
        for (bool normalized : {false, true}) {
            ApproxCloseness partial(twoIsolated, 1, 0.1, normalized);
            partial.run();
            EXPECT_THAT(partial.scores(), testing::Each(0.0));
            EXPECT_THAT(partial.getSquareErrorEstimates(), testing::Each(0.0));
        }
    }
}

TEST_F(CentralityGTest, testBetweennessMaximum) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    Graph G(6);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);
    G.indexEdges();

    Betweenness bet(G, false, false);
    bet.run();
    EXPECT_EQ(bet.maximum(), 10);
    EXPECT_NEAR(bet.centralization(), 1.79, 0.01);
}

TEST_F(CentralityGTest, testBetweennessMaximumNormalized) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    Graph G(6);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);
    G.indexEdges();

    Betweenness betNormalized(G, true, true);
    betNormalized.run();
    EXPECT_EQ(betNormalized.maximum(), 1);
    EXPECT_NEAR(betNormalized.centralization(), 0.69, 0.01);
}

TEST_F(CentralityGTest, testLocalPartitionCoverage) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    Graph G(6);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    ClusteringGenerator clustGen;
    Partition P = clustGen.makeContinuousBalancedClustering(G, 3);

    LocalPartitionCoverage LPC(G, P);
    LPC.run();
    EXPECT_EQ(LPC.maximum(), 1);
    EXPECT_NEAR(LPC.centralization(), 0.29, 0.01);
}

TEST_F(CentralityGTest, testSfigality) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    Graph G(6);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    Sfigality sf(G);
    sf.run();
    auto res = sf.scores();
    vector<double> expectedRes = {1, 1, 0, 0.5, 0.5, 0};
    for (index i = 0; i < res.size(); ++i)
        EXPECT_EQ(res[i], expectedRes[i]);
    EXPECT_EQ(sf.maximum(), 1);
}

TEST_F(CentralityGTest, testEdgeBetweennessCentrality) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);
    G.indexEdges();

    Betweenness centrality(G, false, true);
    centrality.run();
    std::vector<double> bc = centrality.edgeScores();

    const double tol = 1e-3;
    EXPECT_NEAR(10.0, bc[0], tol);
    EXPECT_NEAR(10.0, bc[1], tol);
    EXPECT_NEAR(10.0, bc[2], tol);
    EXPECT_NEAR(10.0, bc[3], tol);
    EXPECT_NEAR(6.0, bc[4], tol);
    EXPECT_NEAR(6.0, bc[5], tol);
}

TEST_F(CentralityGTest, debugEdgeBetweennessCentrality) {
    auto path = "input/PGPgiantcompo.graph";
    METISGraphReader reader;
    Graph G = reader.read(path);
    G.indexEdges();

    Betweenness centrality(G, false, true);
    centrality.run();
    std::vector<double> bc = centrality.edgeScores();
}

TEST_P(CentralityGTest, testClosenessCentrality) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n, isWeighted(), isDirected());

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    if (isDirected()) {
        G.addEdge(4, 1);
        G.addEdge(3, 0);
        G.addEdge(5, 2);
    }

    if (isWeighted()) {
        Aux::Random::setSeed(42, false);
        GraphTools::randomizeWeights(G);
    }

    auto computeCloseness = [&](node u, ClosenessVariant variant, bool normalized) {
        Dijkstra dij(G, u, false);
        dij.run();
        auto dists = dij.getDistances();

        double sumDist = 0.;
        double reached = 0.;

        G.forNodes([&](node v) {
            if (variant == ClosenessVariant::STANDARD) {
                sumDist += dists[v];
            } else if (dists[v] != std::numeric_limits<double>::max()) {
                ++reached;
                sumDist += dists[v];
            }
        });

        double score = sumDist;
        if (score) {
            score = (variant == ClosenessVariant::STANDARD)
                        ? 1.0 / score
                        : (reached - 1.0) / sumDist / (G.numberOfNodes() - 1.0);
        }

        if (normalized) {
            score *= (variant == ClosenessVariant::STANDARD ? G.numberOfNodes() : reached) - 1.0;
        }

        return score;
    };

    for (auto variant : {ClosenessVariant::STANDARD, ClosenessVariant::GENERALIZED}) {
        for (auto normalized : {true, false}) {
            Closeness centrality(G, normalized, variant);
            centrality.run();
            const auto bc = centrality.scores();

            G.forNodes(
                [&](node u) { EXPECT_DOUBLE_EQ(bc[u], computeCloseness(u, variant, normalized)); });
        }
    }
}

TEST_F(CentralityGTest, testHarmonicClosenessSingleton) {
    for (bool normalized : {false, true}) {
        for (bool directed : {false, true}) {
            Graph G(1, false, directed);
            HarmonicCloseness centrality(G, normalized);
            centrality.run();
            EXPECT_DOUBLE_EQ(centrality.score(0), 0.);
            EXPECT_DOUBLE_EQ(centrality.maximum(), 0.);
        }
        Graph empty(0);
        HarmonicCloseness centrality(empty, normalized);
        centrality.run();
        EXPECT_THAT(centrality.scores(), testing::IsEmpty());
        EXPECT_DOUBLE_EQ(centrality.maximum(), 0.);
    }
}

TEST_F(CentralityGTest, testHarmonicClosenessMaximum) {
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);

    for (bool normalized : {false, true}) {
        HarmonicCloseness centrality(G, normalized);
        centrality.run();
        EXPECT_DOUBLE_EQ(centrality.maximum(), normalized ? 1. : 3.);
        // Raw scores are [11/6, 5/2, 5/2, 11/6]. Scaling every score
        // and its theoretical maximum leaves centralization at 2/5.
        EXPECT_NEAR(centrality.centralization(), 2. / 5., 1e-12);
    }
}

TEST_F(CentralityGTest, testHarmonicClosenessCentrality) {
    /* Graph:
     0    3
      \  / \
       2    5
      /  \ /
     1    4
    */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    HarmonicCloseness centrality(G, false);
    centrality.run();
    std::vector<double> hc = centrality.scores();

    double maximum = centrality.maximum();

    const double tol = 1e-3;
    EXPECT_NEAR(2.833, hc[0], tol);
    EXPECT_NEAR(2.833, hc[1], tol);
    EXPECT_NEAR(4.5, hc[2], tol);
    EXPECT_NEAR(3.5, hc[3], tol);
    EXPECT_NEAR(3.5, hc[4], tol);
    EXPECT_NEAR(3.1667, hc[5], tol);
    EXPECT_NEAR(5., maximum, tol);
}

TEST_F(CentralityGTest, runKPathCentrality) {
    METISGraphReader reader;
    Graph G = reader.read("input/lesmis.graph");

    KPathCentrality centrality(G);
    centrality.run();
}

TEST_F(CentralityGTest, testKPathCentralityRejectsNonPositiveWeights) {
    for (const double weight : {0.0, -1.0, std::nan("")}) {
        Graph G(3, true);
        G.addEdge(0, 1, 1.0);
        G.addEdge(1, 2, weight);
        EXPECT_THAT(
            [&]() -> void { KPathCentrality centrality(G); },
            ThrowsMessage<std::invalid_argument>(HasSubstr("edge weights must be positive")));
    }
}

TEST_F(CentralityGTest, testKPathCentralityWithInfiniteEdgeWeight) {
    Graph G(4, true);
    G.addEdge(0, 1, std::numeric_limits<double>::infinity());
    G.addEdge(0, 2, 1.0);
    G.addEdge(0, 3, 1.0);

    Aux::Random::setSeed(42, true);
    KPathCentrality centrality(G, -0.5, 1);
    centrality.run();

    EXPECT_DOUBLE_EQ(centrality.score(1), 0.0);
    EXPECT_GT(centrality.score(2) + centrality.score(3), 0.0);
}

TEST_F(CentralityGTest, testCoreDecompositionCoverOfEmptyGraph) {
    const Graph G;
    CoreDecomposition coreDec(G);
    coreDec.run();
    EXPECT_EQ(coreDec.getCover().numberOfSubsets(), 0);
}

TEST_F(CentralityGTest, testCoreDecompositionSimple) {
    count n = 3;
    Graph G(n);
    G.addEdge(0, 1);

    CoreDecomposition coreDec(G);
    coreDec.run();
    std::vector<double> coreness = coreDec.scores();

    EXPECT_EQ(1u, coreness[0]) << "expected coreness";
    EXPECT_EQ(1u, coreness[1]) << "expected coreness";
    EXPECT_EQ(0u, coreness[2]) << "expected coreness";
}

TEST_F(CentralityGTest, testCoreDecomposition) {
    count n = 16;
    Graph G(n);

    // 	// create graph used in Baur et al. and network analysis lecture
    G.addEdge(2, 4);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 7);
    G.addEdge(6, 7);

    G.addEdge(6, 8);
    G.addEdge(6, 9);
    G.addEdge(6, 11);
    G.addEdge(7, 12);
    G.addEdge(8, 9);

    G.addEdge(8, 10);
    G.addEdge(8, 11);
    G.addEdge(8, 13);
    G.addEdge(9, 10);
    G.addEdge(9, 11);

    G.addEdge(9, 13);
    G.addEdge(10, 11);
    G.addEdge(10, 13);
    G.addEdge(10, 14);
    G.addEdge(11, 13);

    G.addEdge(11, 14);
    G.addEdge(12, 15);
    G.addEdge(13, 14);
    G.addEdge(14, 15);

    EXPECT_EQ(n, G.numberOfNodes()) << "should have " << n << " vertices";
    EXPECT_EQ(24u, G.numberOfEdges()) << "should have 24 edges";

    // compute core decomposition
    CoreDecomposition coreDec(G);
    coreDec.run();
    std::vector<double> coreness = coreDec.scores();
    // init cores
    // init shells
    Cover cores = coreDec.getCover();
    Partition shells = coreDec.getPartition();

    EXPECT_EQ(0u, coreness[0]) << "expected coreness";
    EXPECT_EQ(0u, coreness[1]) << "expected coreness";
    EXPECT_EQ(1u, coreness[2]) << "expected coreness";
    EXPECT_EQ(1u, coreness[3]) << "expected coreness";
    EXPECT_EQ(1u, coreness[4]) << "expected coreness";
    EXPECT_EQ(1u, coreness[5]) << "expected coreness";
    EXPECT_EQ(3u, coreness[6]) << "expected coreness";
    EXPECT_EQ(2u, coreness[7]) << "expected coreness";
    EXPECT_EQ(4u, coreness[8]) << "expected coreness";
    EXPECT_EQ(4u, coreness[9]) << "expected coreness";
    EXPECT_EQ(4u, coreness[10]) << "expected coreness";
    EXPECT_EQ(4u, coreness[11]) << "expected coreness";
    EXPECT_EQ(2u, coreness[12]) << "expected coreness";
    EXPECT_EQ(4u, coreness[13]) << "expected coreness";
    EXPECT_EQ(3u, coreness[14]) << "expected coreness";
    EXPECT_EQ(2u, coreness[15]) << "expected coreness";

    // for (index e = 0; e < n; e++) {
    // 	EXPECT_EQ(cores.contains(e), true);
    // 	EXPECT_EQ(shells.contains(e), true);
    // }
    // EXPECT_EQ(cores.get, coreness[15]) << "expected coreness";

    // test throw runtime error for self-loop in graph
    Graph H(2);
    H.addEdge(0, 1);
    H.addEdge(1, 1);
    EXPECT_ANY_THROW(CoreDecomposition CoreDec(H));
}

TEST_F(CentralityGTest, benchCoreDecompositionLocal) {
    METISGraphReader reader;
    std::vector<std::string> filenames = {"caidaRouterLevel", "wing", "astro-ph", "PGPgiantcompo"};

    for (auto f : filenames) {
        std::string filename("input/" + f + ".graph");
        DEBUG("about to read file ", filename);
        Graph G = reader.read(filename);
        G.removeSelfLoops();
        CoreDecomposition coreDec(G, false);
        Aux::Timer timer;
        timer.start();
        coreDec.run();
        timer.stop();
        INFO("Time for ParK of ", filename, ": ", timer.elapsedTag());

        CoreDecomposition coreDec2(G, false, true);
        timer.start();
        coreDec2.run();
        timer.stop();
        INFO("Time for bucket queue based k-core decomposition of ", filename, ": ",
             timer.elapsedTag());

        G.forNodes([&](node u) { EXPECT_EQ(coreDec.score(u), coreDec2.score(u)); });
    }
}

TEST_F(CentralityGTest, testCoreDecompositionDirected) {
    count n = 16;
    Graph G(n, false, true);

    // 	// create graph used in Baur et al. and network analysis lecture
    G.addEdge(2, 4);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 7);
    G.addEdge(6, 7);

    G.addEdge(6, 8);
    G.addEdge(6, 9);
    G.addEdge(6, 11);
    G.addEdge(7, 12);
    G.addEdge(8, 9);

    G.addEdge(8, 10);
    G.addEdge(8, 11);
    G.addEdge(8, 13);
    G.addEdge(9, 10);
    G.addEdge(9, 11);

    G.addEdge(9, 13);
    G.addEdge(10, 11);
    G.addEdge(10, 13);
    G.addEdge(10, 14);
    G.addEdge(11, 13);

    G.addEdge(11, 14);
    G.addEdge(12, 15);
    G.addEdge(13, 14);
    G.addEdge(14, 15);

    EXPECT_EQ(n, G.numberOfNodes()) << "should have " << n << " vertices";
    EXPECT_EQ(24u, G.numberOfEdges()) << "should have 24 edges";

    // compute core decomposition
    CoreDecomposition coreDec(G);
    coreDec.run();
    std::vector<double> coreness = coreDec.scores();

    EXPECT_EQ(0u, coreness[0]) << "expected coreness";
    EXPECT_EQ(0u, coreness[1]) << "expected coreness";
    EXPECT_EQ(1u, coreness[2]) << "expected coreness";
    EXPECT_EQ(1u, coreness[3]) << "expected coreness";
    EXPECT_EQ(1u, coreness[4]) << "expected coreness";
    EXPECT_EQ(1u, coreness[5]) << "expected coreness";
    EXPECT_EQ(3u, coreness[6]) << "expected coreness";
    EXPECT_EQ(2u, coreness[7]) << "expected coreness";
    EXPECT_EQ(4u, coreness[8]) << "expected coreness";
    EXPECT_EQ(4u, coreness[9]) << "expected coreness";
    EXPECT_EQ(4u, coreness[10]) << "expected coreness";
    EXPECT_EQ(4u, coreness[11]) << "expected coreness";
    EXPECT_EQ(2u, coreness[12]) << "expected coreness";
    EXPECT_EQ(4u, coreness[13]) << "expected coreness";
    EXPECT_EQ(3u, coreness[14]) << "expected coreness";
    EXPECT_EQ(2u, coreness[15]) << "expected coreness";
}

TEST_F(CentralityGTest, testCoreDecompositionDirectedDegreeAboveNumberOfNodes) {
    // Each node has degree 2(n - 1) in the complete graph, except for the removed node.
    constexpr count n = 40;
    Graph G(n, false, true);
    G.forNodes([&](node u) {
        G.forNodes([&](node v) {
            if (u != v)
                G.addEdge(u, v);
        });
    });
    G.removeNode(0);

    CoreDecomposition coreDec(G);
    coreDec.run();
    std::vector<double> expected(n, 2.0 * (n - 2));
    expected[0] = 0;
    EXPECT_THAT(coreDec.scores(), ElementsAreArray(expected));
    EXPECT_EQ(coreDec.maxCoreNumber(), 2 * (n - 2));
}

TEST_F(CentralityGTest, testCoreDecompositionParallelEdgesWithBucketQueues) {
    // The parallel edges give nodes 0 and 1 a degree above the number of nodes.
    constexpr count parallelEdges = 3;
    Graph G(3);
    for (count i = 0; i < parallelEdges; ++i)
        G.addEdge(0, 1);
    G.addEdge(1, 2);

    CoreDecomposition coreDec(G, false, /*enforceBucketQueueAlgorithm=*/true);
    coreDec.run();
    EXPECT_THAT(coreDec.scores(), ElementsAre(parallelEdges, parallelEdges, 1));
}

TEST_F(CentralityGTest, testCoreDecompositionPartitionSkipsDeletedNodes) {
    // Triangle 1-2-3 (core 2), isolated node 4 (core 0), deleted node 0.
    Graph G(5);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(1, 3);
    G.removeNode(0);

    CoreDecomposition coreDec(G);
    coreDec.run();
    const Partition shells = coreDec.getPartition();

    EXPECT_THAT(shells.getVector(), ElementsAre(none, index{2}, index{2}, index{2}, index{0}));
    EXPECT_THAT(shells.subsetSizeMap(),
                ElementsAre(Pair(index{0}, count{1}), Pair(index{2}, count{3})));
}

TEST_F(CentralityGTest, testLocalClusteringCoefficientUndirected) {
    count n = 16;
    Graph G(n, false, false);

    // 	// create graph used in Baur et al. and network analysis lecture
    G.addEdge(2, 4);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 7);
    G.addEdge(6, 7);

    G.addEdge(6, 8);
    G.addEdge(6, 9);
    G.addEdge(6, 11);
    G.addEdge(7, 12);
    G.addEdge(8, 9);

    G.addEdge(8, 10);
    G.addEdge(8, 11);
    G.addEdge(8, 13);
    G.addEdge(9, 10);
    G.addEdge(9, 11);

    G.addEdge(9, 13);
    G.addEdge(10, 11);
    G.addEdge(10, 13);
    G.addEdge(10, 14);
    G.addEdge(11, 13);

    G.addEdge(11, 14);
    G.addEdge(12, 15);
    G.addEdge(13, 14);
    G.addEdge(14, 15);

    EXPECT_EQ(n, G.numberOfNodes()) << "should have " << n << " vertices";
    EXPECT_EQ(24u, G.numberOfEdges()) << "should have 24 edges";

    // compute core decomposition
    LocalClusteringCoefficient lcc(G);
    lcc.run();
    std::vector<double> lccScores = lcc.scores();
    std::vector<double> reference = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                     0.5, 0.0, 0.8, 0.8, 0.8, 0.6666666666666666,
                                     0.0, 0.8, 0.5, 0.0};

    EXPECT_EQ(reference, lccScores);

    LocalClusteringCoefficient lccTurbo(G, true);
    lccTurbo.run();
    EXPECT_EQ(reference, lccTurbo.scores());

    // test throw runtime error for self-loop in graph
    Graph H(2);
    H.addEdge(0, 1);
    H.addEdge(1, 1);
    EXPECT_ANY_THROW(LocalClusteringCoefficient lcc(H));
}

TEST_F(CentralityGTest, testLocalClusteringCoefficientUndirected2) {
    Graph G(6, false, false);
    G.addEdge(1, 0);
    G.addEdge(2, 0);
    G.addEdge(2, 1);
    G.addEdge(3, 2);
    G.addEdge(3, 0);
    G.addEdge(3, 1);
    G.addEdge(4, 2);
    G.addEdge(4, 0);
    G.addEdge(5, 3);
    G.addEdge(5, 4);
    G.addEdge(5, 1);
    LocalClusteringCoefficient lcc(G);
    lcc.run();
    std::vector<double> lccScores = lcc.scores();
    std::vector<double> reference = {0.6666666666666666, 0.6666666666666666, 0.6666666666666666,
                                     0.6666666666666666, 0.3333333333333333, 0.3333333333333333};

    EXPECT_EQ(reference, lccScores);
}

TEST_F(CentralityGTest, testLocalSquareClusteringCoefficientUndirected) {
    Graph G(7, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 0);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(5, 6);
    G.addEdge(6, 3);
    LocalSquareClusteringCoefficient lscc(G);
    lscc.run();
    std::vector<double> lccScores = lscc.scores();
    std::vector<double> reference = {0.3333333333333333, 1.0, 0.3333333333333333, 0.2,
                                     0.3333333333333333, 1.0, 0.3333333333333333};

    EXPECT_EQ(reference, lccScores);
}

TEST_F(CentralityGTest, testLocalSquareClusteringCoefficientAdjacentNeighbors) {
    // The square 0-1-2-3 with the chord {0, 2}
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 0);
    G.addEdge(0, 2);
    LocalSquareClusteringCoefficient lscc(G);
    lscc.run();
    EXPECT_THAT(lscc.scores(), testing::ElementsAre(1.0 / 3.0, 1.0, 1.0 / 3.0, 1.0));
}

TEST_F(CentralityGTest, testSimplePermanence) {
    Graph G(15, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    G.addEdge(2, 3);
    node v = 4;
    node u = 5;
    G.addEdge(v, 0);
    G.addEdge(v, 1);
    G.addEdge(v, 2);
    G.addEdge(u, 3);
    G.addEdge(u, 2);
    G.addEdge(u, 0);
    G.addEdge(6, 7);
    G.addEdge(7, 8);
    G.addEdge(u, 6);
    G.addEdge(u, 7);
    G.addEdge(u, 8);
    G.addEdge(v, 6);
    G.addEdge(v, 7);
    G.addEdge(9, 10);
    G.addEdge(10, 11);
    G.addEdge(u, 9);
    G.addEdge(v, 10);
    G.addEdge(v, 11);
    G.addEdge(12, 13);
    G.addEdge(13, 14);
    G.addEdge(12, 14);
    G.addEdge(v, 12);
    G.addEdge(v, 14);

    Partition P(G.upperNodeIdBound());
    P.setUpperBound(4);
    P[0] = 0;
    P[1] = 0;
    P[2] = 0;
    P[3] = 0;
    P[v] = 0;
    P[u] = 0;
    P[6] = 1;
    P[7] = 1;
    P[8] = 1;
    P[9] = 2;
    P[10] = 2;
    P[11] = 2;
    P[12] = 3;
    P[13] = 3;
    P[14] = 3;

    ASSERT_EQ(9u, G.degree(v));
    ASSERT_EQ(7u, G.degree(u));

    PermanenceCentrality perm(G, P);
    perm.run();
    EXPECT_DOUBLE_EQ(2.0 / 3.0, perm.getIntraClustering(u));
    EXPECT_DOUBLE_EQ(1, perm.getIntraClustering(v));

    EXPECT_NEAR(-0.19048, perm.getPermanence(u), 0.0005);
    EXPECT_NEAR(0.167, perm.getPermanence(v), 0.0005);
}

TEST_F(CentralityGTest, testLaplacianCentrality) {
    // The graph structure and reference values for the scores are taken from
    // Qi et al., Laplacian centrality: A new centrality measure for weighted
    // networks.
    //
    // See
    // https://math.wvu.edu/~cqzhang/Publication-files/my-paper/INS-2012-Laplacian-W.pdf.
    Graph G(6, true);

    G.addEdge(0, 1, 4);
    G.addEdge(0, 2, 2);
    G.addEdge(1, 2, 1);
    G.addEdge(1, 3, 2);
    G.addEdge(1, 4, 2);
    G.addEdge(4, 5, 1);

    LaplacianCentrality lc(G);
    lc.run();
    std::vector<double> scores = lc.scores();

    EXPECT_EQ(140, scores[0]);
    EXPECT_EQ(180, scores[1]);
    EXPECT_EQ(56, scores[2]);
    EXPECT_EQ(44, scores[3]);
    EXPECT_EQ(52, scores[4]);
    EXPECT_EQ(8, scores[5]);
}

TEST_F(CentralityGTest, testLaplacianCentralityNormalized) {
    Graph G(6, true);

    G.addEdge(0, 1, 4);
    G.addEdge(0, 2, 2);
    G.addEdge(1, 2, 1);
    G.addEdge(1, 3, 2);
    G.addEdge(1, 4, 2);
    G.addEdge(4, 5, 1);

    LaplacianCentrality lc(G, true);
    lc.run();
    std::vector<double> scores = lc.scores();

    EXPECT_EQ(0.70, scores[0]);
    EXPECT_EQ(0.90, scores[1]);
    EXPECT_EQ(0.28, scores[2]);
    EXPECT_EQ(0.22, scores[3]);
    EXPECT_EQ(0.26, scores[4]);
    EXPECT_EQ(0.04, scores[5]);
}

TEST_F(CentralityGTest, testLaplacianCentralityEmptyGraph) {
    Graph G(0);

    for (bool normalized : {false, true}) {
        LaplacianCentrality lc(G, normalized);
        lc.run();
        EXPECT_THAT(lc.scores(), testing::IsEmpty());
    }
}

TEST_F(CentralityGTest, testLaplacianCentralityWithoutEdges) {
    Graph G(3, true, true);

    LaplacianCentrality lc(G, true);
    lc.run();

    EXPECT_THAT(lc.scores(), testing::ElementsAre(0.0, 0.0, 0.0));
}

TEST_F(CentralityGTest, testLaplacianCentralityIsolatedNode) {
    // Node 2 is isolated and node 3 has been deleted: both have zero energy, so
    // normalizing must not produce nan.
    Graph G(4, true);
    G.addEdge(0, 1, 2.0);
    G.removeNode(3);

    LaplacianCentrality unnormalized(G, false);
    unnormalized.run();
    EXPECT_DOUBLE_EQ(16.0, unnormalized.score(0));
    EXPECT_DOUBLE_EQ(16.0, unnormalized.score(1));
    EXPECT_DOUBLE_EQ(0.0, unnormalized.score(2));

    LaplacianCentrality normalized(G, true);
    normalized.run();
    EXPECT_DOUBLE_EQ(1.0, normalized.score(0));
    EXPECT_DOUBLE_EQ(1.0, normalized.score(1));
    EXPECT_DOUBLE_EQ(0.0, normalized.score(2));
    EXPECT_DOUBLE_EQ(0.0, normalized.score(3));
}

TEST_F(CentralityGTest, testLaplacianCentralityUnweighted) {
    Graph G(6);

    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(1, 3);
    G.addEdge(1, 4);
    G.addEdge(4, 5);

    LaplacianCentrality lc(G);
    lc.run();
    std::vector<double> scores = lc.scores();

    EXPECT_EQ(18, scores[0]);
    EXPECT_EQ(34, scores[1]);
    EXPECT_EQ(18, scores[2]);
    EXPECT_EQ(10, scores[3]);
    EXPECT_EQ(16, scores[4]);
    EXPECT_EQ(6, scores[5]);
}

TEST_F(CentralityGTest, testLaplacianCentralityFractionalWeights) {
    // The node's own weighted degree must not be truncated before being squared.
    // The weighted degrees here are 2.5, 3.75 and 1.25, and every value below is
    // exact in binary floating point.
    Graph G(3, true);

    G.addEdge(0, 1, 2.5);
    G.addEdge(1, 2, 1.25);

    LaplacianCentrality lc(G);
    lc.run();
    std::vector<double> scores = lc.scores();

    EXPECT_DOUBLE_EQ(31.25, scores[0]);
    EXPECT_DOUBLE_EQ(37.5, scores[1]);
    EXPECT_DOUBLE_EQ(12.5, scores[2]);
}

TEST_F(CentralityGTest, testLaplacianCentralityFractionalWeightsNormalized) {
    Graph G(3, true);

    G.addEdge(0, 1, 2.5);
    G.addEdge(1, 2, 1.25);

    LaplacianCentrality lc(G, true);
    lc.run();
    std::vector<double> scores = lc.scores();

    // Removing the middle vertex releases the whole Laplacian energy of this
    // path, so its normalized score is 1. Truncating the weighted degree shrank
    // the denominator and pushed the score above 1.
    EXPECT_NEAR(31.25 / 37.5, scores[0], 1e-12);
    EXPECT_NEAR(1.0, scores[1], 1e-12);
    EXPECT_NEAR(12.5 / 37.5, scores[2], 1e-12);
}

TEST_P(CentralityGTest, testGroupDegree) {
    Aux::Random::setSeed(42, false);
    constexpr count nodes = 12;
    constexpr count k = 5;
    auto g = ErdosRenyiGenerator(nodes, 0.3, isDirected()).generate();

    auto computeGroupDegree = [&](const std::vector<bool> &curGroup, const Graph &g) {
        count result = 0;
        g.forNodes([&](node u) {
            if (!curGroup[u]) {
                bool neighborInGroup = false;
                g.forInNeighborsOf(u, [&](node v) {
                    if (!neighborInGroup && curGroup[v]) {
                        neighborInGroup = true;
                        ++result;
                    }
                });
            }
        });

        return result;
    };

    GroupDegree gd(g, k, false);
    gd.run();
    auto scoreNoGroup = gd.getScore();

    GroupDegree gdIncludeGroup(g, k, true);
    gdIncludeGroup.run();
    auto scorePlusGroup = gdIncludeGroup.getScore();

    std::vector<bool> reference(nodes, false);
    for (count i = nodes - k; i < nodes; ++i) {
        reference[i] = true;
    }

    count maxScore = 0;

    do {
        count curScore = computeGroupDegree(reference, g);
        if (curScore > maxScore) {
            maxScore = curScore;
        }
    } while (std::next_permutation(reference.begin(), reference.end()));

    EXPECT_TRUE(scoreNoGroup > 0.5 * maxScore);
    EXPECT_TRUE(scorePlusGroup > (1.0 - 1.0 / std::numbers::e) * static_cast<double>(maxScore + k));
    EXPECT_EQ(scoreNoGroup, gd.scoreOfGroup(gd.groupMaxDegree()));
    EXPECT_EQ(scorePlusGroup, gdIncludeGroup.scoreOfGroup(gdIncludeGroup.groupMaxDegree()));
}

TEST_F(CentralityGTest, testGroupDegreeThrowsOnKAboveLiveNodes) {
    Graph G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.removeNode(4);
    G.removeNode(3);
    EXPECT_THAT([&]() -> void { GroupDegree(G, 4); },
                ThrowsMessage<std::runtime_error>(HasSubstr("k must be between 1 and n")));
}

TEST_F(CentralityGTest, testGroupBetweennessScore) {
    /** 0           5
     *  | \       / |
     *  1 - 3 - 4 - 6
     *  | /       \ |
     *  2           7
     */
    Graph G(8, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(0, 3);
    G.addEdge(1, 3);
    G.addEdge(2, 3);

    G.addEdge(3, 4);

    G.addEdge(4, 5);
    G.addEdge(4, 6);
    G.addEdge(4, 7);
    G.addEdge(5, 6);
    G.addEdge(6, 7);

    BFS bfs(G, 0, true, false);
    // Naively computes the group betweenness of a group of nodes S
    auto naiveGB = [&](const std::vector<node> &S) -> double {
        double score = 0;
        count n = G.upperNodeIdBound();
        std::vector<bool> inGroup(n);
        for (node u : S)
            inGroup[u] = true;
        for (node source = 0; source < n; ++source) {
            bfs.setSource(source);
            bfs.run();
            for (node target = 0; target < n; ++target) {
                if (target == source)
                    continue;

                auto paths = bfs.getPaths(target);
                if (paths.empty())
                    continue;
                double curScore = 0;
                for (auto &path : paths) {
                    for (node u : path) {
                        if (u != source && u != target && inGroup[u]) {
                            curScore += 1;
                            break;
                        }
                    }
                }

                score += curScore / static_cast<double>(paths.size());
            }
        }

        return score;
    };

    ApproxGroupBetweenness gb(G, 2, 0.1);
    count z = G.numberOfNodes();
    for (count k = 1; k <= z; ++k) {
        std::vector<bool> inGroup(z);
        for (index i = 0; i < k; ++i)
            inGroup[z - i - 1] = true;
        do {
            std::vector<node> group;
            group.reserve(k);
            for (node u = 0; u < z; ++u) {
                if (inGroup[u]) {
                    group.push_back(u);
                    if (group.size() == k)
                        break;
                }
            }
            double computedScore = gb.scoreOfGroup(group);
            double naiveScore = naiveGB(group);
            EXPECT_NEAR(computedScore, naiveScore, 1e-6);
        } while (std::next_permutation(inGroup.begin(), inGroup.end()));
    }
}

TEST_F(CentralityGTest, runTestApproxGroupBetweennessSmallGraph) {

    Aux::Random::setSeed(42, false);

    count n = 8;
    Graph g(n, false, false);

    g.addEdge(0, 2);
    g.addEdge(1, 2);
    g.addEdge(2, 3);
    g.addEdge(2, 4);
    g.addEdge(3, 5);
    g.addEdge(4, 5);
    g.addEdge(5, 6);
    g.addEdge(5, 7);
    g.addEdge(0, 5);

    count k = 2;
    double eps = 0.1;
    ApproxGroupBetweenness gb(g, k, eps);
    gb.run();

    double maxScore = 0;
    std::vector<bool> inGroup(n);
    for (index i = 0; i < k; ++i)
        inGroup[n - i - 1] = true;
    do {
        std::vector<node> group;
        group.reserve(k);
        for (node u = 0; u < n; ++u) {
            if (inGroup[u]) {
                group.push_back(u);
                if (group.size() == k)
                    break;
            }
        }

        maxScore = std::max(maxScore, gb.scoreOfGroup(group));
    } while (std::next_permutation(inGroup.begin(), inGroup.end()));

    EXPECT_TRUE(gb.scoreOfGroup(gb.groupMaxBetweenness()) >= maxScore * eps);
}

TEST_F(CentralityGTest, testGroupClosenessInvalidGroupSize) {
    for (count h : {0, 1}) {
        for (count n : {0, 1, 2}) {
            Graph g(n);
            EXPECT_THROW(GroupCloseness(g, 0, h), std::invalid_argument);
            EXPECT_THROW(GroupCloseness(g, n + 1, h), std::invalid_argument);
        }

        Graph g(3);
        g.removeNode(1);
        EXPECT_THROW(GroupCloseness(g, 3, h), std::invalid_argument);

        GroupCloseness gc(g, 2, h);
        g.removeNode(0);
        g.removeNode(2);
        EXPECT_THROW(gc.run(), std::invalid_argument);
    }
}

TEST_F(CentralityGTest, testGroupClosenessStartsWithHighestCloseness) {
    Graph g(4);
    g.addEdge(1, 2);
    g.addEdge(2, 3);
    g.removeNode(0);

    // One thread fixes the order in which TopCloseness looks at the nodes.
    const int maxThreads = Aux::getMaxNumberOfThreads();
    Aux::setNumberOfThreads(1);
    GroupCloseness gc(g, 1);
    gc.run();
    Aux::setNumberOfThreads(maxThreads);

    EXPECT_THAT(gc.groupMaxCloseness(), ElementsAre(2));
}

TEST_F(CentralityGTest, testGroupClosenessWithoutImprovingCandidates) {
    for (count h : {0, 1}) {
        for (count n : {1, 2, 4}) {
            Graph g(n);
            for (count k = 1; k <= n; ++k) {
                GroupCloseness gc(g, k, h);
                gc.run();
                const std::vector<node> group = gc.groupMaxCloseness();
                ASSERT_EQ(group.size(), k);
                EXPECT_EQ(std::unordered_set<node>(group.begin(), group.end()).size(), k);
                for (node u : group)
                    EXPECT_TRUE(g.hasNode(u));
            }
        }

        Graph g(5);
        g.addEdge(0, 2);
        g.addEdge(3, 4);
        g.removeNode(1);
        GroupCloseness gc(g, g.numberOfNodes(), h);
        gc.run();
        std::vector<node> group = gc.groupMaxCloseness();
        std::sort(group.begin(), group.end());
        EXPECT_EQ(group, (std::vector<node>{0, 2, 3, 4}));
    }
}

TEST_F(CentralityGTest, testGroupCloseness) {
    Aux::Random::setSeed(42, false);

    Graph g(8, false, false);

    g.addEdge(0, 2);
    g.addEdge(1, 2);
    g.addEdge(2, 3);
    g.addEdge(2, 4);
    g.addEdge(3, 5);
    g.addEdge(4, 5);
    g.addEdge(5, 6);
    g.addEdge(5, 7);
    g.addEdge(0, 5);

    count k = 3;

    GroupCloseness gc(g, k);
    gc.run();
    auto apx = gc.groupMaxCloseness();
    EXPECT_NEAR(gc.scoreOfGroup(apx), 1.0, 1e-5);
}

TEST_F(CentralityGTest, testKadabraEmptyGraph) {
    Graph G(0);
    EXPECT_THROW(KadabraBetweenness(G, 0.1, 0.1), std::invalid_argument);
}

TEST_F(CentralityGTest, testKadabraAllNodesRemoved) {
    Graph G(3);
    G.removeNode(0);
    G.removeNode(1);
    G.removeNode(2);
    ASSERT_TRUE(G.isEmpty());
    ASSERT_GT(G.upperNodeIdBound(), 0);
    EXPECT_THROW(KadabraBetweenness(G, 0.1, 0.1), std::invalid_argument);
}

/**
 * This test succeeds with the fixed random seed (42).
 * However, the Kadabra algorithm computes a correct epsilon-approximation of
 * the betweenness centrality score of all the nodes of the graph with high
 * probability. Thus, it is possible that, for a different random seed, this
 * test fails.
 */
TEST_F(CentralityGTest, testKadabraAbsolute) {
    Aux::Random::setSeed(42, true);
    const count n = 10;
    Graph g = ErdosRenyiGenerator(n, 0.1).generate();

    const double delta = 0.1;
    const double epsilon = 0.01;
    KadabraBetweenness kadabra(g, epsilon, delta);
    kadabra.run();
    auto scores = kadabra.topkScoresList();
    auto nodes = kadabra.topkNodesList();

    Betweenness betweenness(g, true);
    betweenness.run();
    count maxErrors = (count)std::ceil(delta * (double)n);

    count errors = 0;
    for (count i = 0; i < n; ++i) {
        if (std::abs(scores[i] - betweenness.score(nodes[i])) > delta) {
            ++errors;
        }
    }

    EXPECT_TRUE(errors <= maxErrors);
}

/**
 * This test succeeds with the fixed random seed (42).
 * However, the Kadabra algorithm finds the top-k nodes with
 * highest betweenness centrality with high probability. Thus, it is possible
 * that, for a different random seed, this test fails.
 */

TEST_F(CentralityGTest, testKadabraMatchesExactBetweenness) {
    const auto expectWithinError = [](const Graph &G, double err) -> void {
        Betweenness exact(G, true);
        exact.run();
        Aux::Random::setSeed(42, true);
        KadabraBetweenness kadabra(G, err, 0.1, true);
        kadabra.run();

        // Kadabra samples among all pairs of nodes, also those with an endpoint in the given node.
        const double n = static_cast<double>(G.numberOfNodes());
        const auto scores = kadabra.scores();
        G.forNodes(
            [&](node u) -> void { EXPECT_NEAR(scores[u], (n - 2.) / n * exact.score(u), err); });
    };

    // Nodes have predecessors with very different numbers of shortest paths.
    const count side = 10;
    Graph grid(side * side);
    for (count i = 0; i < side; ++i) {
        for (count j = 0; j < side; ++j) {
            if (i + 1 < side) {
                grid.addEdge(i * side + j, (i + 1) * side + j);
            }
            if (j + 1 < side) {
                grid.addEdge(i * side + j, i * side + j + 1);
            }
        }
    }
    expectWithinError(grid, 0.01);

    // With a single shortest path per pair, only a bias of the estimator itself can cause errors.
    Graph path(9);
    for (node u = 0; u + 1 < path.numberOfNodes(); ++u) {
        path.addEdge(u, u + 1);
    }
    expectWithinError(path, 0.002);
}

TEST_F(CentralityGTest, testKadabraTopK) {
    Aux::Random::setSeed(42, true);
    const count n = 10;
    Graph g = ErdosRenyiGenerator(n, 0.1).generate();

    const double delta = 0.1;
    const double epsilon = 0.01;
    const count k = 3;
    KadabraBetweenness kadabra(g, epsilon, delta, k);
    kadabra.run();
    auto kadabraRanking = kadabra.ranking();

    Betweenness betweenness(g, true);
    betweenness.run();
    auto betwRanking = betweenness.ranking();
    bool correctRanking = true;
    for (count i = 0; i < k; ++i) {
        if (betwRanking[i].first != kadabraRanking[i].first) {
            correctRanking = false;
            int j = static_cast<int>(i) - 1;
            while (j >= 0 && betwRanking[j].second == betwRanking[i].second) {
                --j;
            }
            ++j;
            while (j < static_cast<int>(n) && betwRanking[j].second == betwRanking[i].second) {
                if (betwRanking[j].first == kadabraRanking[i].first) {
                    correctRanking = true;
                    break;
                }
                ++j;
            }
        }
    }
    EXPECT_TRUE(correctRanking);
}

TEST_F(CentralityGTest, testKadabraAbsoluteDeterministic) {
    const index seed = 42;
    Aux::Random::setSeed(seed, true);
    const count n = 300;
    Graph g = ErdosRenyiGenerator(n, 0.1).generate();

    const double delta = 0.1;
    const double epsilon = 0.01;
    Aux::Random::setSeed(seed, true);
    KadabraBetweenness kadabra(g, epsilon, delta, true);
    kadabra.run();
    auto scores = kadabra.topkScoresList();
    auto nodes = kadabra.topkNodesList();

    Aux::Random::setSeed(seed, true);
    KadabraBetweenness kadabra2(g, epsilon, delta, true);
    kadabra2.run();
    auto scores2 = kadabra2.topkScoresList();
    auto nodes2 = kadabra2.topkNodesList();

    for (count i = 0; i < n; ++i) {
        EXPECT_EQ(scores[i], scores2[i]);
    }
}

TEST_P(CentralityGTest, testDynTopHarmonicCloseness) {
    auto G1 = DorogovtsevMendesGenerator(500).generate();
    Graph G(G1, false, isDirected());

    constexpr count k = 10;

    DynTopHarmonicCloseness centrality(G, k, false);
    centrality.run();

    HarmonicCloseness reference(G, false);
    reference.run();

    auto scores = centrality.ranking();
    auto refScores = reference.ranking();

    for (count j = 0; j < k; ++j) {
        EXPECT_FLOAT_EQ(scores[j].second, refScores[j].second);
    }

    count numInsertions = 1;

    std::vector<GraphEvent> deletions;
    std::vector<GraphEvent> insertions;

    for (count i = 0; i < numInsertions; i++) {

        node u = G.upperNodeIdBound();
        node v = G.upperNodeIdBound();

        do {
            u = GraphTools::randomNode(G);
            v = GraphTools::randomNode(G);
        } while (G.hasEdge(u, v));

        GraphEvent edgeAddition(GraphEvent::EDGE_ADDITION, u, v);
        insertions.insert(insertions.begin(), edgeAddition);

        GraphEvent edgeDeletion(GraphEvent::EDGE_REMOVAL, u, v);
        deletions.push_back(edgeDeletion);

        G.addEdge(u, v);
    }

    for (auto &e : insertions) {
        G.removeEdge(e.u, e.v);
    }

    for (auto &edgeAddition : insertions) {

        node u = edgeAddition.u;
        node v = edgeAddition.v;

        G.addEdge(u, v);

        centrality.update(edgeAddition);
        reference.run();

        scores = centrality.ranking();
        refScores = reference.ranking();

        for (count j = 0; j < k; ++j) {
            EXPECT_FLOAT_EQ(scores[j].second, refScores[j].second);
        }
    }

    for (auto &edgeDeletion : deletions) {
        node u = edgeDeletion.u;
        node v = edgeDeletion.v;

        G.removeEdge(u, v);

        centrality.update(edgeDeletion);
        reference.run();

        scores = centrality.ranking();
        refScores = reference.ranking();

        for (count j = 0; j < k; ++j) {
            EXPECT_FLOAT_EQ(scores[j].second, refScores[j].second);
        }
    }

    for (auto &edgeInsertion : insertions) {
        G.addEdge(edgeInsertion.u, edgeInsertion.v);
    }

    reference.run();
    centrality.updateBatch(insertions);

    scores = centrality.ranking();
    refScores = reference.ranking();

    for (count j = 0; j < k; ++j) {
        EXPECT_FLOAT_EQ(scores[j].second, refScores[j].second);
    }
}

TEST_F(CentralityGTest, testApproxSpanningEdge) {
    Aux::Random::setSeed(42, false);

    // Testing a graph that is too small yields approximation errors; however, if the input
    // graph has > 100 nodes, running the exact algorithm takes too long.
    // Therefore, in this test we use the approximation algorithm implemented in
    // SpanningEdgeCentrality as baseline, and check that the values are within a 2-epsilon
    // approximation.
    Graph G = ErdosRenyiGenerator(300, 0.1, false).generate();
    G.indexEdges();
    constexpr double eps = 0.1;

    ApproxSpanningEdge apx(G, eps);
    apx.run();
    SpanningEdgeCentrality se(G, eps);
    se.runParallelApproximation();
    auto apxScores = apx.scores();
    auto exactScores = se.scores();

    G.forEdges([&](node /*u*/, node /*v*/, edgeweight /*w*/, edgeid eid) {
        EXPECT_NEAR(apxScores[eid], exactScores[eid], 2 * eps);
    });
}

TEST_P(CentralityGTest, testGedWalk) {
    Aux::Random::setSeed(42, true);
    constexpr count k = 3;
    constexpr double epsilon = 0.01;
    auto g = ErdosRenyiGenerator(20, 0.1, isDirected()).generate();

    for (const auto bs : {GedWalk::BoundStrategy::GEOMETRIC, GedWalk::BoundStrategy::SPECTRAL}) {
        for (const auto gs : {GedWalk::GreedyStrategy::LAZY, GedWalk::GreedyStrategy::STOCHASTIC}) {
            GedWalk gedWalk(g, k, epsilon, -1.0, bs, gs);
            gedWalk.run();

            const auto apxScore = gedWalk.getApproximateScore();
            EXPECT_GE(apxScore, 0);
            const auto apxGroup = gedWalk.groupMaxGedWalk();
            EXPECT_EQ(std::unordered_set<node>(apxGroup.begin(), apxGroup.end()).size(), k);

            double maxScore = 0.;
            std::vector<node> group;
            std::vector<node> max_group;
            std::vector<bool> reference(g.numberOfNodes(), false);
            std::fill(reference.end() - k, reference.end(), true);

            do {
                group.clear();
                for (count i = 0; i < reference.size(); ++i) {
                    if (reference[i]) {
                        group.push_back(i);
                    }
                }

                const auto curScore = gedWalk.scoreOfGroup(group.begin(), group.end(), epsilon);
                if (curScore > maxScore) {
                    maxScore = curScore;
                    max_group = group;
                }
            } while (std::next_permutation(reference.begin(), reference.end()));

            EXPECT_GE(apxScore, (1. - 1. / std::numbers::e) * maxScore - epsilon);
        }
    }
}

TEST_F(CentralityGTest, testApproxElectricalCloseness) {
    const double eps = 0.1;
    const count n = 75;
    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, true);
        auto G = HyperbolicGenerator(n, 10, 3).generate();
        G = ConnectedComponents::extractLargestConnectedComponent(G, true);
        auto new_n = G.numberOfNodes();

        // Create a biconnected component with size 2.
        G.addNodes(2);
        G.addEdge(new_n - 1, new_n);
        G.addEdge(new_n, new_n + 1);

        ApproxElectricalCloseness apx(G);
        apx.run();
        const auto diag = apx.getDiagonal();
        const auto gt = apx.computeExactDiagonal(1e-12);
        G.forNodes([&](node u) { EXPECT_NEAR(diag[u], gt[u], eps); });
        EXPECT_EQ(apx.scores().size(), G.numberOfNodes());
    }
}

TEST_F(CentralityGTest, testApproxElectricalClosenessInvalidParameters) {
    // epsilon == 0 (or kappa == 1) divides by zero in computeNumberOfUSTs() and an infinite
    // number of USTs turns run() into an endless loop.
    Graph G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);

    const auto throwsEpsilon = testing::ThrowsMessage<std::invalid_argument>(
        testing::HasSubstr("epsilon must be positive"));
    const auto throwsKappa = testing::ThrowsMessage<std::invalid_argument>(
        testing::HasSubstr("kappa must be in (0, 1)"));
    EXPECT_THAT([&]() -> void { ApproxElectricalCloseness(G, 0.0); }, throwsEpsilon);
    EXPECT_THAT([&]() -> void { ApproxElectricalCloseness(G, -0.1); }, throwsEpsilon);
    EXPECT_THAT([&]() -> void { ApproxElectricalCloseness(G, 0.1, 0.0); }, throwsKappa);
    EXPECT_THAT([&]() -> void { ApproxElectricalCloseness(G, 0.1, 1.0); }, throwsKappa);
    EXPECT_THAT([&]() -> void { ApproxElectricalCloseness(G, 0.1, 1.5); }, throwsKappa);

    // a valid configuration must still work
    ApproxElectricalCloseness apx(G, 0.5, 0.5);
    apx.run();
    EXPECT_EQ(apx.getDiagonal().size(), G.numberOfNodes());
}

TEST_F(CentralityGTest, testGroupClosenessDirected) {
    // directed graphs are not supported
    Graph G(10, false, true);
    std::array<node, 1> group = {{0}};
    EXPECT_THROW(GroupClosenessGrowShrink(G, group.begin(), group.end()), std::runtime_error);
}

TEST_F(CentralityGTest, testGroupClosenessEmptyGroups) {
    // Empty input groups are not supported
    Graph G(10);
    std::vector<node> emptyGroup;
    EXPECT_THROW(GroupClosenessGrowShrink(G, emptyGroup.begin(), emptyGroup.end()),
                 std::runtime_error);
}

TEST_F(CentralityGTest, testGroupClosenessGrowShrinkDirectedExplicitInsertions) {
    const Graph G(10, false, true);
    const auto group = std::to_array<node>({0});
    EXPECT_THROW(GroupClosenessGrowShrink(G, group.begin(), group.end(), false, 1),
                 std::runtime_error);
}

TEST_P(CentralityGTest, testGroupClosenessGrowShrink) {
    const count k = 5;
    auto G = EdgeListReader{'\t', 0, "#", false, false}.read("input/MIT8.edgelist");
    G = ConnectedComponents::extractLargestConnectedComponent(G);

    if (isWeighted()) {
        Aux::Random::setSeed(42, false);
        GraphTools::randomizeWeights(G);
    }

    auto farnessOfGroup = [&](const Graph &G, const std::unordered_set<node> &group) -> edgeweight {
        edgeweight farness = 0;
        if (G.isWeighted()) {
            Traversal::DijkstraFrom(
                G, group.begin(), group.end(),
                [&farness](node, const edgeweight distance) { farness += distance; });
        } else {
            Traversal::BFSfrom(
                G, group.begin(), group.end(),
                [&farness](node, const edgeweight distance) { farness += distance; });
        }

        return farness;
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, true);

        std::unordered_set<node> group;

        do {
            group.insert(GraphTools::randomNode(G));
        } while (group.size() < k);

        edgeweight sumDist = farnessOfGroup(G, group);
        GroupClosenessGrowShrink gc(G, group.begin(), group.end());
        gc.run();
        auto groupMaxCC = gc.groupMaxCloseness();
        count nSwaps = gc.numberOfIterations();

        EXPECT_EQ(groupMaxCC.size(), k);

        edgeweight sumDistGroupMaxCC =
            farnessOfGroup(G, std::unordered_set<node>(groupMaxCC.begin(), groupMaxCC.end()));
        if (nSwaps > 0) {
            EXPECT_GE(sumDist, sumDistGroupMaxCC);
        } else {
            EXPECT_EQ(sumDist, sumDistGroupMaxCC);
            std::for_each(groupMaxCC.begin(), groupMaxCC.end(),
                          [&group](const node u) { EXPECT_NE(group.find(u), group.end()); });
        }
    }
}

TEST_P(CentralityGTest, testDegreeCentrality) {
    Graph g(8, false, isDirected());

    g.addEdge(0, 2);
    g.addEdge(0, 5);
    g.addEdge(1, 2);
    g.addEdge(2, 3);
    g.addEdge(2, 2);
    g.addEdge(2, 4);
    g.addEdge(3, 5);
    g.addEdge(4, 5);
    g.addEdge(5, 5);
    g.addEdge(5, 6);
    g.addEdge(5, 7);
    g.addEdge(7, 7);

    DegreeCentrality dc(g, false, true, false);
    dc.run();
    EXPECT_EQ(dc.maximum(), 8);

    if (isDirected()) {
        std::array<int, 8> expectedResults{{2, 1, 3, 1, 1, 3, 0, 1}};
        for (long unsigned int i = 0; i < expectedResults.size(); i++)
            EXPECT_EQ(expectedResults[i], dc.score(i));
    } else {
        std::array<int, 8> expectedResults{{2, 1, 5, 2, 2, 6, 1, 2}};
        for (long unsigned int i = 0; i < expectedResults.size(); i++)
            EXPECT_EQ(expectedResults[i], dc.score(i));
    }
}

TEST_P(CentralityGTest, testInDegreeCentrality) {
    Graph g(8, false, isDirected());

    g.addEdge(0, 2);
    g.addEdge(0, 5);
    g.addEdge(1, 2);
    g.addEdge(2, 3);
    g.addEdge(2, 2);
    g.addEdge(2, 4);
    g.addEdge(3, 5);
    g.addEdge(4, 5);
    g.addEdge(5, 5);
    g.addEdge(5, 6);
    g.addEdge(5, 7);
    g.addEdge(7, 7);

    DegreeCentrality dc(g, false, false, false);
    dc.run();

    if (isDirected()) {
        std::array<int, 8> expectedResults{{0, 0, 3, 1, 1, 4, 1, 2}};
        for (long unsigned int i = 0; i < expectedResults.size(); i++)
            EXPECT_EQ(expectedResults[i], dc.score(i));
    } else {
        std::array<int, 8> expectedResults{{2, 1, 5, 2, 2, 6, 1, 2}};
        for (long unsigned int i = 0; i < expectedResults.size(); i++)
            EXPECT_EQ(expectedResults[i], dc.score(i));
    }
}

TEST_P(CentralityGTest, testDegreeCentralityIgnoreSelfLoops) {
    Graph g(8, false, isDirected());

    g.addEdge(0, 2);
    g.addEdge(0, 5);
    g.addEdge(1, 2);
    g.addEdge(2, 3);
    g.addEdge(2, 2);
    g.addEdge(2, 4);
    g.addEdge(3, 5);
    g.addEdge(4, 5);
    g.addEdge(5, 5);
    g.addEdge(5, 6);
    g.addEdge(5, 7);
    g.addEdge(7, 7);

    DegreeCentrality dc(g, false, true, true);
    dc.run();

    if (isDirected()) {
        std::array<int, 8> expectedResults{{2, 1, 2, 1, 1, 2, 0, 0}};
        for (long unsigned int i = 0; i < expectedResults.size(); i++)
            EXPECT_EQ(expectedResults[i], dc.score(i));
    } else {
        std::array<int, 8> expectedResults{{2, 1, 4, 2, 2, 5, 1, 1}};
        for (long unsigned int i = 0; i < expectedResults.size(); i++)
            EXPECT_EQ(expectedResults[i], dc.score(i));
    }
}

TEST_P(CentralityGTest, testGroupClosenessLocalSwaps) {
    if (isDirected()) { // directed graphs are not supported
        Graph G(10, isWeighted(), true);
        std::array<node, 1> group = {{0}};
        EXPECT_THROW(GroupClosenessLocalSwaps(G, group.begin(), group.end()), std::runtime_error);
        return;
    }

    { // Empty input groups are not supported
        Graph G(10, isWeighted(), false);
        std::vector<node> emptyGroup;
        EXPECT_THROW(GroupClosenessLocalSwaps(G, emptyGroup.begin(), emptyGroup.end()),
                     std::runtime_error);
    }

    const count k = 5;
    auto G = EdgeListReader{'\t', 0, "#", false, false}.read("input/MIT8.edgelist");
    G = ConnectedComponents::extractLargestConnectedComponent(G);

    if (isWeighted()) {
        GraphTools::randomizeWeights(G);
    }

    auto farnessOfGroup = [&](const Graph &G, const std::unordered_set<node> &group) -> count {
        count farness = 0;
        Traversal::BFSfrom(G, group.begin(), group.end(),
                           [&farness](node, count distance) { farness += distance; });

        return farness;
    };

    for (int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, true);

        std::unordered_set<node> group;

        do {
            group.insert(GraphTools::randomNode(G));
        } while (group.size() < k);

        const count maxSwaps = 100;
        const count sumDist = farnessOfGroup(G, group);
        GroupClosenessLocalSwaps gc(G, group.begin(), group.end(), maxSwaps);
        gc.run();
        auto groupMaxCC = gc.groupMaxCloseness();
        const count nSwaps = gc.numberOfSwaps();

        EXPECT_LE(nSwaps, maxSwaps);
        EXPECT_EQ(groupMaxCC.size(), k);

        count sumDistGroupMaxCC =
            farnessOfGroup(G, std::unordered_set<node>(groupMaxCC.begin(), groupMaxCC.end()));

        if (nSwaps > 0) {
            EXPECT_GE(sumDist, sumDistGroupMaxCC);
        } else {
            EXPECT_EQ(sumDist, sumDistGroupMaxCC);
            std::for_each(groupMaxCC.begin(), groupMaxCC.end(),
                          [&group](const node u) { EXPECT_NE(group.find(u), group.end()); });
        }
    }
}

TEST_P(CentralityGTest, testGroupHarmonicCloseness) {

    const auto computeOpt = [&](const Graph &G, count k) -> double {
        std::vector<bool> inGroup(G.upperNodeIdBound());
        std::fill(inGroup.begin(), inGroup.begin() + k, true);
        double opt = -std::numeric_limits<double>::infinity();
        std::vector<node> group;
        group.reserve(k);
        do {
            group.clear();
            G.forNodes([&](node u) {
                if (inGroup[u])
                    group.push_back(u);
            });
            opt =
                std::max(opt, GroupHarmonicCloseness::scoreOfGroup(G, group.begin(), group.end()));
        } while (std::prev_permutation(inGroup.begin(), inGroup.end()));

        return opt;
    };

    const double weightUB = 10;
    for (const int seed : {1, 2, 3}) {
        Aux::Random::setSeed(seed, true);
        auto G = ErdosRenyiGenerator(20, 0.1, isDirected()).generate();
        double lambda = 1;

        if (isWeighted()) {
            double maxWeight = 0, minWeight = weightUB;
            G = GraphTools::toWeighted(G);
            G.forEdges([&](node u, node v) {
                const double curWeight = Aux::Random::real(0.001, weightUB);
                maxWeight = std::max(maxWeight, curWeight);
                minWeight = std::min(minWeight, curWeight);
                G.setWeight(u, v, curWeight);
            });
            lambda = minWeight / maxWeight;
        }

        // Guaranted approximation ratio
        double approxRatio;
        if (isDirected())
            approxRatio = lambda * (1. - 1. / (2. * std::numbers::e));
        else
            approxRatio = lambda * (1. - 1. / std::numbers::e) / 2.;

        for (const count k : {3, 4, 5}) {
            GroupHarmonicCloseness ghc(G, k);
            ghc.run();
            const auto group = ghc.groupMaxHarmonicCloseness();

            // Test group
            EXPECT_EQ(group.size(), k);
            EXPECT_EQ(std::unordered_set<node>(group.begin(), group.end()).size(), k);

            // Test quality
            const double score =
                GroupHarmonicCloseness::scoreOfGroup(G, group.begin(), group.end());
            const double opt = computeOpt(G, k);
            EXPECT_GE(opt, score);
            EXPECT_GE(score / opt, approxRatio);
        }
    }
}

TEST_P(CentralityGTest, testGroupClosenessLocalSearch) {
    { // Empty groups are not allowed
        std::vector<node> emptyVector;
        Graph G(10, isWeighted(), isDirected());
        EXPECT_THROW(GroupClosenessLocalSearch(G, emptyVector.begin(), emptyVector.end()),
                     std::runtime_error);
    }

    const auto groupCloseness = [&](const Graph &G, const std::vector<node> &group) -> edgeweight {
        edgeweight groupFarness = 0;
        Traversal::DijkstraFrom(G, group.begin(), group.end(),
                                [&groupFarness](node, edgeweight dist) { groupFarness += dist; });
        return groupFarness > 0 ? 1. / groupFarness : 0;
    };

    Aux::Random::setSeed(1, true);
    auto G = ErdosRenyiGenerator(100, 0.1, isDirected()).generate();
    if (isWeighted()) {
        GraphTools::randomizeWeights(G, std::uniform_real_distribution<edgeweight>{0, 10});
    }

    std::unordered_set<node> initGroup;
    const count k = 5;
    do {
        initGroup.insert(GraphTools::randomNode(G));
    } while (initGroup.size() < k);

    const auto initGC = groupCloseness(G, std::vector<node>{initGroup.begin(), initGroup.end()});

    GroupClosenessLocalSearch gcls(G, initGroup.begin(), initGroup.end(), !G.isDirected());
    gcls.run();

    const auto group = gcls.groupMaxCloseness();
    EXPECT_EQ(std::unordered_set<node>(group.begin(), group.end()).size(), k);
    EXPECT_GE(groupCloseness(G, group), initGC);

    GroupClosenessLocalSearch gcls2(G, group, false);
    gcls2.run();

    EXPECT_EQ(gcls2.numberOfIterations(), 0);
}

TEST_F(CentralityGTest, testForestCentrality) {
    {
        // Directed graphs are not supported
        Graph G(10, true, true);
        G.addEdge(0, 1);
        EXPECT_THROW(ForestCentrality(G, 0), std::runtime_error);

        // Non-augmented graph
        G = GraphTools::toUndirected(G);
        G = GraphTools::toUnweighted(G);
        EXPECT_THROW(ForestCentrality(G, 0), std::runtime_error);

        // Augmented but non-compact graph
        node root = GraphTools::augmentGraph(G);
        G.removeNode(5);
        EXPECT_THROW(ForestCentrality(G, root), std::runtime_error);
    }

    Aux::Random::setSeed(42, true);
    auto G = HyperbolicGenerator(200).generate();
    const node root = GraphTools::augmentGraph(G);

    const double eps = 0.05;

    ForestCentrality fc(G, root, eps);
    fc.run();
    EXPECT_GT(fc.getNumberOfSamples(), 0);
    const auto apxDiag = fc.getDiagonal();

    ApproxElectricalCloseness ele(G);
    const auto diag = ele.computeExactDiagonal();
    G.forNodes([&](node u) { EXPECT_NEAR(apxDiag[u], diag[u], eps); });

    EXPECT_EQ(fc.scores().size(), G.upperNodeIdBound());
}

TEST_F(CentralityGTest, testComplexPathsSingleNode) {
    /* Graph:
     0    3
      \  / \
       2   5 - 6
      / \ /     \
     1   4 - - - 7 */
    Graph G(8);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);
    G.addEdge(4, 7);
    G.addEdge(5, 6);
    G.addEdge(6, 7);
    Aux::Random::setSeed(42, false);

    count threshold = 2;
    ComplexPathAlgorithm CP(G, threshold, NetworKit::ComplexPathAlgorithm::singleNode, 0);
    CP.run();

    auto adopters = CP.getAdopters();
    // only the neighbour(2) of startnode(0) will adopt
    for (auto adoptee : adopters)
        EXPECT_TRUE(adoptee == 0 || adoptee == 2);

    auto resG = CP.getComplexGraph();
    EXPECT_EQ(resG.numberOfNodes(), G.numberOfNodes());
    EXPECT_EQ(resG.numberOfEdges(), 4);

    // the remaining subgraph only contains the edges that are connected to node 2, because the
    // adoption does not spread further
    resG.forEdges([&](node u, node v) { EXPECT_TRUE(u == 2 || v == 2); });
}

TEST_F(CentralityGTest, testComplexPathsAllNodes) {
    /* Graph:
     0    3
      \  / \
       2   5 - 6
      / \ /     \
     1   4 - - - 7 */
    Graph G(8);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);
    G.addEdge(4, 7);
    G.addEdge(5, 6);
    G.addEdge(6, 7);
    Aux::Random::setSeed(42, false);

    count numberOfPaths = 2;
    ComplexPathAlgorithm CP(G, numberOfPaths, NetworKit::ComplexPathAlgorithm::allNodes);
    CP.run();

    auto normalizedProbability = CP.getPLci();
    // cannot ensure same values, therefore, checking size and type of result
    EXPECT_EQ(normalizedProbability.size(), G.numberOfNodes());
    for (index i = 0; i < normalizedProbability.size(); ++i) {
        EXPECT_EQ(typeid(normalizedProbability[i]), typeid(double));
    }
}

TEST_F(CentralityGTest, testDynKatzThrowsOnZeroK) {
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    EXPECT_THAT([&]() -> void { DynKatzCentrality(G, 0); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("k must be between")));
}

TEST_F(CentralityGTest, testDynKatzThrowsOnKAboveNumberOfNodes) {
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    EXPECT_THAT([&]() -> void { DynKatzCentrality(G, 4); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("k must be between")));
}

TEST_F(CentralityGTest, testApproxGroupBetweennessRunWithDeletedFirstNode) {
    // Path 1-2-3-4-5 without node 0.
    Graph G(6);
    for (node u = 0; u < 5; ++u) {
        G.addEdge(u, u + 1);
    }
    G.removeNode(0);

    ApproxGroupBetweenness agb(G, 2, 0.1);
    agb.run();
    EXPECT_THAT(agb.groupMaxBetweenness(), testing::SizeIs(2));
}

TEST_F(CentralityGTest, testApproxGroupBetweennessScoreOfGroupWithDeletedFirstNode) {
    // Path 1-2-3-4-5 without node 0.
    Graph G(6);
    for (node u = 0; u < 5; ++u) {
        G.addEdge(u, u + 1);
    }
    G.removeNode(0);

    const ApproxGroupBetweenness agb(G, 2, 0.1);
    // The ordered pairs (s, t) with s in {1, 2} and t in {4, 5}, or vice versa.
    EXPECT_DOUBLE_EQ(agb.scoreOfGroup({3}), 8.0);
}

} /* namespace NetworKit */
