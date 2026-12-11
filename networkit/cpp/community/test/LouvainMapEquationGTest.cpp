/*
 * LouvainMapEquationGTest.cpp
 *
 * Created on: 2019-10-30
 * Author: Armin Wiebigke
 */

#include <gtest/gtest.h>

#include <networkit/community/LouvainMapEquation.hpp>
#include <networkit/generators/BarabasiAlbertGenerator.hpp>
#include <networkit/graph/GraphTools.hpp>

namespace NetworKit {

class MapEquationGTest : public testing::Test {
public:
    void SetUp() { Aux::Random::setSeed(435913, false); }
};

void addClique(Graph &graph, Partition &groundTruth, node lowestId, node highestId) {
    index subsetId = groundTruth.upperBound();
    groundTruth.setUpperBound(subsetId + 1);
    for (node i = lowestId; i <= highestId; ++i) {
        groundTruth.addToSubset(subsetId, i);
        for (node j = i + 1; j <= highestId; ++j) {
            graph.addEdge(i, j);
        }
    }
}

TEST_F(MapEquationGTest, testLocalMoveSmall) {
    Aux::Random::setSeed(2342556, false);
    Graph G(10);
    Partition groundTruth(10);
    addClique(G, groundTruth, 0, 4);
    addClique(G, groundTruth, 5, 9);
    G.addEdge(0, 9);
    G.addEdge(1, 8);
    G.addEdge(2, 7);

    LouvainMapEquation mapequation(G, false, 32, "relaxmap");
    mapequation.run();
    auto partition = mapequation.getPartition();

    EXPECT_EQ(partition.getSubsets(), groundTruth.getSubsets());
}

TEST_F(MapEquationGTest, testLocalMove) {
    Aux::Random::setSeed(2342556, false);

    count n = 300;
    BarabasiAlbertGenerator generator(50, n);
    Graph G = generator.generate();

    // Generates an std::unordered_set<node> with the sequence of consecutive integers in [start,
    // end).
    auto generateConsecutiveNodes = [](node start, node end) -> std::unordered_set<node> {
        std::vector<node> nodes(end - start);
        std::iota(nodes.begin(), nodes.end(), start);
        return {nodes.begin(), nodes.end()};
    };

    Graph G1 = GraphTools::subgraphFromNodes(G, generateConsecutiveNodes(0, 100));
    const Graph G2 = GraphTools::subgraphFromNodes(G, generateConsecutiveNodes(100, 200));
    const Graph G3 = GraphTools::subgraphFromNodes(G, generateConsecutiveNodes(200, 300));

    // generate 3 independent clusterings (=ground truth)
    Partition groundTruth(n);
    groundTruth.setUpperBound(3);
    for (node i = 0; i < n; ++i) {
        if (i < 100) {
            groundTruth.addToSubset(0, i);
        } else if (100 <= i && i < 200) {
            groundTruth.addToSubset(1, i);
        } else {
            groundTruth.addToSubset(2, i);
        }
    }

    // G1 becomes clustered version of G
    GraphTools::merge(G1, G2);
    GraphTools::merge(G1, G3);

    LouvainMapEquation algo(G1, true, 32, "synchronous");
    algo.run();
    auto partition = algo.getPartition();

    EXPECT_EQ(partition.getSubsets(), groundTruth.getSubsets());
}

TEST_F(MapEquationGTest, testLocalMoveFloatingPointStability) {
    // Weighted graph whose mixed-magnitude edge weights made the incremental sum
    // `vol` differ from `weightedDegree(u, true)` in the last few ulps, which tripped
    // the exact-equality assert in tryLocalMove (debug abort on healthy graphs).
    Graph G(36, true);
        G.addEdge(node{5}, node{34}, edgeweight{48.31633938655414});
        G.addEdge(node{17}, node{9}, edgeweight{70.51063540230379});
        G.addEdge(node{21}, node{18}, edgeweight{2555.3939690262305});
        G.addEdge(node{23}, node{17}, edgeweight{52.35137210714497});
        G.addEdge(node{30}, node{1}, edgeweight{45.696687457109974});
        G.addEdge(node{24}, node{33}, edgeweight{84.16078988631409});
        G.addEdge(node{28}, node{17}, edgeweight{14.84247618108556});
        G.addEdge(node{13}, node{31}, edgeweight{58.88979075264004});
        G.addEdge(node{9}, node{32}, edgeweight{97.37108495577398});
        G.addEdge(node{7}, node{2}, edgeweight{27.09511550290251});
        G.addEdge(node{6}, node{29}, edgeweight{2.2686780481818825});
        G.addEdge(node{28}, node{11}, edgeweight{31.448143657429075});
        G.addEdge(node{31}, node{24}, edgeweight{7337.889093092528});
        G.addEdge(node{20}, node{30}, edgeweight{32.771741491547985});
        G.addEdge(node{6}, node{12}, edgeweight{5.438909008135455});
        G.addEdge(node{5}, node{13}, edgeweight{74.68235354609526});
        G.addEdge(node{16}, node{24}, edgeweight{2.9448877180240953});
        G.addEdge(node{13}, node{25}, edgeweight{77.70332748499706});
        G.addEdge(node{18}, node{31}, edgeweight{12.02502575390008});
        G.addEdge(node{1}, node{9}, edgeweight{40.06642097972301});
        G.addEdge(node{24}, node{13}, edgeweight{15.596239689766605});

    // Smoke test for relaxmap on mixed-magnitude weights. The exact-equality assert
    // only tripped in optimized/extension builds (the two sums are computed with
    // different instruction ordering there), so this test documents the scenario
    // rather than reproducing the abort in a plain debug build.
    LouvainMapEquation mapequation(G, false, 32, "relaxmap");
    mapequation.run();
}

} // namespace NetworKit

