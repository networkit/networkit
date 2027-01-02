/*
 * CurveballGTest.cpp
 *
 *  Created on: Jul 12, 2017
 *  Author: Author: Hung Tran <htran@ae.cs.uni-frankfurt.de>
 */

#include <stdexcept>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/randomization/Curveball.hpp>

#include <networkit/Globals.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/generators/HyperbolicGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/randomization/CurveballUniformTradeGenerator.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::StrEq;
using ::testing::ThrowsMessage;

class CurveballGTest : public testing::Test {
protected:
    void checkWithGraph(Graph &, bool checkBuilder = false);
};

void CurveballGTest::checkWithGraph(Graph &G, bool checkBuilder) {
    node numNodes = G.numberOfNodes();
    const count numTrades = 5;
    const count numTradeRuns = 5;

    std::vector<count> degrees(numNodes + 1);

    // Add edge to node 0, if isolated node
    // If 0 itself is isolated, add new node and connect 0 to it
    G.forNodes([&](node u) {
        if (G.degree(u) > 0)
            degrees[u] = G.degree(u);
        else {
            if (u == 0) {
                numNodes++;
                G.addEdge(0, numNodes - 1);
                degrees[0]++;
                degrees[numNodes - 1] = 1;
            } else {
                G.addEdge(u, 0);
                degrees[0]++;
                degrees[u] = 1;
            }
        }
    });

    Curveball algo(G);
    for (count tradeRun = 0; tradeRun < numTradeRuns; tradeRun++) {
        CurveballUniformTradeGenerator gen(numTrades, numNodes);
        algo.run(gen.generate());
    }

    // check degrees
    Graph outG = algo.getGraph(false); // sequential
    outG.forNodes([&](node u) { ASSERT_EQ(degrees[u], outG.degree(u)); });

    // check builder: parallel is equal to sequential
    if (checkBuilder) {
        Graph outGpar = algo.getGraph(true);

        // check degrees
        outGpar.forNodes([&](node u) { ASSERT_EQ(degrees[u], outGpar.degree(u)); });

        // check equality of neighbours for each node
        outGpar.forNodes([&](node u) {
            std::vector<node> par_neighbors;
            par_neighbors.reserve(outGpar.degree(u));

            std::vector<node> seq_neighbors;
            seq_neighbors.reserve(outG.degree(u));

            outGpar.forNeighborsOf(u, [&](node v) { par_neighbors.push_back(v); });

            outG.forNeighborsOf(u, [&](node v) { seq_neighbors.push_back(v); });

            ASSERT_EQ(par_neighbors.size(), seq_neighbors.size());
            ASSERT_TRUE(std::equal(par_neighbors.begin(),
                                   par_neighbors.begin() + par_neighbors.size(),
                                   seq_neighbors.begin()));
        });
    }
}

TEST_F(CurveballGTest, testEmptyGraph) {
    Graph G(1);
    G.removeNode(0);
    EXPECT_THAT([&] { Curveball{G}; },
                ThrowsMessage<std::invalid_argument>(HasSubstr("at least one node")));
}

TEST_F(CurveballGTest, testEmptyTradesPreserveResult) {
    Graph G(2);
    G.addEdge(0, 1);
    Curveball algo(G);
    algo.run({{0, 1}});
    EXPECT_THAT([&] { algo.run({}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("at least one trade")));
    EXPECT_TRUE(algo.getGraph().hasEdge(0, 1));
    EXPECT_EQ(algo.getNumberOfAffectedEdges(), 2);
}

TEST_F(CurveballGTest, testCurveballRejectsSelfLoops) {
    Graph G(2);
    G.addEdge(0, 1);
    G.addEdge(1, 1);

    EXPECT_THAT([&G] { Curveball algo(G); },
                ThrowsMessage<std::invalid_argument>(
                    StrEq("Curveball does not support graphs with self-loops")));

    G.removeEdge(1, 1);
    Curveball algo(G);
    algo.run({{0, 1}});
    EXPECT_TRUE(algo.getGraph().hasEdge(0, 1));
}

TEST_F(CurveballGTest, testCurveballErdosRenyi) {
    Aux::Random::setSeed(1, false);

    node numNodes = 1000;
    ErdosRenyiGenerator generator(numNodes, 0.3);
    Graph G = generator.generate();

    this->checkWithGraph(G, false);
}

TEST_F(CurveballGTest, testCurveballHyperbolic) {
    Aux::Random::setSeed(1, false);

    node numNodes = 1000;
    HyperbolicGenerator generator(numNodes);
    Graph G = generator.generate();

    this->checkWithGraph(G, false);
}

TEST_F(CurveballGTest, testCurveballMaterialization) {
    Aux::Random::setSeed(1, false);

    node numNodes = 500;
    ErdosRenyiGenerator generator(numNodes, 0.3);
    Graph G = generator.generate();

    this->checkWithGraph(G, true);
}

} // namespace NetworKit
