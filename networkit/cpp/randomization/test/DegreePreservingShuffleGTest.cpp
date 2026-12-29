/*
 * DegreePreservingShuffleGTest.cpp
 *
 *  Created on: 26.08.2018
 *      Author:  Manuel Penschuck <networkit@manuel.jetzt>
 */

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/graph/Graph.hpp>

#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/randomization/DegreePreservingShuffle.hpp>

namespace NetworKit {

using ::testing::ElementsAreArray;
using ::testing::SizeIs;

class DegreePreservingShuffleGTest : public ::testing::Test {};

namespace CurveballDetails {

TEST_F(DegreePreservingShuffleGTest, UndirectedNoChange) {
    const index n = 10;

    Graph G(2 * n);

    // build clique between nodes [n, 2n)
    for (index i = n + 1; i < 2 * n; i++) {
        for (index j = n; j < i; j++) {
            G.addEdge(i, j);
        }
    }

    // Connect nodes i in [0; n) to i-many neighbours in the clique
    for (index i = 1; i < n; i++) {
        for (index d = 0; d < i; d++)
            G.addEdge(i, 2 * n - d - 2);
    }

    DegreePreservingShuffle dps(G);
    dps.run();

    const auto perm = dps.getPermutation();
    const auto Gperm = dps.getGraph();

    for (index i = 0; i < n - 1; i++) {
        ASSERT_EQ(G.degree(i), i);
        ASSERT_EQ(perm[i], i);
        ASSERT_EQ(Gperm.degree(i), i);
    }
}

TEST_F(DegreePreservingShuffleGTest, UndirectedErdosRenyi) {
    // we need those rather large graphs to test the parallel algo
    for (auto n : {50, 100, 500, 1000, 200000}) {
        auto G = ErdosRenyiGenerator(n, 5.0 / n).generate();

        DegreePreservingShuffle dps(G);
        dps.run();

        const auto perm = dps.getPermutation();
        const auto Gperm = dps.getGraph();

        G.forNodes([&](node u) {
            ASSERT_EQ(G.degree(u), G.degree(perm[u]));
            ASSERT_EQ(G.degree(u), Gperm.degree(u));
        });
    }
}

TEST_F(DegreePreservingShuffleGTest, DirectedErdosRenyi) {
    // we need those rather large graphs to test the parallel algo
    for (auto n : {50, 100, 500, 1000, 200000}) {
        auto G = ErdosRenyiGenerator(n, 5.0 / n, true, true).generate();

        DegreePreservingShuffle dps(G);
        dps.run();

        const auto perm = dps.getPermutation();
        const auto Gperm = dps.getGraph();

        G.forNodes([&](node u) {
            ASSERT_EQ(G.degreeIn(u), G.degreeIn(perm[u]));
            ASSERT_EQ(G.degreeIn(u), Gperm.degreeIn(u));
            ASSERT_EQ(G.degreeOut(u), G.degreeOut(perm[u]));
            ASSERT_EQ(G.degreeOut(u), Gperm.degreeOut(u));
        });
    }
}

TEST_F(DegreePreservingShuffleGTest, DeletedNodes) {
    // Graphs with deleted nodes: nodeDegrees/permutation must be sized by
    // upperNodeIdBound() (node ids range up to upperNodeIdBound() - 1), and deleted
    // nodes must never end up in a live node's permutation slot.
    Graph G(10, false, false);
    for (node u = 0; u < 9; ++u)
        G.addEdge(u, u + 1);
    G.removeNode(5);
    G.removeNode(2);
    ASSERT_EQ(G.numberOfNodes(), 8u);
    ASSERT_EQ(G.upperNodeIdBound(), 10u);

    DegreePreservingShuffle dps(G);
    dps.run();

    const auto perm = dps.getPermutation();
    ASSERT_THAT(perm, SizeIs(10));

    std::vector<bool> live(10, false);
    G.forNodes([&](node u) { live[u] = true; });
    for (node u = 0; u < 10; ++u)
        if (live[u])
            ASSERT_TRUE(live[perm[u]]);

    const auto Gperm = dps.getGraph();
    ASSERT_EQ(Gperm.numberOfNodes(), 8u);
    ASSERT_EQ(Gperm.numberOfEdges(), G.numberOfEdges());

    // the degree sequence is preserved
    std::vector<count> before, after;
    G.forNodes([&](node u) { before.push_back(G.degree(u)); });
    Gperm.forNodes([&](node u) { after.push_back(Gperm.degree(u)); });
    std::sort(before.begin(), before.end());
    std::sort(after.begin(), after.end());
    ASSERT_THAT(after, ElementsAreArray(before));
}

TEST_F(DegreePreservingShuffleGTest, DeletedNodesDirected) {
    // Directed graphs with deleted nodes exercise the (degreeIn, degreeOut)
    // path: deleted nodes receive sentinel degree pairs that sort last, so
    // the permutation maps live nodes to live nodes and preserves both
    // degrees.
    Graph G(10, false, true);
    for (node u = 0; u < 9; ++u)
        G.addEdge(u, u + 1);
    G.removeNode(5);
    G.removeNode(2);
    ASSERT_EQ(G.numberOfNodes(), 8u);

    DegreePreservingShuffle dps(G);
    dps.run();

    const auto perm = dps.getPermutation();
    ASSERT_THAT(perm, SizeIs(10));

    std::vector<bool> live(10, false);
    G.forNodes([&](node u) { live[u] = true; });
    for (node u = 0; u < 10; ++u)
        if (live[u])
            ASSERT_TRUE(live[perm[u]]);

    G.forNodes([&](node u) {
        ASSERT_EQ(G.degreeIn(u), G.degreeIn(perm[u]));
        ASSERT_EQ(G.degreeOut(u), G.degreeOut(perm[u]));
    });

    const auto Gperm = dps.getGraph();
    ASSERT_EQ(Gperm.numberOfNodes(), 8u);
    ASSERT_EQ(Gperm.numberOfEdges(), G.numberOfEdges());

    // the in- and out-degree sequences are preserved
    std::vector<count> beforeIn, afterIn, beforeOut, afterOut;
    G.forNodes([&](node u) {
        beforeIn.push_back(G.degreeIn(u));
        beforeOut.push_back(G.degreeOut(u));
    });
    Gperm.forNodes([&](node u) {
        afterIn.push_back(Gperm.degreeIn(u));
        afterOut.push_back(Gperm.degreeOut(u));
    });
    std::sort(beforeIn.begin(), beforeIn.end());
    std::sort(afterIn.begin(), afterIn.end());
    std::sort(beforeOut.begin(), beforeOut.end());
    std::sort(afterOut.begin(), afterOut.end());
    ASSERT_THAT(afterIn, ElementsAreArray(beforeIn));
    ASSERT_THAT(afterOut, ElementsAreArray(beforeOut));
}

} // namespace CurveballDetails
} // namespace NetworKit
