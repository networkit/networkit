/*
 * EdmondsKarpGTest.cpp
 *
 *  Created on: 13.06.2014
 *      Author: Michael Wegner (michael.wegner@student.kit.edu)
 */

#include <stdexcept>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/flow/EdmondsKarp.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class EdmondsKarpGTest : public testing::Test {};

TEST_F(EdmondsKarpGTest, testEdmondsKarpP1) {
    Graph G(7, false);
    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(0, 3);
    G.addEdge(1, 2);
    G.addEdge(1, 4);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 6);
    G.addEdge(5, 6);

    G.indexEdges();

    EdmondsKarp edKa(G, 0, 6);
    edKa.run();
    EXPECT_DOUBLE_EQ(2, edKa.getMaxFlow()) << "max flow is not correct";

    EXPECT_DOUBLE_EQ(1, edKa.getFlow(4, 6));
    EXPECT_DOUBLE_EQ(1, edKa.getFlow(5, 6));

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::UnorderedElementsAre(0, 1, 2, 3, 4));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(testing::AnyOf(5, 6))));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpP2) {
    Graph G(6, true);
    G.addEdge(0, 1, 5);
    G.addEdge(0, 2, 15);
    G.addEdge(1, 3, 5);
    G.addEdge(1, 4, 5);
    G.addEdge(2, 3, 5);
    G.addEdge(2, 4, 5);
    G.addEdge(3, 5, 15);
    G.addEdge(4, 5, 5);

    G.indexEdges();

    EdmondsKarp edKa(G, 0, 5);
    edKa.run();

    EXPECT_DOUBLE_EQ(15, edKa.getMaxFlow()) << "max flow is not correct";
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpP3) {
    Graph G(5, false, false);
    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(1, 3);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.indexEdges();

    EdmondsKarp edKa(G, 0, 4);
    edKa.run();
    EXPECT_DOUBLE_EQ(1, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::UnorderedElementsAre(0, 1, 2, 3));
    EXPECT_THAT(sourceSet, testing::Not(::testing::Contains(4)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected1) {
    Graph G(4, true, true);
    G.addEdge(0, 1, 10);
    G.addEdge(0, 2, 5);
    G.addEdge(1, 2, 15);
    G.addEdge(1, 3, 5);
    G.addEdge(2, 3, 10);
    G.indexEdges();

    EdmondsKarp edKa(G, 0, 3);
    edKa.run();
    EXPECT_DOUBLE_EQ(15, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::Contains(0));
    // either 1 and 2 are in the set or none
    EXPECT_EQ(std::count(sourceSet.begin(), sourceSet.end(), 1),
              std::count(sourceSet.begin(), sourceSet.end(), 2));
    EXPECT_THAT(sourceSet, testing::Not(::testing::Contains(3)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected2) {
    Graph G(5, false, true);
    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(1, 3);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.indexEdges();

    EdmondsKarp edKa(G, 0, 4);
    edKa.run();
    EXPECT_DOUBLE_EQ(1, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::UnorderedElementsAre(0, 1, 2, 3));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(4)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected3) {
    Graph G(9, true, true);
    G.addEdge(0, 1, 2);
    G.addEdge(0, 2, 2);
    G.addEdge(0, 3, 2);
    G.addEdge(1, 4, 2);
    G.addEdge(2, 4, 2);
    G.addEdge(3, 4, 2);
    G.addEdge(4, 5, 4);
    G.addEdge(5, 6, 2);
    G.addEdge(5, 7, 2);
    G.addEdge(6, 8, 2);
    G.addEdge(7, 8, 2);
    G.indexEdges();

    EdmondsKarp edKa(G, 0, 8);
    edKa.run();
    EXPECT_DOUBLE_EQ(4, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::UnorderedElementsAre(0, 1, 2, 3, 4));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(8)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected4) {
    Graph G(9, true, true);
    G.addEdge(8, 7, 2);
    G.addEdge(8, 6, 2);
    G.addEdge(8, 5, 2);
    G.addEdge(7, 4, 2);
    G.addEdge(6, 4, 2);
    G.addEdge(5, 4, 2);
    G.addEdge(4, 3, 4);
    G.addEdge(3, 2, 2);
    G.addEdge(3, 1, 2);
    G.addEdge(2, 0, 2);
    G.addEdge(1, 0, 2);
    G.indexEdges();

    EdmondsKarp edKa(G, 8, 0);
    edKa.run();
    EXPECT_DOUBLE_EQ(4, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::Contains(8));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(0)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected5) {
    Graph G(4, true, true);
    G.addEdge(3, 2, 3.4);
    G.addEdge(2, 1, 2.4);
    G.addEdge(1, 0, 4.4);
    G.indexEdges();

    EdmondsKarp edKa(G, 3, 0);
    edKa.run();
    EXPECT_DOUBLE_EQ(2.4, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::Contains(3));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(0)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected6) {
    Graph G(4, true, true);
    G.addEdge(3, 2, 3.4);
    G.addEdge(1, 2, 2.4);
    G.addEdge(1, 0, 4.4);
    G.indexEdges();

    EdmondsKarp edKa(G, 3, 0);
    edKa.run();
    EXPECT_DOUBLE_EQ(0, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::Contains(3));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(0)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpDirected7) {
    // Example from wikipedia
    // (https://en.wikipedia.org/wiki/Edmonds%E2%80%93Karp_algorithm#Example)
    Graph G(7, true, true);
    G.addEdge(0, 1, 3);
    G.addEdge(0, 3, 3);
    G.addEdge(1, 2, 4);
    G.addEdge(2, 0, 3);
    G.addEdge(2, 3, 1);
    G.addEdge(2, 4, 2);
    G.addEdge(3, 4, 2);
    G.addEdge(3, 5, 6);
    G.addEdge(4, 1, 1);
    G.addEdge(4, 6, 1);
    G.addEdge(5, 6, 9);
    G.indexEdges();

    EdmondsKarp edKa(G, 0, 6);
    edKa.run();
    EXPECT_DOUBLE_EQ(5, edKa.getMaxFlow()) << "max flow is not correct";

    std::vector<node> sourceSet(edKa.getSourceSet());
    EXPECT_THAT(sourceSet, testing::Contains(0));
    EXPECT_THAT(sourceSet, testing::Not(testing::Contains(6)));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpTwoPaths) {
    Graph G(11);

    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(1, 4);
    G.addEdge(1, 5);
    G.addEdge(5, 6);
    G.addEdge(6, 7);
    G.addEdge(7, 8);
    G.addEdge(8, 9);
    G.addEdge(4, 10);
    G.addEdge(9, 10);

    G.indexEdges();

    EdmondsKarp edKa(G, 0, 10);
    edKa.run();

    EXPECT_DOUBLE_EQ(2, edKa.getMaxFlow());
    EXPECT_DOUBLE_EQ(0, edKa.getFlow(1, 4));
}

TEST_F(EdmondsKarpGTest, testEdmondsKarpUnconnected) {
    Graph G(6, true);
    G.addEdge(0, 1, 5);
    G.addEdge(0, 2, 15);
    G.addEdge(1, 2, 5);
    G.addEdge(3, 4, 5);
    G.addEdge(3, 5, 15);
    G.addEdge(4, 5, 5);

    G.indexEdges();

    EdmondsKarp edKa(G, 0, 5);
    edKa.run();
    EXPECT_DOUBLE_EQ(0, edKa.getMaxFlow()) << "max flow is not correct";
}

TEST_F(EdmondsKarpGTest, testConstructorThrowsForOutOfRangeSource) {
    Graph G(3, false, true);

    EXPECT_THROW(EdmondsKarp(G, 99, 0), std::runtime_error);
}

TEST_F(EdmondsKarpGTest, testConstructorThrowsForOutOfRangeSink) {
    Graph G(3, false, true);

    EXPECT_THROW(EdmondsKarp(G, 0, 99), std::runtime_error);
}

TEST_F(EdmondsKarpGTest, testConstructorThrowsForDeletedEndpoint) {
    Graph G(4, false, true);
    G.removeNode(3);

    EXPECT_THROW(EdmondsKarp(G, 3, 0), std::runtime_error);
    EXPECT_THROW(EdmondsKarp(G, 0, 3), std::runtime_error);
}

TEST_F(EdmondsKarpGTest, testDirectedFlowWithAntiparallelArcs) {
    for (const edgeweight reverseCapacity : {0.0, 1.0}) {
        SCOPED_TRACE(reverseCapacity);
        Graph graph(6, true, true);
        graph.addEdge(0, 2, 5);
        graph.addEdge(0, 3, 1);
        graph.addEdge(2, 4, 5);
        graph.addEdge(2, 5, 1);
        graph.addEdge(3, 4, 1);
        graph.addEdge(4, 1, 5);
        graph.addEdge(5, 1, 1);
        graph.addEdge(4, 2, reverseCapacity);
        graph.indexEdges();

        EdmondsKarp solver(graph, 0, 1);
        solver.run();

        EXPECT_DOUBLE_EQ(solver.getMaxFlow(), 6.0);
        std::vector<edgeweight> balance(6, 0.0);
        graph.forEdges([&](node u, node v, edgeweight capacity, edgeid eid) {
            const edgeweight flow = solver.getFlow(eid);
            EXPECT_GE(flow, 0.0);
            EXPECT_LE(flow, capacity);
            balance[u] -= flow;
            balance[v] += flow;
        });
        EXPECT_EQ(balance, (std::vector<edgeweight>{-6.0, 6.0, 0.0, 0.0, 0.0, 0.0}));
    }
}

namespace {

// Checks an undirected result: the flow value is the expected one, no edge exceeds its capacity,
// and flow is conserved at all other nodes.
void expectMaximumFlow(Graph &G, node source, node sink, double expected) {
    G.indexEdges();

    EdmondsKarp solver(G, source, sink);
    solver.run();
    EXPECT_DOUBLE_EQ(expected, solver.getMaxFlow());

    std::vector<double> netOutflow(G.upperNodeIdBound(), 0);
    G.forEdges([&](node u, node v, edgeweight w) {
        const double forward = solver.getFlow(u, v), backward = solver.getFlow(v, u);
        EXPECT_LE(forward + backward, w);
        netOutflow[u] += forward - backward;
        netOutflow[v] -= forward - backward;
    });
    G.forNodes([&](node u) {
        if (u != source && u != sink) {
            EXPECT_DOUBLE_EQ(0, netOutflow[u]);
        }
    });
    EXPECT_DOUBLE_EQ(solver.getMaxFlow(), netOutflow[source]);
}

} // namespace

TEST_F(EdmondsKarpGTest, testUndirectedSearchesMeetOnTheFirstEdge) {
    Graph G(2, true);
    G.addEdge(0, 1, 2.5);

    expectMaximumFlow(G, 0, 1, 2.5);
    expectMaximumFlow(G, 1, 0, 2.5);
}

TEST_F(EdmondsKarpGTest, testUndirectedSmallerFrontierAtTheSink) {
    // the source has four neighbors, so the search continues from the sink
    Graph G(8, true);
    for (node u : {1, 2, 3, 4}) {
        G.addEdge(0, u, u);
    }
    G.addEdge(4, 5, 3);
    G.addEdge(3, 5, 2);
    G.addEdge(5, 6, 4);
    G.addEdge(6, 7, 6);

    expectMaximumFlow(G, 0, 7, 4);
    expectMaximumFlow(G, 7, 0, 4);
}

TEST_F(EdmondsKarpGTest, testUndirectedPathCancelsEarlierFlow) {
    // The shortest path 0-1-2-3 is found first. The second path, 0-4-5-6-2-1-7-8-9-3, has to use
    // the edge {1, 2} in the opposite direction.
    Graph G{{0, 1, 1}, {1, 2, 1}, {2, 3, 1}, {0, 4, 1}, {4, 5, 1}, {5, 6, 1},
            {6, 2, 1}, {1, 7, 1}, {7, 8, 1}, {8, 9, 1}, {9, 3, 1}};
    expectMaximumFlow(G, 0, 3, 2);

    EdmondsKarp solver(G, 0, 3);
    solver.run();
    EXPECT_DOUBLE_EQ(2, solver.getMaxFlow());
    EXPECT_DOUBLE_EQ(0, solver.getFlow(1, 2));
    EXPECT_DOUBLE_EQ(0, solver.getFlow(2, 1));
}

TEST_F(EdmondsKarpGTest, testUndirectedWithDeletedNodes) {
    Graph G(7, true);
    G.addEdge(0, 2, 0.5);
    G.addEdge(0, 3, 1.25);
    G.addEdge(2, 3, 0.75);
    G.addEdge(2, 6, 2);
    G.addEdge(3, 6, 0.25);
    G.removeNode(1);
    G.removeNode(4);

    expectMaximumFlow(G, 0, 6, 1.5);
    // node 5 is isolated
    expectMaximumFlow(G, 0, 5, 0);
}

TEST_F(EdmondsKarpGTest, testUndirectedParallelEdges) {
    Graph G(2, true, false, true);
    G.addEdge(0, 1, 1);
    G.addEdge(0, 1, 5);

    EdmondsKarp solver(G, 0, 1);
    solver.run();

    EXPECT_DOUBLE_EQ(6, solver.getMaxFlow());
}

TEST_F(EdmondsKarpGTest, testUndirectedSourceEqualsSink) {
    Graph G(2);
    G.addEdge(0, 1);
    G.indexEdges();

    EdmondsKarp solver(G, 0, 0);
    solver.run();

    EXPECT_DOUBLE_EQ(0, solver.getMaxFlow());
}

TEST_F(EdmondsKarpGTest, testGetFlowThrowsOnInvalidEdgeId) {
    Graph G(3, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();
    EdmondsKarp ek(G, 0, 2);
    ek.run();

    EXPECT_DOUBLE_EQ(ek.getFlow(G.edgeId(0, 1)), 1.0);
    EXPECT_THAT([&]() -> void { ek.getFlow(G.upperEdgeIdBound()); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("edge id out of range")));
}

TEST_F(EdmondsKarpGTest, testGetFlowThrowsOnInvalidNode) {
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.indexEdges();
    EdmondsKarp ek(G, 0, 2);
    ek.run();

    EXPECT_DOUBLE_EQ(ek.getFlow(0, 1), 1.0);
    EXPECT_THAT([&]() -> void { ek.getFlow(3, 0); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("node is not in the graph")));
    EXPECT_THAT([&]() -> void { ek.getFlow(0, 3); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("node is not in the graph")));
}

} /* namespace NetworKit */
