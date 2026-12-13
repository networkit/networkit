/*
 * PostscriptWriterGTest.cpp
 *
 *  Created on: Apr 10, 2013
 *      Author: Henning
 */

#include <gtest/gtest.h>

#include <vector>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/generators/ClusteredRandomGraphGenerator.hpp>
#include <networkit/generators/PubWebGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/io/DibapGraphReader.hpp>
#include <networkit/io/PartitionWriter.hpp>
#include <networkit/viz/PivotMDS.hpp>
#include <networkit/viz/PostscriptWriter.hpp>

namespace NetworKit {

class VizGTest : public testing::Test {};

TEST_F(VizGTest, testPostscriptWriterOnRandomGraph) {
    // create graph
    count n = 60;
    count numClusters = 3;
    double pin = 0.35;
    double pout = 0.05;

    ClusteredRandomGraphGenerator graphGen(n, numClusters, pin, pout);
    Graph G = graphGen.generate();
    std::vector<Point2D> coordinates(G.upperNodeIdBound());

    // create coordinates
    G.forNodes(
        [&](node u) { coordinates[u] = {Aux::Random::probability(), Aux::Random::probability()}; });

    // write graph to file
    std::string path = "output/testGraph.eps";
    PostscriptWriter psWriter;
    psWriter.write(G, coordinates, path);

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

#ifndef NETWORKIT_WINDOWS
TEST_F(VizGTest, testPostscriptWriterOnRealGraph) {
    // read graph and coordinates from binary file
    DibapGraphReader reader;
    Graph G = reader.read("input/airfoil1.gi");
    const auto coordinates = reader.moveCoordinates();

    // write graph to file
    std::string path = "output/airfoil1.eps";
    PostscriptWriter psWriter;
    psWriter.write(G, Point<>::pointVectorToPoint2D(coordinates), path);

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}
#endif

TEST_F(VizGTest, testPivotMDSDeletedNodes) {
    // Regression: dist/PQ/rowMean/CSRMatrix were sized by numberOfNodes()
    // while indexed by node id (pivots and Dijkstra relaxations reach
    // upperNodeIdBound()-1 on graphs with deleted nodes) -> out-of-bounds
    // writes; the coordinates loop also left live ids >= numberOfNodes()
    // without coordinates.
    Graph G(6);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.removeNode(0); // live ids 1..5; numberOfNodes=5 < upper=6

    PivotMDS layout(G, 2, 2);
    layout.run();

    const auto coords = layout.getCoordinates();
    EXPECT_EQ(coords.size(), G.upperNodeIdBound());
    for (node u : {1, 2, 3, 4, 5}) {
        EXPECT_FALSE(std::isnan(coords[u][0]));
    }
}

} /* namespace NetworKit */
