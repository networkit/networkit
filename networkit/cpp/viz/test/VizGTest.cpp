/*
 * PostscriptWriterGTest.cpp
 *
 *  Created on: Apr 10, 2013
 *      Author: Henning
 */

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <stdexcept>
#include <vector>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/generators/ClusteredRandomGraphGenerator.hpp>
#include <networkit/generators/PubWebGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/io/DibapGraphReader.hpp>
#include <networkit/io/PartitionWriter.hpp>
#include <networkit/viz/PostscriptWriter.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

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

TEST_F(VizGTest, testPostscriptWriterValidatesSizes) {
    // write() requires coordinates with exactly upperNodeIdBound() entries
    // and a clustering that covers all node ids; both overloads reject
    // mismatches with std::invalid_argument.
    Graph G(6);
    G.addEdge(1, 2);
    G.removeNode(0); // upper=6, numberOfNodes=5

    std::vector<Point2D> wrongSize(5); // the natural mistake
    EXPECT_THAT([&] { PostscriptWriter().write(G, wrongSize, "output/ps_test.ps"); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("coordinates must have")));

    std::vector<Point2D> rightSize(6);
    EXPECT_NO_THROW(PostscriptWriter().write(G, rightSize, "output/ps_test.ps"));

    Partition tooSmall(5);
    EXPECT_THAT([&] { PostscriptWriter().write(G, rightSize, tooSmall, "output/ps_test.ps"); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("clustering must cover")));

    Partition covering(6);
    EXPECT_NO_THROW(PostscriptWriter().write(G, rightSize, covering, "output/ps_test.ps"));
}

} /* namespace NetworKit */
