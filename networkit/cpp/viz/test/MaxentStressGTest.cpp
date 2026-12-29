/*
 * MaxentStressGTest.cpp
 *
 *  Created on: Apr 19, 2016
 *      Author: Michael
 */

#include <stdexcept>
#include <string>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/graph/Graph.hpp>
#include <networkit/viz/Point.hpp>

#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/io/METISGraphWriter.hpp>
#include <networkit/viz/MaxentStress.hpp>

#include <networkit/numerics/ConjugateGradient.hpp>
#include <networkit/numerics/LAMG/Lamg.hpp>
#include <networkit/numerics/Preconditioner/DiagonalPreconditioner.hpp>
#include <networkit/numerics/Preconditioner/IdentityPreconditioner.hpp>

#include <networkit/community/PLM.hpp>

#include <networkit/sparsification/GlobalThresholdFilter.hpp>
#include <networkit/sparsification/LocalDegreeScore.hpp>
#include <networkit/sparsification/RandomEdgeScore.hpp>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/auxiliary/Timer.hpp>

#include <iostream>
#include <random>
#include <unordered_map>

#include <networkit/viz/PivotMDS.hpp>

#include <cstdio>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class MaxentStressGTest : public testing::Test {};

TEST_F(MaxentStressGTest, benchMaxentStressCoordinatesLAMG) {

    std::vector<std::string> graphFiles = {"input/airfoil1.graph"};
    METISGraphReader reader;

    for (std::string_view graphFile : graphFiles) {
        Graph graph = reader.read(graphFile);

        double runtime = 0;
        double fullStress = 0;
        double maxentStress = 0;
        Aux::Random::setSeed(Aux::Random::integer(), false);

        Aux::Timer t;
        t.start();
        PivotMDS pivotMds(graph, 2, 30);
        pivotMds.run();
        MaxentStress maxentStressAlgo(graph, 2, pivotMds.getCoordinates(), 1, 0.001,
                                      MaxentStress::LinearSolverType::LAMG);
        maxentStressAlgo.run();
        t.stop();

        runtime = t.elapsedMicroseconds();
        if (graph.numberOfNodes() < 1e5) {
            maxentStressAlgo.scaleLayout();
            fullStress = maxentStressAlgo.fullStressMeasure();
            maxentStress = maxentStressAlgo.maxentMeasure();
        }

        runtime /= 1000;

        INFO(graphFile, "\t", maxentStress, "\t", fullStress, "\t", runtime);
    }
}

TEST_F(MaxentStressGTest, benchMaxentStressConjGradIdPrecAlgebraicDistance) {
    std::vector<std::string> graphFiles = {"input/airfoil1.graph"};
    METISGraphReader reader;

    for (std::string_view graphFile : graphFiles) {
        Graph graph = reader.read(graphFile);

        double runtime = 0;
        double fullStress = 0;
        double maxentStress = 0;
        Aux::Random::setSeed(Aux::Random::integer(), false);

        Aux::Timer t;
        t.start();
        MaxentStress maxentStressAlgo(
            graph, 2, 1, 0.001,
            MaxentStress::LinearSolverType::CONJUGATE_GRADIENT_IDENTITY_PRECONDITIONER, true,
            MaxentStress::GraphDistance::ALGEBRAIC_DISTANCE);
        maxentStressAlgo.run();
        t.stop();

        runtime = t.elapsedMicroseconds();
        if (graph.numberOfNodes() < 1e5) {
            maxentStressAlgo.scaleLayout();
            fullStress = maxentStressAlgo.fullStressMeasure();
            maxentStress = maxentStressAlgo.maxentMeasure();
        }

        runtime /= 1000;

        INFO(graphFile, "\t", maxentStress, "\t", fullStress, "\t", runtime);
    }
}

TEST_F(MaxentStressGTest, benchMaxentStressConjGradDiagPrecond) {
    std::vector<std::string> graphFiles = {"input/airfoil1.graph"};
    METISGraphReader reader;

    for (std::string_view graphFile : graphFiles) {
        Graph graph = reader.read(graphFile);

        double runtime = 0;
        double fullStress = 0;
        double maxentStress = 0;
        Aux::Random::setSeed(Aux::Random::integer(), false);

        Aux::Timer t;
        t.start();
        MaxentStress maxentStressAlgo(
            graph, 2, 1, 0.001,
            MaxentStress::LinearSolverType::CONJUGATE_GRADIENT_DIAGONAL_PRECONDITIONER);
        maxentStressAlgo.run();
        t.stop();

        runtime = t.elapsedMicroseconds();
        if (graph.numberOfNodes() < 1e5) {
            maxentStressAlgo.scaleLayout();
            fullStress = maxentStressAlgo.fullStressMeasure();
            maxentStress = maxentStressAlgo.maxentMeasure();
        }

        runtime /= 1000;

        INFO(graphFile, "\t", maxentStress, "\t", fullStress, "\t", runtime);
    }
}

TEST_F(MaxentStressGTest, benchMaxentStressCoordConjGradIdPrecond) {
    std::vector<std::string> graphFiles = {"input/airfoil1.graph"};
    METISGraphReader reader;

    for (std::string_view graphFile : graphFiles) {
        Graph graph = reader.read(graphFile);

        double runtime = 0;
        double fullStress = 0;
        double maxentStress = 0;
        Aux::Random::setSeed(Aux::Random::integer(), false);

        Aux::Timer t;
        t.start();
        PivotMDS pivotMds(graph, 2, 30);
        pivotMds.run();
        MaxentStress maxentStressAlgo(
            graph, 2, pivotMds.getCoordinates(), 1, 0.001,
            MaxentStress::LinearSolverType::CONJUGATE_GRADIENT_IDENTITY_PRECONDITIONER, false,
            MaxentStress::GraphDistance::ALGEBRAIC_DISTANCE);
        maxentStressAlgo.run();
        t.stop();

        runtime = t.elapsedMicroseconds();
        if (graph.numberOfNodes() < 1e5) {
            maxentStressAlgo.scaleLayout();
            fullStress = maxentStressAlgo.fullStressMeasure();
            maxentStress = maxentStressAlgo.maxentMeasure();
        }

        runtime /= 1000;

        INFO(graphFile, "\t", maxentStress, "\t", fullStress, "\t", runtime);
    }
}

TEST_F(MaxentStressGTest, testGraphWithDeletedNodes) {
    Graph G(4, true);
    G.addEdge(0, 1, 1.0);
    G.addEdge(0, 2, 2.0);
    G.addEdge(3, 1, 4.0);
    G.addEdge(3, 2, 5.0);
    G.addEdge(1, 2, 3.0);
    G.removeNode(1);

    const std::vector<Point<double>> start = {{0.0, 0.0}, {9.0, 9.0}, {1.0, 0.0}, {2.0, 1.0}};
    MaxentStress coldStart(G, 2, 2, 1e-5);
    MaxentStress warmStart(G, 2, start, 2, 1e-5);
    for (MaxentStress *algo : {&coldStart, &warmStart}) {
        algo->run();
        const std::vector<Point<double>> coordinates = algo->getCoordinates();
        ASSERT_THAT(coordinates, testing::SizeIs(G.upperNodeIdBound()));
        // What remains is the path 0 - 2 - 3 with edge weights 2 and 5.
        EXPECT_NEAR(coordinates[0].distance(coordinates[2]), 2.0, 0.2);
        EXPECT_NEAR(coordinates[2].distance(coordinates[3]), 5.0, 0.5);
        EXPECT_NEAR(coordinates[0].distance(coordinates[3]), 7.0, 0.7);
    }
    EXPECT_EQ(coldStart.getCoordinates()[1], Point<double>(0.0, 0.0));
    EXPECT_EQ(warmStart.getCoordinates()[1], start[1]);
}

TEST_F(MaxentStressGTest, testUserCoordinatesValidation) {
    // The ctor requires full id coverage and sufficient dimensions;
    // coordinatesOf() indexes by ORIGINAL node ids.
    Graph G(6);
    for (int i = 0; i < 5; i++) {
        G.addEdge(i, i + 1);
    }
    G.removeNode(0); // live ids 1..5; numberOfNodes=5 < upper=6

    // per-live-node vector (shorter than the id range) -> throw
    std::vector<Point<double>> shortCoords(5, Point<double>(2));
    EXPECT_THAT([&] { MaxentStress(G, 2, shortCoords, 1, 0.001); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must cover all node ids")));

    // full coverage (original-id indexed) works
    std::vector<Point<double>> coords(G.upperNodeIdBound(), Point<double>(2));
    MaxentStress ms(G, 2, coords, 1, 0.001);
    EXPECT_NO_THROW(ms.run());
    EXPECT_EQ(ms.getCoordinates().size(), G.upperNodeIdBound());

    // points with too few dimensions -> throw
    EXPECT_THAT([&] { MaxentStress(G, 3, coords, 1, 0.001); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("fewer dimensions")));
}

} /* namespace NetworKit */
