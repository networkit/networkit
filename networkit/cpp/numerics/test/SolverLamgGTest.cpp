/*
 * SolverLamgGTest.cpp
 *
 *  Created on: 20.11.2014
 *      Author: Michael
 */

#include <gtest/gtest.h>

#include <networkit/algebraic/CSRMatrix.hpp>
#include <networkit/algebraic/Vector.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/generators/BarabasiAlbertGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/io/LineFileReader.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/io/METISGraphWriter.hpp>
#include <networkit/numerics/GaussSeidelRelaxation.hpp>
#include <networkit/numerics/LAMG/Lamg.hpp>
#include <networkit/numerics/LAMG/Level/EliminationStage.hpp>
#include <networkit/numerics/LAMG/MultiLevelSetup.hpp>
#include <networkit/numerics/LAMG/SolverLamg.hpp>
#include <networkit/structures/Partition.hpp>

namespace NetworKit {

class SolverLamgGTest : public testing::Test {
protected:
    const std::vector<std::string> GRAPH_INSTANCES = {"input/jazz.graph", "input/power.graph"};

    Vector randZeroSum(const Graph &graph, size_t seed) const;
    Vector randVector(count dimension) const;
};

TEST_F(SolverLamgGTest, testSmallGraphs) {
    METISGraphReader reader;
    GaussSeidelRelaxation<CSRMatrix> gaussSmoother, smoother;
    MultiLevelSetup<CSRMatrix> setup(gaussSmoother);
    Aux::Timer timer;
    for (index i = 0; i < GRAPH_INSTANCES.size(); ++i) {
        std::string graph = GRAPH_INSTANCES[i];
        Graph G = reader.read(graph);
        ConnectedComponents con(G);
        con.run();
        Partition comps = con.getPartition();
        if (comps.numberOfSubsets() > 1) { // disconnected graphs are currently not supported
            continue;
        }

        LevelHierarchy<CSRMatrix> hierarchy;
        timer.start();
        setup.setup(G, hierarchy);
        SolverLamg<CSRMatrix> solver(hierarchy, smoother);
        timer.stop();
        DEBUG("setup time\t ", timer.elapsedMilliseconds());

        Vector b(G.numberOfNodes());
        Vector x(G.numberOfNodes());

        b = randZeroSum(G, 12345);
        x = randVector(G.numberOfNodes());

        LAMGSolverStatus status;
        // needed for getting a relative residual <= 1e-6
        status.desiredResidualReduction =
            1e-6 * b.length() / (hierarchy.at(0).getLaplacian() * x - b).length();

        Vector result = x;
        DEBUG("Solving equation system - Gauss-Seidel");
        timer.start();
        solver.solve(result, b, status);
        timer.stop();

        EXPECT_TRUE(status.converged);

        DEBUG("solve time\t ", timer.elapsedMilliseconds());
        DEBUG("final residual = ", status.residual);
        DEBUG("numIters = ", status.numIters);
        DEBUG("DONE");
    }
}

TEST_F(SolverLamgGTest, eliminationUsesOriginalResidualTarget) {
    Graph graph(3);
    graph.addEdge(0, 1);
    graph.addEdge(1, 2);
    graph.addEdge(2, 0);
    const auto coarse = CSRMatrix::laplacianMatrix(graph);
    graph.addEdge(0, graph.addNode());
    const auto fine = CSRMatrix::laplacianMatrix(graph);

    const CSRMatrix interpolation(1, 3, std::vector<Triplet>{{0, 0, 1.0}});
    LevelHierarchy<CSRMatrix> hierarchy;
    hierarchy.addFinestLevel(fine);
    hierarchy.addEliminationLevel(
        coarse, {EliminationStage<CSRMatrix>(interpolation, Vector(1, 1.0), {3}, {0, 1, 2})});
    GaussSeidelRelaxation<CSRMatrix> smoother;
    SolverLamg<CSRMatrix> solver(hierarchy, smoother);
    const Vector rhs{1.0, -2.0, 0.0, 1.0};

    auto check = [&](double leaf, double reduction, count limit, count cycles, bool converged) {
        Vector x{0.0, 0.0, 0.0, leaf};
        const double target = reduction * (rhs - fine * x).length();
        LAMGSolverStatus status;
        status.maxIters = limit;
        status.desiredResidualReduction = reduction;
        solver.solve(x, rhs, status);
        EXPECT_EQ(status.numIters, cycles);
        EXPECT_EQ(status.converged, converged);
        EXPECT_DOUBLE_EQ(status.residual, (rhs - fine * x).length());
        EXPECT_EQ(status.residual <= target, converged);
    };

    // The same coarse residual can either overstate or understate the original norm.
    check(0.0, 0.14, 1, 1, false);
    check(0.0, 0.14, 2, 2, true);
    check(4.0, 0.07, 1, 1, true);
}

TEST_F(SolverLamgGTest, testSolveWithSingletonEliminationLevelSetsZeroResult) {
    const CSRMatrix finestLaplacian(
        2, 2, std::vector<Triplet>{{0, 0, 1.0}, {0, 1, -1.0}, {1, 0, -1.0}, {1, 1, 1.0}});
    const CSRMatrix coarseLaplacian(1, 1, std::vector<Triplet>{{0, 0, 0.0}});
    const CSRMatrix interpolation(1, 1, std::vector<Triplet>{{0, 0, 1.0}});
    const Vector q(1, 0.0);

    LevelHierarchy<CSRMatrix> hierarchy;
    hierarchy.addFinestLevel(finestLaplacian);
    hierarchy.addEliminationLevel(
        coarseLaplacian, {EliminationStage<CSRMatrix>(interpolation, q, std::vector<index>{0},
                                                      std::vector<index>{1})});

    GaussSeidelRelaxation<CSRMatrix> smoother;
    SolverLamg<CSRMatrix> solver(hierarchy, smoother);
    Vector x(2, 1.0);
    const Vector b(2, 0.0);
    LAMGSolverStatus status;

    solver.solve(x, b, status);

    EXPECT_EQ(x.getDimension(), 2);
    EXPECT_DOUBLE_EQ(x[0], 0.0);
    EXPECT_DOUBLE_EQ(x[1], 0.0);
}

Vector SolverLamgGTest::randVector(count dimension) const {
    Vector randVector(dimension);
    for (index i = 0; i < dimension; ++i) {
        randVector[i] = 2.0 * Aux::Random::probability() - 1.0;
    }

    // introduce bias
    for (index i = 0; i < dimension; ++i) {
        randVector[i] = randVector[i] * randVector[i];
    }

    return randVector;
}

Vector SolverLamgGTest::randZeroSum(const Graph &G, size_t seed) const {
    std::mt19937 rand(seed);
    auto rand_value = std::uniform_real_distribution<double>(-1.0, 1.0);
    ConnectedComponents con(G);
    count n = G.numberOfNodes();
    con.run();
    Partition comps = con.getPartition();

    /* Fill each component randomly such that its sum is 0 */
    Vector b(n, 0.0);

    for (int id : comps.getSubsetIds()) {
        auto indexes = comps.getMembers(id);
        assert(!indexes.empty());
        double sum = 0.0;
        for (auto entry : indexes) {
            b[entry] = rand_value(rand);
            sum += b[entry];
        }
        b[*indexes.begin()] -= sum;
    }

    return b;
}

} /* namespace NetworKit */
