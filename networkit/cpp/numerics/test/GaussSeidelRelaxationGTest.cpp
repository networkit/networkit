/*
 * GaussSeidelRelaxationGTest.cpp
 *
 *  Created on: 03.11.2014
 *      Author: Michael
 */
#include <stdexcept>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/algebraic/CSRMatrix.hpp>
#include <networkit/algebraic/Vector.hpp>
#include <networkit/numerics/GaussSeidelRelaxation.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class GaussSeidelRelaxationGTest : public testing::Test {};

TEST(GaussSeidelRelaxationGTest, debugSolve) {
    std::vector<Triplet> triplets = {{0, 0, 10}, {0, 1, -1}, {0, 2, 2},  {1, 0, -1}, {1, 1, 11},
                                     {1, 2, -1}, {1, 3, 3},  {2, 0, 2},  {2, 1, -1}, {2, 2, 10},
                                     {2, 3, -1}, {3, 1, 3},  {3, 2, -1}, {3, 3, 8}};
    //	10  -1   2   0
    //	-1  11  -1   3
    //	 2  -1  10  -1
    //	 0   3  -1   8
    CSRMatrix A(4, triplets);

    Vector b = {6, 25, -11, 15};
    Vector x = {0, 0, 0, 0};

    GaussSeidelRelaxation<CSRMatrix> solver;
    Vector result = solver.relax(A, b, x);

    EXPECT_EQ(1, std::round(result[0]));
    EXPECT_EQ(2, std::round(result[1]));
    EXPECT_EQ(-1, std::round(result[2]));
    EXPECT_EQ(1, std::round(result[3]));
}

TEST(GaussSeidelRelaxationGTest, debugIteration) {
    std::vector<Triplet> triplets = {{0, 0, 10}, {0, 1, -1}, {0, 2, 2},  {1, 0, -1}, {1, 1, 11},
                                     {1, 2, -1}, {1, 3, 3},  {2, 0, 2},  {2, 1, -1}, {2, 2, 10},
                                     {2, 3, -1}, {3, 1, 3},  {3, 2, -1}, {3, 3, 8}};
    //	10  -1   2   0
    //	-1  11  -1   3
    //	 2  -1  10  -1
    //	 0   3  -1   8
    CSRMatrix A(4, triplets);

    Vector b = {6, 25, -11, 15};
    Vector x = {0, 0, 0, 0};

    GaussSeidelRelaxation<CSRMatrix> solver;
    Vector result = solver.relax(A, b, x, 1);

    EXPECT_TRUE(result[0] > 0);
    EXPECT_TRUE(result[1] > 1);
    EXPECT_TRUE(result[2] < 0);
    EXPECT_TRUE(result[3] > 0);
}

TEST(GaussSeidelRelaxationGTest, testRejectsNonSquareMatrix) {
    const CSRMatrix A(2, 3, std::vector<Triplet>{{0, 0, 1.0}, {1, 1, 1.0}});
    const GaussSeidelRelaxation<CSRMatrix> solver;
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector(3, 1.0), Vector(3, 0.0)); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("square")));
}

TEST(GaussSeidelRelaxationGTest, testRejectsMismatchedVectors) {
    const CSRMatrix A(2, std::vector<Triplet>{{0, 0, 1.0}, {1, 1, 1.0}});
    const GaussSeidelRelaxation<CSRMatrix> solver;
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector(3, 1.0), Vector(2, 0.0)); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("dimension")));
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector(2, 1.0), Vector(3, 0.0)); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("dimension")));
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector(2, 1.0, true), Vector(2, 0.0)); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("column vectors")));
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector(2, 1.0), Vector(2, 0.0, true)); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("column vectors")));
}

TEST(GaussSeidelRelaxationGTest, testRejectsZeroDiagonalWithOffDiagonalEntries) {
    // Row 0 has no diagonal entry but depends on x[1], so x[0] cannot be updated.
    const CSRMatrix A(2, std::vector<Triplet>{{0, 1, 1.0}, {1, 0, 1.0}, {1, 1, 2.0}});
    const GaussSeidelRelaxation<CSRMatrix> solver;
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector{1.0, 1.0}, Vector{0.0, 0.0}, 10); },
                ThrowsMessage<std::runtime_error>(HasSubstr("zero diagonal entry in row 0")));
}

TEST(GaussSeidelRelaxationGTest, testRejectsZeroRowWithNonzeroRhs) {
    // Row 0 reads 0 = 1, so the system has no solution.
    const CSRMatrix A(2, std::vector<Triplet>{{1, 1, 2.0}});
    const GaussSeidelRelaxation<CSRMatrix> solver;
    EXPECT_THAT([&]() -> void { solver.relax(A, Vector{1.0, 1.0}, Vector{0.0, 0.0}, 10); },
                ThrowsMessage<std::runtime_error>(HasSubstr("row 0 of the matrix is zero")));
}

TEST(GaussSeidelRelaxationGTest, testKeepsGuessForZeroRowWithZeroRhs) {
    // Row 1 reads 0 = 0, which holds for every x[1]; an isolated node of a Laplacian gives such
    // a row.
    const CSRMatrix A(3, std::vector<Triplet>{{0, 0, 2.0}, {2, 2, 4.0}});
    const GaussSeidelRelaxation<CSRMatrix> solver;
    const Vector result = solver.relax(A, Vector{2.0, 0.0, 8.0}, Vector{0.0, 5.0, 0.0});
    EXPECT_DOUBLE_EQ(result[0], 1.0);
    EXPECT_DOUBLE_EQ(result[1], 5.0);
    EXPECT_DOUBLE_EQ(result[2], 2.0);
}

TEST(GaussSeidelRelaxationGTest, testZeroRhsUsesAbsoluteResidual) {
    //	4   1
    //	1   3
    // Each sweep scales x by 1/12. After the fourth sweep the residual is about 5.3e-4.
    const CSRMatrix A(2, std::vector<Triplet>{{0, 0, 4.0}, {0, 1, 1.0}, {1, 0, 1.0}, {1, 1, 3.0}});
    const GaussSeidelRelaxation<CSRMatrix> solver(1e-3);
    const Vector result = solver.relax(A, Vector{0.0, 0.0}, Vector{1.0, 1.0});
    EXPECT_DOUBLE_EQ(result[0], -1.0 / 6912.0);
    EXPECT_DOUBLE_EQ(result[1], 1.0 / 20736.0);
}

} /* namespace NetworKit */
