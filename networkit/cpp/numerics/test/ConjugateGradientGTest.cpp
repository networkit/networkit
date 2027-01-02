#include <gtest/gtest.h>

#include <cmath>
#include <vector>

#include <networkit/algebraic/CSRMatrix.hpp>
#include <networkit/algebraic/Vector.hpp>
#include <networkit/numerics/ConjugateGradient.hpp>
#include <networkit/numerics/Preconditioner/DiagonalPreconditioner.hpp>
#include <networkit/numerics/Preconditioner/IdentityPreconditioner.hpp>

namespace NetworKit {

class ConjugateGradientGTest : public testing::Test {};

TEST_F(ConjugateGradientGTest, testSingularMatrixKeepsLastIterate) {
    ConjugateGradient<CSRMatrix, IdentityPreconditioner> solver;
    solver.setup(CSRMatrix(2, {{0, 0, 1}}));

    // Only the first right-hand side has a component in the null space.
    std::vector<Vector> results = {{0., 0.}, {0., 3.}};
    const auto status = solver.parallelSolve({{1., 1.}, {1., 0.}}, results);
    EXPECT_FALSE(status[0].converged);
    EXPECT_DOUBLE_EQ(status[0].residual, std::sqrt(2.));
    EXPECT_DOUBLE_EQ(results[0][0], 2.);
    EXPECT_DOUBLE_EQ(results[0][1], 2.);

    EXPECT_TRUE(status[1].converged);
    EXPECT_DOUBLE_EQ(status[1].residual, 0.);
    EXPECT_DOUBLE_EQ(results[1][0], 1.);
    EXPECT_DOUBLE_EQ(results[1][1], 3.);
}

TEST_F(ConjugateGradientGTest, testZeroPreconditionedProduct) {
    // The preconditioned residual (1, -2) is orthogonal to the residual (2, 1),
    // even though the search direction has nonzero curvature.
    ConjugateGradient<CSRMatrix, DiagonalPreconditioner> solver;
    solver.setup(CSRMatrix(2, {{0, 0, 2}, {0, 1, -2}, {1, 0, -2}, {1, 1, -2}}));
    Vector result(2);
    const auto status = solver.solve({2., 1.}, result);
    EXPECT_FALSE(status.converged);
    EXPECT_DOUBLE_EQ(status.residual, std::sqrt(5.));
    EXPECT_DOUBLE_EQ(result[0], 0.);
    EXPECT_DOUBLE_EQ(result[1], 0.);
}

TEST_F(ConjugateGradientGTest, testZeroCurvature) {
    ConjugateGradient<CSRMatrix, IdentityPreconditioner> solver;
    solver.setup(CSRMatrix(2, {{0, 0, 1}, {1, 1, -1}}));
    Vector result(2);
    const auto status = solver.solve({1., 1.}, result);
    EXPECT_FALSE(status.converged);
    EXPECT_DOUBLE_EQ(status.residual, std::sqrt(2.));
    EXPECT_DOUBLE_EQ(result[0], 0.);
    EXPECT_DOUBLE_EQ(result[1], 0.);
}

TEST_F(ConjugateGradientGTest, testNegativeCurvature) {
    ConjugateGradient<CSRMatrix, IdentityPreconditioner> solver;
    solver.setup(CSRMatrix(2, {{0, 0, 1}, {1, 1, -1}}));
    Vector result(2);
    EXPECT_TRUE(solver.solve({0., 1.}, result).converged);
    EXPECT_DOUBLE_EQ(result[0], 0.);
    EXPECT_DOUBLE_EQ(result[1], -1.);
}

TEST_F(ConjugateGradientGTest, testOverflowingStep) {
    ConjugateGradient<CSRMatrix, IdentityPreconditioner> solver;
    solver.setup(CSRMatrix(1, {{0, 0, 1e-310}}));
    Vector result(1);
    const auto status = solver.solve({1.}, result);
    EXPECT_FALSE(status.converged);
    EXPECT_DOUBLE_EQ(status.residual, 1.);
    EXPECT_DOUBLE_EQ(result[0], 0.);
}

TEST_F(ConjugateGradientGTest, testNonFiniteCurvature) {
    // The two products overflow with opposite signs.
    ConjugateGradient<CSRMatrix, IdentityPreconditioner> solver;
    solver.setup(CSRMatrix(2, {{0, 0, 1e308}, {1, 1, -1e308}}));
    Vector result(2);
    const auto status = solver.solve({2., 2.}, result);
    EXPECT_FALSE(status.converged);
    EXPECT_DOUBLE_EQ(status.residual, std::sqrt(8.));
    EXPECT_DOUBLE_EQ(result[0], 0.);
    EXPECT_DOUBLE_EQ(result[1], 0.);
}

TEST_F(ConjugateGradientGTest, testZeroRightHandSide) {
    ConjugateGradient<CSRMatrix, IdentityPreconditioner> solver;
    solver.setup(CSRMatrix(1, {{0, 0, 1.}}));
    Vector result(1, 2.);
    const auto status = solver.solve({0.}, result);
    EXPECT_TRUE(status.converged);
    EXPECT_DOUBLE_EQ(status.residual, 0.);
    EXPECT_DOUBLE_EQ(result[0], 0.);
}

} // namespace NetworKit
