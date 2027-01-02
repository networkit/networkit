/*
 * GaussSeidelRelaxation.hpp
 *
 *  Created on: 27.10.2014
 *      Author: Michael Wegner (michael.wegner@student.kit.edu)
 */

#ifndef NETWORKIT_NUMERICS_GAUSS_SEIDEL_RELAXATION_HPP_
#define NETWORKIT_NUMERICS_GAUSS_SEIDEL_RELAXATION_HPP_

#include <limits>
#include <stdexcept>
#include <string>

#include <networkit/numerics/Smoother.hpp>

namespace NetworKit {

/**
 * @ingroup numerics
 * Implementation of the Gauss-Seidel smoother.
 */
template <class Matrix>
class GaussSeidelRelaxation : public Smoother<Matrix> {

private:
    double tolerance;

public:
    /**
     * Constructs a Gauss-Seidel smoother with the given @a tolerance (default: 1e-15).
     * @param tolerance
     */
    GaussSeidelRelaxation(double tolerance = 1e-15) : tolerance(tolerance) {}

    /**
     * Utilizes Gauss-Seidel relaxations until the given number of @a maxIterations is reached or
     * the relative residual is below the tolerance specified in the constructor. The solver starts
     * with @a initialGuess as intitial guess to the solution. If @a b is zero, the absolute
     * residual is compared with the tolerance instead. A row of @a A that is zero and has a zero
     * entry in @a b keeps the value of @a initialGuess.
     * @param A The square matrix.
     * @param b The right-hand-side, a column vector with the dimension of @a A.
     * @param initialGuess A column vector with the dimension of @a A.
     * @param maxIterations
     * @return The (approximate) solution to the system.
     * @throws std::invalid_argument if @a A is not square, or if @a b or @a initialGuess is
     * transposed or does not have the dimension of @a A.
     * @throws std::runtime_error if a row of @a A has a zero diagonal entry and a nonzero
     * off-diagonal entry, or if a row of @a A is zero and the entry of @a b is not.
     */
    Vector relax(const Matrix &A, const Vector &b, const Vector &initialGuess,
                 count maxIterations = std::numeric_limits<count>::max()) const override;

    /**
     * Utilizes Gauss-Seidel relaxations until the given number of @a maxIterations is reached or
     * the relative residual is below the tolerance specified in the constructor. The solver starts
     * with the zero vector.
     * @param A The square matrix.
     * @param b The right-hand-side, a column vector with the dimension of @a A.
     * @param maxIterations
     * @return The (approximate) solution to the system.
     * @throws std::invalid_argument and std::runtime_error as the overload with an initial guess.
     */
    Vector relax(const Matrix &A, const Vector &b,
                 count maxIterations = std::numeric_limits<count>::max()) const override;

private:
    /**
     * Throws if a row of @a A has a zero diagonal entry and Gauss-Seidel cannot keep its value.
     */
    static void checkZeroDiagonalRows(const Matrix &A, const Vector &b, const Vector &diagonal);
};

template <class Matrix>
void GaussSeidelRelaxation<Matrix>::checkZeroDiagonalRows(const Matrix &A, const Vector &b,
                                                          const Vector &diagonal) {
    for (index i = 0; i < diagonal.getDimension(); ++i) {
        if (diagonal[i] != 0.0) {
            continue;
        }
        bool hasOffDiagonalEntry = false;
        A.forNonZeroElementsInRow(i, [&](index column, double value) -> void {
            if (column != i && value != 0.0) {
                hasOffDiagonalEntry = true;
            }
        });
        if (hasOffDiagonalEntry) {
            throw std::runtime_error("GaussSeidelRelaxation::relax: zero diagonal entry in row "
                                     + std::to_string(i) + " that has off-diagonal entries");
        }
        if (b[i] != 0.0) {
            throw std::runtime_error("GaussSeidelRelaxation::relax: row " + std::to_string(i)
                                     + " of the matrix is zero but the right-hand side is not");
        }
    }
}

template <class Matrix>
Vector GaussSeidelRelaxation<Matrix>::relax(const Matrix &A, const Vector &b,
                                            const Vector &initialGuess,
                                            const count maxIterations) const {
    count iterations = 0;
    Vector x_old = initialGuess;
    Vector x_new = initialGuess;
    if (maxIterations == 0)
        return initialGuess;

    const count dimension = A.numberOfRows();
    if (A.numberOfColumns() != dimension) {
        throw std::invalid_argument("GaussSeidelRelaxation::relax: the matrix must be square");
    }
    if (b.getDimension() != dimension || initialGuess.getDimension() != dimension) {
        throw std::invalid_argument("GaussSeidelRelaxation::relax: b and initialGuess must have "
                                    "the dimension of the matrix");
    }
    if (b.isTransposed() || initialGuess.isTransposed()) {
        throw std::invalid_argument(
            "GaussSeidelRelaxation::relax: b and initialGuess must be column vectors");
    }

    const Vector diagonal = A.diagonal();
    checkZeroDiagonalRows(A, b, diagonal);
    // A zero right-hand side has no scale, so the residual is compared without one.
    const double bNorm = b.length();
    const double residualScale = bNorm == 0.0 ? 1.0 : bNorm;

    do {
        x_old = x_new;

        for (index i = 0; i < dimension; ++i) {
            // The row is zero and reads 0 = 0, which holds for every value of x[i].
            if (diagonal[i] == 0.0) {
                continue;
            }
            double sigma = 0.0;
            A.forNonZeroElementsInRow(i, [&](index column, double value) {
                if (column != i) {
                    sigma += value * x_new[column];
                }
            });

            x_new[i] = (b[i] - sigma) / diagonal[i];
        }

        iterations++;
    } while (iterations < maxIterations && (A * x_new - b).length() / residualScale > tolerance);

    return x_new;
}

template <class Matrix>
Vector GaussSeidelRelaxation<Matrix>::relax(const Matrix &A, const Vector &b,
                                            const count maxIterations) const {
    Vector x(b.getDimension());
    return relax(A, b, x, maxIterations);
}

} /* namespace NetworKit */

#endif // NETWORKIT_NUMERICS_GAUSS_SEIDEL_RELAXATION_HPP_
