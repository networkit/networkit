/*
 * AlgebraicBFS.hpp
 *
 *  Created on: Jun 7, 2016
 *      Author: Michael Wegner (michael.wegner@student.kit.edu)
 */

#ifndef NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_BFS_HPP_
#define NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_BFS_HPP_

#include <stdexcept>

#include <networkit/algebraic/GraphBLAS.hpp>
#include <networkit/algebraic/Vector.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * @ingroup algebraic
 * Implementation of Breadth-First-Search using the GraphBLAS interface.
 */
template <class Matrix>
class AlgebraicBFS : public Algorithm {
public:
    /**
     * Constructs an instance of the AlgebraicBFS algorithm for the given Graph @a graph and the
     * given @a source node.
     * @param graph
     * @param source
     * @throws std::invalid_argument if @a source is not in the graph.
     */
    AlgebraicBFS(const Graph &graph, node source)
        : At(Matrix::adjacencyMatrix(graph, MinPlusSemiring::zero()).transpose()), source(source) {
        if (!graph.hasNode(source)) {
            // run() writes distances[source] unchecked otherwise
            throw std::invalid_argument("AlgebraicBFS: source node not in the graph");
        }
    }

    /**
     * Runs a bfs using the GraphBLAS interface from the source node.
     */
    void run();

    /**
     * Returns the distance from the source to node @a v.
     * @param v
     * @throws std::invalid_argument if @a v is not in
     * 0..numberOfRows()-1.
     */
    double distance(node v) const {
        assureFinished();
        // Valid indices are 0..numberOfRows()-1; v == numberOfRows must be
        // rejected too, in every build mode.
        if (v >= static_cast<node>(At.numberOfRows())) {
            throw std::invalid_argument("AlgebraicBFS: node index out of range");
        }
        return distances[v];
    }

private:
    Matrix At;
    node source;
    Vector distances;
};

template <class Matrix>
void AlgebraicBFS<Matrix>::run() {
    count n = At.numberOfRows();
    distances = Vector(n, std::numeric_limits<double>::infinity());
    distances[source] = 0;

    Vector oldDist;
    do {
        oldDist = distances;
        GraphBLAS::MxV<MinPlusSemiring>(At, distances, distances);
    } while (oldDist != distances);

    hasRun = true;
}

} /* namespace NetworKit */

#endif // NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_BFS_HPP_
