/*
 * AlgebraicBellmanFord.hpp
 *
 *  Created on: Jun 6, 2016
 *      Author: Michael Wegner (michael.wegner@student.kit.edu)
 */

#ifndef NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_BELLMAN_FORD_HPP_
#define NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_BELLMAN_FORD_HPP_

#include <cassert>
#include <stdexcept>

#include <networkit/algebraic/GraphBLAS.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * @ingroup algebraic
 * Implementation of the Bellman-Ford algorithm using the GraphBLAS interface.
 */
template <class Matrix>
class AlgebraicBellmanFord : public Algorithm {
public:
    /**
     * Construct an instance of the BellmanFord algorithm for the Graph @a graph and the given @a
     * source node.
     * @param graph
     * @param source
     * @throws std::invalid_argument if @a source is not in the graph.
     */
    AlgebraicBellmanFord(const Graph &graph, node source)
        : At(Matrix::adjacencyMatrix(graph, MinPlusSemiring::zero()).transpose()), source(source),
          negCycle(false) {
        if (!graph.hasNode(source)) {
            throw std::invalid_argument("AlgebraicBellmanFord: source node not in the graph");
        }
    }

    /** Default destructor */
    ~AlgebraicBellmanFord() = default;

    /**
     * Compute the shortest path from the source to all other nodes.
     */
    void run();

    /**
     * Returns the distance from the source node to @a t.
     * @param  t Target node.
     * @return The distance from source to target node @a t.
     * @throws std::invalid_argument if @a t is not in
     * 0..numberOfRows()-1.
     */
    inline edgeweight distance(node t) const {
        // Valid indices are 0..numberOfRows()-1, in every build mode.
        if (t >= static_cast<node>(At.numberOfRows())) {
            throw std::invalid_argument("AlgebraicBellmanFord: node index out of range");
        }
        assureFinished();
        return distances[t];
    }

    /**
     * @return True if there is a negative cycle present in the graph, otherwise false.
     */
    inline bool hasNegativeCycle() const {
        assureFinished();
        return negCycle;
    }

private:
    const Matrix At;
    node source;
    Vector distances;
    bool negCycle;
};

template <class Matrix>
void AlgebraicBellmanFord<Matrix>::run() {
    count n = At.numberOfRows();
    distances = Vector(n, std::numeric_limits<double>::infinity());
    distances[source] = 0;

    for (index k = 1; k < n; ++k) {
        GraphBLAS::MxV<MinPlusSemiring>(At, distances, distances);
    }

    Vector oldDist = distances;
    GraphBLAS::MxV<MinPlusSemiring>(At, distances, distances);
    negCycle = (oldDist != distances);
    hasRun = true;
}

} /* namespace NetworKit */

#endif // NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_BELLMAN_FORD_HPP_
