/*
 * AlgebraicMatchingCoarsening.hpp
 *
 *  Created on: Jul 12, 2016
 *      Author: Michael Wegner (michael.wegner@student.kit.edu)
 */

#ifndef NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_MATCHING_COARSENING_HPP_
#define NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_MATCHING_COARSENING_HPP_

#include <stdexcept>

#include <networkit/algebraic/AlgebraicGlobals.hpp>
#include <networkit/coarsening/GraphCoarsening.hpp>
#include <networkit/matching/Matching.hpp>

namespace NetworKit {

/**
 * @ingroup algebraic
 * Implements an algebraic version of the MatchingCoarsening algorithm by computing a projection
 * matrix from fine to coarse.
 */
template <class Matrix>
class AlgebraicMatchingCoarsening final : public GraphCoarsening {
public:
    /**
     * Constructs an instance of AlgebraicMatchingCoarsening for the given Graph @a graph and the
     * corresponding Matching @a matching. If @a noSelfLoops is set to true (false by default), no
     * self-loops are created during the coarsening.
     * @param graph
     * @param matching
     * @param noSelfLoops
     * @throws std::invalid_argument if the matching references a node
     * that is not in the graph.
     */
    AlgebraicMatchingCoarsening(const Graph &graph, const Matching &matching,
                                bool noSelfLoops = false);

    /**
     * Computes the coarsening for the graph using the given matching.
     */
    void run() override;

private:
    Matrix A; // adjacency matrix of the graph
    Matrix P; // projection matrix
    bool noSelfLoops;
};

template <class Matrix>
AlgebraicMatchingCoarsening<Matrix>::AlgebraicMatchingCoarsening(const Graph &graph,
                                                                 const Matching &matching,
                                                                 bool noSelfLoops)
    : GraphCoarsening(graph), A(Matrix::adjacencyMatrix(graph)), noSelfLoops(noSelfLoops) {
    if (G->isDirected())
        throw std::runtime_error("Only defined for undirected graphs.");
    // nodeMapping/triplets are indexed by node id — on graphs with deleted
    // nodes live ids reach upperNodeIdBound()-1 — and P must match the
    // dimensions of A = adjacencyMatrix(graph), which is upperNodeIdBound()-
    // sized; sizing them by numberOfNodes() would be an out-of-bounds write
    // and a P^T*A*P dimension mismatch.
    nodeMapping.resize(graph.upperNodeIdBound());
    std::vector<Triplet> triplets;
    triplets.reserve(graph.numberOfNodes());

    count numCoarse = graph.numberOfNodes() - matching.size(graph);
    index idx = 0;
    graph.forNodes([&](node u) {
        index mate = matching.mate(u);
        if (mate != none && !G->hasNode(mate)) {
            throw std::invalid_argument("AlgebraicMatchingCoarsening: matching references a node "
                                        "that is not in the graph");
        }
        if ((mate == none) || (u < mate)) {
            // vertex u is carried over to the new level
            nodeMapping[u] = idx;
            ++idx;
        } else {
            // vertex u is not carried over, receives ID of mate
            nodeMapping[u] = nodeMapping[mate];
        }

        triplets.push_back({u, nodeMapping[u], 1});
    });

    P = Matrix(graph.upperNodeIdBound(), numCoarse, triplets); // fine x coarse
}

template <class Matrix>
void AlgebraicMatchingCoarsening<Matrix>::run() {
    Matrix coarseAdj =
        P.transpose() * A
        * P; // Matrix::mTmMultiply performs worse due to high sparsity of P (nnz = n)

    Gcoarsened = Graph(coarseAdj.numberOfRows(), true);
    coarseAdj.forNonZeroElementsInRowOrder([&](node u, node v, edgeweight weight) {
        if (u == v && !noSelfLoops) {
            Gcoarsened.addEdge(u, v, weight / 2.0);
        } else if (u < v) {
            Gcoarsened.addEdge(u, v, weight);
        }
    });

    hasRun = true;
}

} /* namespace NetworKit */

#endif // NETWORKIT_ALGEBRAIC_ALGORITHMS_ALGEBRAIC_MATCHING_COARSENING_HPP_
