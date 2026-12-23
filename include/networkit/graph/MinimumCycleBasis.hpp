#ifndef NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_HPP_
#define NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_HPP_

#include <compare>
#include <cstddef>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/GraphConcepts.hpp>

namespace NetworKit {

/**
 * @ingroup graph
 * Computes a minimum cycle basis of an undirected graph: cycles of minimum total weight such that
 * every cycle of the graph is the symmetric difference of some of them. A graph with n nodes, m
 * edges and c connected components has m - n + c of them.
 *
 * The candidates are the cycles of J. D. Horton, "A polynomial-time algorithm to find the shortest
 * cycle basis of a graph" (1987): a shortest-path tree from every node, closed by an edge between
 * two of its branches. They are scanned by increasing weight, and a candidate joins the basis if it
 * is linearly independent of the cycles already in it. This is tested with the witness vectors of
 * J. C. de Pina, "Applications of shortest path methods" (1995), a combination studied by K.
 * Mehlhorn and D. Michail, "Implementing minimum cycle basis algorithms" (2007).
 *
 * The trees are computed in parallel, and the result does not depend on the number of threads. All
 * trees are stored, which takes Θ(n²) memory, and the witnesses take N² bits for a basis of N
 * cycles. Each node contributes a candidate for every edge between two branches of its tree, so the
 * algorithm suits sparse graphs. A graph without cycles needs neither trees nor witnesses.
 *
 * Unweighted graphs are treated as having unit weights, so that the basis has the fewest edges.
 * Every self-loop is a cycle of the basis. Parallel edges are not supported: an indexed graph does
 * not give them distinct ids at both of their endpoints.
 *
 * @tparam GraphT The type of the input graph.
 */
template <class GraphT>
class MinimumCycleBasis final : public Algorithm {

public:
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    // The type of sums of edge weights, such as the weight of a cycle.
    using WeightSumT = NetworKit::WeightSumT<EdgeWeightT>;

    /**
     * Constructs the algorithm for the Graph @a G.
     *
     * @param[in] G An undirected graph without parallel edges, whose edge weights are positive and
     * finite.
     * @throws std::runtime_error if @a G is directed, has parallel edges, or has an edge weight
     * that is not positive or not finite.
     */
    explicit MinimumCycleBasis(const GraphT &G);

    /**
     * Computes the basis for the graph passed in the constructor.
     *
     * @throws std::runtime_error if a sum of floating-point edge weights overflows.
     */
    void run() override;

    /**
     * Returns the cycles of the basis. A cycle is the sequence of its nodes: consecutive nodes are
     * adjacent, and so are the last and the first one.
     *
     * @return The cycles of the basis.
     */
    const std::vector<std::vector<NodeT>> &getCycles() const {
        assureFinished();
        return cycles;
    }

    /**
     * Returns the total weight of the basis.
     *
     * @return The sum of the weights of the edges of all cycles.
     */
    WeightSumT getTotalWeight() const {
        assureFinished();
        return totalWeight;
    }

private:
    // The cycle that the edge closes in the shortest-path tree of the root. Candidates are sorted
    // by weight, ties are broken by root and edge.
    struct Candidate {
        WeightSumT weight;
        NodeT root;
        edgeid edge;

        auto operator<=>(const Candidate &) const = default;
    };

    // The shortest-path trees of all roots.
    struct Trees;

    // The witness vectors of de Pina, which tell whether a cycle is independent of the basis.
    class Witnesses;

    const GraphT *G;
    std::vector<std::vector<NodeT>> cycles;
    WeightSumT totalWeight = 0;

    // Adds the self-loops to the basis. Fills coordinate, which holds for every edge outside of a
    // spanning forest its index among these edges, and none for the other edges. Returns the number
    // of these edges, which is the number of cycles that the basis needs besides the self-loops.
    std::size_t computeCoordinates(const GraphT &graph, std::vector<index> &coordinate);

    // Computes the tree of every root and returns the sorted candidates.
    static std::vector<Candidate> computeCandidates(const GraphT &graph, Trees &trees);
};

} /* namespace NetworKit */

#include <networkit/graph/MinimumCycleBasisImpl.hpp>

#endif // NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_HPP_
