#ifndef NETWORKIT_CENTRALITY_PERCOLATION_CENTRALITY_HPP_
#define NETWORKIT_CENTRALITY_PERCOLATION_CENTRALITY_HPP_

#include <vector>

#include <networkit/centrality/Centrality.hpp>

namespace NetworKit {

/**
 * @ingroup centrality
 * Computes the source-weighted percolation centrality of Piraveenan, Prokopenko
 * and Hossain (2013), https://doi.org/10.1371/journal.pone.0053095.
 *
 * For each node v, sum the fraction of shortest paths from s to t through v
 * over ordered pairs of distinct nodes s and t excluding v. Each term is
 * weighted by the state of s divided by the sum of the states of all nodes
 * other than v. The result is normalized by dividing by n - 2, where n is the
 * number of nodes. Unreachable pairs contribute zero. Scores are zero when
 * n < 3 or when the sum excluding v is zero.
 *
 * On weighted graphs, the length of a path is the sum of its edge weights and
 * shortest paths are found with Dijkstra's algorithm, as in Betweenness. As
 * there, edge weights must be positive.
 *
 * For k nodes with positive states, an upper node ID bound z, and m edges, the
 * algorithm runs in O(z + k(z + m)) time on unweighted graphs and in
 * O(z + k(z + m) log z) time on weighted graphs.
 */
class PercolationCentrality final : public Centrality {
public:
    /**
     * @param G A graph, directed or undirected. If it is weighted, all edge
     * weights must be positive.
     * @param states Finite values in [0, 1], indexed by node ID. The vector
     * must have G.upperNodeIdBound() entries. Entries for deleted nodes are
     * ignored when computing scores.
     * @throws std::invalid_argument If the states have the wrong size or
     * contain an invalid value.
     */
    PercolationCentrality(const Graph &G, std::vector<double> states);

    /**
     * Computes percolation centrality scores on the graph passed in the
     * constructor.
     *
     * @throws std::invalid_argument If nodes were added to the graph after
     * construction, so that the states no longer have G.upperNodeIdBound()
     * entries.
     */
    void run() override;

    /**
     * Returns 1, the maximum possible score. The center of a star reaches it
     * when some leaf has a positive state.
     */
    double maximum() override;

private:
    std::vector<double> states;
};

} // namespace NetworKit

#endif // NETWORKIT_CENTRALITY_PERCOLATION_CENTRALITY_HPP_
