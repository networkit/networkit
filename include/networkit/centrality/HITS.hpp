#ifndef NETWORKIT_CENTRALITY_HITS_HPP_
#define NETWORKIT_CENTRALITY_HITS_HPP_

#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/centrality/Centrality.hpp>

namespace NetworKit {

/**
 * @ingroup centrality
 * Computes the hub and authority scores of the HITS algorithm from "Authoritative sources in a
 * hyperlinked environment" by J. Kleinberg (1999). A node is a good authority if good hubs point
 * to it, and a good hub if it points to good authorities. Edge weights multiply the contribution
 * of an edge.
 *
 * Both score vectors have Euclidean norm 1, unless the graph has no edges, in which case all scores
 * are 0. On connected, undirected, non-bipartite graphs hub and authority scores coincide; on
 * bipartite graphs they may differ.
 */
template <class GraphT>
class HITS final : public GenericCentrality<GraphT> {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

public:
    /**
     * Constructs the HITS class for the Graph @a G.
     *
     * @param[in] G Graph to be processed.
     * @param[in] tol Error tolerance: the algorithm stops when the Euclidean distance between the
     * scores of two consecutive iterations is at most @a tol. Must be positive.
     * @param[in] maxIterations Maximum number of iterations. Must be positive.
     */
    HITS(const GraphT &G, double tol = 1e-8, count maxIterations = 1000);

    /**
     * Computes the hub and authority scores of the graph passed in the constructor.
     */
    void run() override;

    /**
     * Returns the maximum possible score, reached by a node that holds the whole Euclidean norm.
     */
    double maximum() override { return 1.; }

    /**
     * Returns the authority score of each node, same as scores().
     *
     * @return Authority scores indexed by node id.
     */
    const std::vector<double> &authorityScores() const { return this->scores(); }

    /**
     * Returns the hub score of each node.
     *
     * @return Hub scores indexed by node id.
     */
    const std::vector<double> &hubScores() const {
        this->assureFinished();
        return hubData;
    }

    /**
     * Returns the number of iterations performed by the algorithm.
     *
     * @return Number of iterations performed by the algorithm.
     */
    count numberOfIterations() const {
        this->assureFinished();
        return iterations;
    }

private:
    double tol;
    count maxIterations;
    count iterations = 0;
    std::vector<double> hubData;
};

template <class GraphT>
HITS<GraphT>::HITS(const GraphT &G, double tol, count maxIterations)
    : GenericCentrality<GraphT>(G), tol(tol), maxIterations(maxIterations) {
    if (!(tol > 0)) {
        throw std::invalid_argument("Error: tol must be positive.");
    }
    if (maxIterations == 0) {
        throw std::invalid_argument("Error: maxIterations must be positive.");
    }
}

template <class GraphT>
void HITS<GraphT>::run() {
    Aux::SignalHandler handler;
    const GraphT &graph = this->G;
    std::vector<double> &authorityData = this->scoreData;
    const count numNodes = graph.numberOfNodes();
    const index nodeBound = graph.upperNodeIdBound();

    authorityData.assign(nodeBound, 0.);
    hubData.assign(nodeBound, 0.);
    iterations = 0;

    if (numNodes == 0) {
        this->hasRun = true;
        return;
    }

    const double initialScore = 1. / std::sqrt(static_cast<double>(numNodes));
    graph.parallelForNodes([&](NodeT u) -> void {
        authorityData[u] = initialScore;
        hubData[u] = initialScore;
    });
    std::vector<double> nextAuthority(nodeBound), nextHub(nodeBound);

    const auto normalize = [&](std::vector<double> &values) -> void {
        const double norm = std::sqrt(
            graph.parallelSumForNodes([&](NodeT u) -> double { return values[u] * values[u]; }));
        if (norm > 0) {
            graph.parallelForNodes([&](NodeT u) -> void { values[u] /= norm; });
        }
    };

    double distance;
    do {
        handler.assureRunning();

        graph.balancedParallelForNodes([&](NodeT u) -> void {
            nextAuthority[u] = 0.;
            graph.forInEdgesOf(u, [&](NodeT, NodeT v, EdgeWeightT weight) -> void {
                nextAuthority[u] += static_cast<double>(weight) * hubData[v];
            });
        });
        normalize(nextAuthority);

        graph.balancedParallelForNodes([&](NodeT u) -> void {
            nextHub[u] = 0.;
            graph.forEdgesOf(u, [&](NodeT, NodeT v, EdgeWeightT weight) -> void {
                nextHub[u] += static_cast<double>(weight) * nextAuthority[v];
            });
        });
        normalize(nextHub);

        distance = std::sqrt(graph.parallelSumForNodes([&](NodeT u) -> double {
            const double authorityDiff = nextAuthority[u] - authorityData[u];
            const double hubDiff = nextHub[u] - hubData[u];
            return authorityDiff * authorityDiff + hubDiff * hubDiff;
        }));

        std::swap(authorityData, nextAuthority);
        std::swap(hubData, nextHub);
        ++iterations;
    } while (distance > tol && iterations < maxIterations);

    this->hasRun = true;
}

} /* namespace NetworKit */

#endif // NETWORKIT_CENTRALITY_HITS_HPP_
