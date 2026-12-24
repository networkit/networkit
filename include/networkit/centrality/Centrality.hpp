/*
 * Centrality.hpp
 *
 *  Created on: 19.02.2014
 *      Author: Christian Staudt
 */

#ifndef NETWORKIT_CENTRALITY_CENTRALITY_HPP_
#define NETWORKIT_CENTRALITY_CENTRALITY_HPP_

#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Parallel.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * @ingroup centrality
 * Abstract base class for centrality measures, templated on the graph type.
 */
template <class GraphT>
class GenericCentrality : public Algorithm {
    using NodeT = typename GraphT::NodeT;

public:
    /**
     * Constructs the Centrality class for the given Graph @a G. If the centrality scores should be
     * normalized, then set @a normalized to @c true.
     *
     * @param G The graph.
     * @param normalized If set to @c true the scores are normalized in the interval [0,1].
     * @param computeEdgeCentrality		If true, compute also edge centralities (for algorithms
     * where this is applicable)
     */
    GenericCentrality(const GraphT &G, bool normalized = false, bool computeEdgeCentrality = false);

    /**
     * Computes centrality scores on the graph passed in constructor.
     */
    void run() override = 0;

    /**
     * Get a vector containing the centrality score for each node in the graph.
     *
     * Note: The size of the returned vector is equal to the upper node id bound of the graph.
     * The vector also contains scores for non-existing nodes. The score of a non-existing node
     * is implementation-defined (often 0).
     *
     * @return The centrality scores calculated by @ref run().
     */
    virtual const std::vector<double> &scores() const;

    /**
     * Get a vector containing the centrality score for each existing node in the graph.
     *
     * Note: This method creates a compact score vector, using additional memory.
     *
     * @return The centrality scores calculated by @ref run().
     */
    virtual std::vector<double> compactScores() const;

    /**
     * Get a vector containing the edge centrality score for each edge in the graph (where
     * applicable).
     *
     * Note: The size of the returned vector is equal to the upper edge id bound of the graph.
     * The vector also contains scores for non-existing edges. The score of a non-existing edges
     * is implementation-defined.
     *
     * @return The edge betweenness scores calculated by @ref run().
     */
    virtual std::vector<double> edgeScores();

    /**
     * Get a vector containing the edge centrality score for each existing edge in the graph (where
     * applicable).
     *
     * Note: This method creates a compact score vector, using additional memory for creation.
     *
     * @return The edge betweenness scores calculated by @ref run().
     */
    virtual std::vector<double> compactEdgeScores();

    /**
     * Get a vector of pairs sorted into descending order. Each pair contains a node and the
     * corresponding score calculated by @ref run().
     * @return A vector of pairs.
     */
    virtual std::vector<std::pair<NodeT, double>> ranking();

    /**
     * Get the centrality score of node @a v calculated by @ref run().
     *
     * @param v A node.
     * @return The betweenness score of node @a v.
     */
    virtual double score(NodeT v);

    /**
     * Get the theoretical maximum of centrality score in the given graph.
     *
     * @return The maximum centrality score.
     */
    virtual double maximum();

    /**
     * Compute the centralization of a network with respect to some centrality measure.

     * The centralization of any network is a measure of how central its most central
     * node is in relation to how central all the other nodes are.
     * Centralization measures then (a) calculate the sum in differences
     * in centrality between the most central node in a network and all other nodes;
     * and (b) divide this quantity by the theoretically largest such sum of
     * differences in any network of the same size.

     * @return centrality index
     */
    virtual double centralization();

protected:
    const GraphT &G;
    std::vector<double> scoreData;
    std::vector<double> edgeScoreData;
    bool normalized; // true if scores should be normalized in the interval [0,1]
    bool computeEdgeCentrality;
};

template <class GraphT>
GenericCentrality<GraphT>::GenericCentrality(const GraphT &G, bool normalized,
                                             bool computeEdgeCentrality)
    : G(G), normalized(normalized), computeEdgeCentrality(computeEdgeCentrality) {
    if (computeEdgeCentrality && !G.hasEdgeIds()) {
        throw std::runtime_error("For edge centralities to be computed, edges must "
                                 "be indexed first: call G.indexEdges()");
    }
}

template <class GraphT>
double GenericCentrality<GraphT>::score(NodeT v) {
    assureFinished();
    return scoreData.at(v);
}

template <class GraphT>
std::vector<std::pair<typename GraphT::NodeT, double>> GenericCentrality<GraphT>::ranking() {
    assureFinished();
    std::vector<std::pair<NodeT, double>> ranking;
    G.forNodes([&](NodeT v) -> void { ranking.emplace_back(v, scoreData[v]); });
    Aux::Parallel::sort(ranking.begin(), ranking.end(),
                        [](std::pair<NodeT, double> x, std::pair<NodeT, double> y) -> bool {
                            if (x.second == y.second) {
                                return x.first < y.first;
                            }
                            return x.second > y.second;
                        });
    return ranking;
}

template <class GraphT>
const std::vector<double> &GenericCentrality<GraphT>::scores() const {
    assureFinished();
    return scoreData;
}

template <class GraphT>
std::vector<double> GenericCentrality<GraphT>::compactScores() const {
    assureFinished();
    std::vector<double> compactScoreData;
    compactScoreData.reserve(G.numberOfNodes());
    G.forNodes([&](NodeT v) -> void { compactScoreData.push_back(scoreData[v]); });
    return compactScoreData;
}

template <class GraphT>
std::vector<double> GenericCentrality<GraphT>::edgeScores() {
    assureFinished();
    return edgeScoreData;
}

template <class GraphT>
std::vector<double> GenericCentrality<GraphT>::compactEdgeScores() {
    assureFinished();
    std::vector<double> compactEdgeScoreData;
    compactEdgeScoreData.reserve(G.numberOfEdges());
    G.forEdges([&](NodeT /*u*/, NodeT /*v*/, edgeid eid) -> void {
        compactEdgeScoreData.push_back(edgeScoreData[eid]);
    });
    return compactEdgeScoreData;
}

template <class GraphT>
double GenericCentrality<GraphT>::maximum() {
    throw std::runtime_error("Not implemented: Compute the maximum centrality "
                             "score in the respective centrality subclass.");
}

template <class GraphT>
double GenericCentrality<GraphT>::centralization() {
    assureFinished();
    double centerScore = 0.0;
    G.forNodes([&](NodeT v) -> void {
        if (scoreData[v] > centerScore) {
            centerScore = scoreData[v];
        }
    });
    INFO("center score: ", centerScore);
    const double maxScore = maximum();
    double diff1 = 0.0;
    double diff2 = 0.0;
    G.forNodes([&](NodeT v) -> void {
        diff1 += (centerScore - scoreData[v]);
        diff2 += (maxScore - scoreData[v]);
    });
    return diff1 / diff2;
}

extern template class GenericCentrality<Graph>;

using Centrality = GenericCentrality<Graph>;

} /* namespace NetworKit */

#endif // NETWORKIT_CENTRALITY_CENTRALITY_HPP_
