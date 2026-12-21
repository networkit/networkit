/*
 * EdgeScoreNormalizer.hpp
 *
 *  Created on: 18.11.2014
 *      Author: Michael Hamann
 */

#ifndef NETWORKIT_EDGESCORES_EDGE_SCORE_NORMALIZER_HPP_
#define NETWORKIT_EDGESCORES_EDGE_SCORE_NORMALIZER_HPP_

#include <networkit/edgescores/EdgeScore.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * Maps an edge score linearly to the range [lower, upper]: the minimum score of the edges maps
 * to @a lower and the maximum to @a upper, or the other way round if inverted. If all edges
 * have the same score, every edge gets @a lower, or @a upper if inverted.
 */
template <typename A>
class EdgeScoreNormalizer final : public EdgeScore<double> {

public:
    /**
     * @param G The graph; its edges must be indexed.
     * @param score The score to normalize, indexed by edge id.
     * @param invert Map the minimum to @a upper and the maximum to @a lower.
     * @param lower Lower bound of the target range.
     * @param upper Upper bound of the target range.
     */
    EdgeScoreNormalizer(const Graph &G, const std::vector<A> &score, bool invert = false,
                        double lower = 0, double upper = 1.0);

    /**
     * @throws std::runtime_error if the edges of the graph are not indexed.
     * @throws std::invalid_argument if the score has fewer entries than the graph has edge ids.
     */
    void run() override;

private:
    const std::vector<A> *input;
    bool invert;
    double lower, upper;
};

} // namespace NetworKit

#endif // NETWORKIT_EDGESCORES_EDGE_SCORE_NORMALIZER_HPP_
