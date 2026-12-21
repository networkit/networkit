/*
 * EdgeScoreBlender.hpp
 *
 *  Created on: 18.11.2014
 *      Author: Michael Hamann
 */

#ifndef NETWORKIT_EDGESCORES_EDGE_SCORE_BLENDER_HPP_
#define NETWORKIT_EDGESCORES_EDGE_SCORE_BLENDER_HPP_

#include <networkit/edgescores/EdgeScore.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * Takes the score of each edge from one of two attributes, chosen by a third one.
 */
class EdgeScoreBlender final : public EdgeScore<double> {

public:
    /**
     * @param G The graph; its edges must be indexed.
     * @param attribute0 The score of the edges whose entry in @a selection is false.
     * @param attribute1 The score of the edges whose entry in @a selection is true.
     * @param selection Chooses the attribute of each edge.
     */
    EdgeScoreBlender(const Graph &G, const std::vector<double> &attribute0,
                     const std::vector<double> &attribute1, const std::vector<bool> &selection);

    /**
     * @throws std::runtime_error if the edges of the graph are not indexed.
     * @throws std::invalid_argument if an input has fewer entries than the graph has edge ids.
     */
    void run() override;

private:
    const std::vector<double> *attribute0, *attribute1;
    const std::vector<bool> *selection;
};

} // namespace NetworKit

#endif // NETWORKIT_EDGESCORES_EDGE_SCORE_BLENDER_HPP_
