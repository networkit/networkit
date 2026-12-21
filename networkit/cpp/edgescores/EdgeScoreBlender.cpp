/*
 * EdgeScoreBlender.cpp
 *
 *  Created on: 18.11.2014
 *      Author: Michael Hamann
 */

#include <stdexcept>

#include <networkit/edgescores/EdgeScoreBlender.hpp>

namespace NetworKit {

EdgeScoreBlender::EdgeScoreBlender(const Graph &G, const std::vector<double> &attribute0,
                                   const std::vector<double> &attribute1,
                                   const std::vector<bool> &selection)
    : EdgeScore(G), attribute0(&attribute0), attribute1(&attribute1), selection(&selection) {}

void EdgeScoreBlender::run() {
    if (!G->hasEdgeIds()) {
        throw std::runtime_error("edges have not been indexed - call indexEdges first");
    }
    const count edgeIdBound = G->upperEdgeIdBound();
    if (attribute0->size() < edgeIdBound || attribute1->size() < edgeIdBound
        || selection->size() < edgeIdBound) {
        throw std::invalid_argument("EdgeScoreBlender: an input has fewer entries than the graph "
                                    "has edge ids");
    }

    scoreData.resize(edgeIdBound);

    G->parallelForEdges([&](node, node, edgeid eid) {
        scoreData[eid] = ((*selection)[eid] ? (*attribute1)[eid] : (*attribute0)[eid]);
    });

    hasRun = true;
}

} /* namespace NetworKit */
