/*
 * EdgeScoreLinearizer.cpp
 *
 *  Created on: 18.11.2014
 *      Author: Michael Hamann
 */

#include <tuple>

#include <networkit/auxiliary/Parallel.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/edgescores/EdgeScoreLinearizer.hpp>

namespace NetworKit {

EdgeScoreLinearizer::EdgeScoreLinearizer(const Graph &G, const std::vector<double> &attribute,
                                         bool inverse)
    : EdgeScore<double>(G), attribute(&attribute), inverse(inverse) {}

void EdgeScoreLinearizer::run() {
    if (!G->hasEdgeIds()) {
        throw std::runtime_error("edges have not been indexed - call indexEdges first");
    }

    scoreData.resize(G->upperEdgeIdBound());

    // Special case for m = 1
    if (G->numberOfEdges() == 1) {
        G->forEdges([&](node, node, edgeid eid) { scoreData[eid] = 0.5; });
    } else {
        using edgeTuple = std::tuple<edgeweight, index, edgeid>;
        // Rank only existing edges: entries for deleted edge ids would shift the ranks.
        std::vector<edgeTuple> sorted;
        sorted.reserve(G->numberOfEdges());
        G->forEdges([&](node, node, edgeid eid) -> void {
            sorted.emplace_back((*attribute)[eid], Aux::Random::integer(), eid);
        });

        if (inverse) {
            Aux::Parallel::sort(sorted.begin(), sorted.end(), std::greater<edgeTuple>());
        } else {
            Aux::Parallel::sort(sorted.begin(), sorted.end());
        }

#pragma omp parallel for
        for (omp_index pos = 0; pos < static_cast<omp_index>(sorted.size()); ++pos) {
            // TODO maybe writing back to sorted and then sorting again by eid could be faster
            // (cache efficiency)?
            scoreData[std::get<2>(sorted[pos])] =
                static_cast<double>(pos) / static_cast<double>(G->numberOfEdges() - 1);
        }
    }

    hasRun = true;
}

} /* namespace NetworKit */
