/*
 * SelectiveCommunityDetector.cpp
 *
 *  Created on: 15.05.2013
 *      Author: cls, Yassine Marrakchi
 */

#include <stdexcept>
#include <string>

#include <networkit/scd/SelectiveCommunityDetector.hpp>

namespace NetworKit {

SelectiveCommunityDetector::SelectiveCommunityDetector(const Graph &g) : g(&g) {}

void SelectiveCommunityDetector::checkSeed(node seed) const {
    if (!g->hasNode(seed)) {
        throw std::invalid_argument("SelectiveCommunityDetector: seed " + std::to_string(seed)
                                    + " is not a node of the graph");
    }
}

void SelectiveCommunityDetector::checkSeeds(const std::set<node> &seeds) const {
    for (node seed : seeds) {
        checkSeed(seed);
    }
}

std::map<node, std::set<node>> SelectiveCommunityDetector::run(const std::set<node> &seeds) {
    checkSeeds(seeds);

    std::map<node, std::set<node>> result;

    for (node s : seeds) {
        result[s] = expandOneCommunity(s);
    }

    return result;
}

std::set<node> SelectiveCommunityDetector::expandOneCommunity(node s) {
    return expandOneCommunity(std::set<node>({s}));
}

} /* namespace NetworKit */
