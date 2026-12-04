/*
 * Conductance.cpp
 *
 *  Created on: 26.02.2014
 *      Author: Henning
 */

#include <algorithm>
#include <iterator>
#include <map>
#include <stdexcept>

#include <networkit/auxiliary/NumericTools.hpp>
#include <networkit/community/Conductance.hpp>
#include <networkit/community/EdgeCut.hpp>

namespace NetworKit {

double Conductance::getQuality(const Partition &zeta, const Graph &G) {
    if (zeta.numberOfSubsets() != 2) {
        throw std::invalid_argument(
            "Conductance::getQuality requires a partition with exactly two subsets");
    }

    // compute denominator; subset ids can be sparse, so index them in a map
    std::map<index, double> vol;
    G.forNodes([&](node v) -> void {
        if (zeta[v] == none) {
            throw std::invalid_argument(
                "Conductance::getQuality requires all nodes to be assigned to a subset");
        }
        vol[zeta[v]] += G.isWeighted() ? G.weightedDegree(v) : G.degree(v);
    });

    if (vol.size() != 2) {
        throw std::invalid_argument(
            "Conductance::getQuality requires both subsets to contain at least one node");
    }

    const double v0 = vol.begin()->second;
    const double v1 = std::next(vol.begin())->second;

    // check if 2-partition
    assert(Aux::NumericTools::equal(v0 + v1, 2 * G.totalEdgeWeight()));

    EdgeCut ec;
    return ec.getQuality(zeta, G) / std::min(v0, v1);
}

} /* namespace NetworKit */
