/*
 * Conductance.cpp
 *
 *  Created on: 26.02.2014
 *      Author: Henning
 */

#include <map>
#include <stdexcept>

#include <networkit/auxiliary/NumericTools.hpp>
#include <networkit/community/Conductance.hpp>
#include <networkit/community/EdgeCut.hpp>

namespace NetworKit {

double Conductance::getQuality(const Partition &zeta, const Graph &G) {
    double cond = 0.0;
    double denom = 0.0;

    if (zeta.numberOfSubsets() != 2) {
        throw std::runtime_error(
            "Conductance::getQuality requires a partition with exactly two subsets");
    }

    if (G.isWeighted()) {
        // compute denominator; subset ids can be sparse, so index them in a map
        std::map<index, double> vol;

        G.forNodes([&](node v) {
            if (zeta[v] == none) {
                throw std::runtime_error(
                    "Conductance::getQuality requires all nodes to be assigned to a subset");
            }
            vol[zeta[v]] += G.weightedDegree(v);
        });

        if (vol.size() != 2) {
            throw std::runtime_error(
                "Conductance::getQuality requires both subsets to contain at least one node");
        }

        auto it = vol.begin();
        double v0 = (it++)->second;
        double v1 = it->second;

        // check if 2-partition
        assert(Aux::NumericTools::equal(v0 + v1, 2 * G.totalEdgeWeight()));

        denom = std::min(v0, v1);
    } else {
        // compute denominator; subset ids can be sparse, so index them in a map
        std::map<index, count> vol;

        G.forNodes([&](node v) {
            if (zeta[v] == none) {
                throw std::runtime_error(
                    "Conductance::getQuality requires all nodes to be assigned to a subset");
            }
            vol[zeta[v]] += G.degree(v);
        });

        if (vol.size() != 2) {
            throw std::runtime_error(
                "Conductance::getQuality requires both subsets to contain at least one node");
        }

        auto it = vol.begin();
        count v0 = (it++)->second;
        count v1 = it->second;

        // check if 2-partition
        assert(v0 + v1 == 2 * G.totalEdgeWeight());

        denom = (double)std::min(v0, v1);
    }

    EdgeCut ec;
    cond = (double)ec.getQuality(zeta, G) / denom;
    return cond;
}

} /* namespace NetworKit */
