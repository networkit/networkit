/*
 * StochasticBlockmodel.cpp
 *
 *  Created on: 13.08.2014
 *      Author: Christian Staudt
 */

#include <networkit/auxiliary/Random.hpp>
#include <networkit/generators/StochasticBlockmodel.hpp>

namespace NetworKit {

StochasticBlockmodel::StochasticBlockmodel(count n, count nBlocks,
                                           const std::vector<index> &membership,
                                           const std::vector<std::vector<double>> &affinity)
    : n(n), membership(membership), affinity(affinity) {

    std::string errorMessage = "affinity matrix must be of size nBlocks x nBlocks";
    if (affinity.size() != nBlocks) {
        throw std::runtime_error(errorMessage);
    }

    for (const auto &row : affinity) {
        if (row.size() != nBlocks) {
            throw std::runtime_error(errorMessage);
        }
    }

    if (membership.size() != n) {
        throw std::runtime_error("membership list must be of size nNodes");
    }
    // generate() asserted the membership range (debug-only); release builds
    // threw std::out_of_range from inside forNodePairs with a partially
    // built graph. Validate up front.
    for (const auto &m : membership) {
        if (m >= static_cast<index>(nBlocks)) {
            throw std::runtime_error("membership values must be in [0, nBlocks)");
        }
    }
}

Graph StochasticBlockmodel::generate() {
    Graph G(n);

    G.forNodePairs([&](node u, node v) {
        // ranges validated by the constructor
        index a = membership.at(u);
        index b = membership.at(v);
        double p = affinity.at(a).at(b);
        double r = Aux::Random::real();
        if (r <= p) {
            G.addEdge(u, v);
        }
    });
    return G;
}

} /* namespace NetworKit */
