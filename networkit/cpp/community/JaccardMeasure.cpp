/*
 * JaccardMeasure.cpp
 *
 *  Created on: 19.01.2013
 *      Author: Christian Staudt
 */

#include <stdexcept>

#include <networkit/community/JaccardMeasure.hpp>
#include <networkit/community/PartitionIntersection.hpp>

namespace NetworKit {

double JaccardMeasure::getDissimilarity(const Graph &G, const Partition &zeta,
                                        const Partition &eta) {
    // Partitions that leave nodes unassigned would be indexed with index::none; the
    // asserts below only fire in debug builds and are out-of-bounds in release builds.
    G.forNodes([&](node u) {
        if (!zeta.contains(u) || !eta.contains(u)) {
            throw std::invalid_argument(
                "JaccardMeasure: partitions must assign all nodes of the graph");
        }
    });

    Partition intersection = PartitionIntersection().calculate(zeta, eta);

    std::vector<count> size_zeta(zeta.upperBound(), 0);
    std::vector<count> size_eta(eta.upperBound(), 0);
    std::vector<count> size_intersection(intersection.upperBound(), 0);

    // precompute sizes for each cluster
    G.forNodes([&](node u) {
        index C = zeta[u];
        index D = eta[u];
        index I = intersection[u];
        // Unassigned nodes would index the size vectors at `none` (huge
        // out-of-bounds write); the asserts only fired in debug builds.
        if (C == none || D == none || I == none) {
            throw std::invalid_argument(
                "JaccardMeasure::getDissimilarity: all nodes must be assigned to a cluster in both partitions");
        }
        size_zeta[C] += 1;
        size_eta[D] += 1;
        size_intersection[I] += 1;
    });

    count sumIntersection = 0;
    for (count s : size_intersection) {
        sumIntersection += s * (s - 1) / 2;
    }

    count sumZeta = 0;
    for (count s : size_zeta) {
        sumZeta += s * (s - 1) / 2;
    }

    count sumEta = 0;
    for (count s : size_eta) {
        sumEta += s * (s - 1) / 2;
    }

    double n = G.numberOfNodes();

    // number of node pairs for which clusterings aggree
    count s11 = sumIntersection;
    // number of node pairs for which clusterings disagree
    double s00 = n * (n - 1) / 2 + sumIntersection - static_cast<double>(sumZeta + sumEta);

    double jaccard;
    double divisor = n * (n - 1) - 2.0 * s00;
    if (divisor > 0) {
        jaccard = 1.0 - ((2.0 * s11) / divisor);
    } else {
        jaccard = 0;
    }

    // assert range [0, 1]
    assert(jaccard <= 1.0);
    assert(jaccard >= 0.0);
    return jaccard;
}

} /* namespace NetworKit */
