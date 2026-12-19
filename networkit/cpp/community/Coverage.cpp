/*
 * Coverage.cpp
 *
 *  Created on: 02.02.2013
 *      Author: Christian Staudt
 */

#include <networkit/auxiliary/Log.hpp>
#include <networkit/community/Coverage.hpp>

namespace NetworKit {

double Coverage::getQuality(const Partition &zeta, const Graph &G) {

    // term $\frac{\sum_{C \in \zeta} \sum_{ e \in E(C) } \omega(e)}{\sum_{e \in E} \omega(e)}$
    double cov = 0.0;
    double totalEdgeWeight = G.totalEdgeWeight(); // add edge weight
    TRACE("total edge weight = ", totalEdgeWeight);

    if (totalEdgeWeight == 0.0) {
        throw std::invalid_argument(
            "Coverage is undefined for graphs without edges (including self-loops).");
    }

    // Unassigned nodes and subset ids at or above the upper bound (e.g., set via operator[]
    // without updating it) would index intraEdgeWeight out of bounds below.
    G.forNodes([&zeta](node u) -> void {
        if (!zeta.contains(u)) {
            throw std::invalid_argument(
                "Coverage is undefined for partitions that do not assign all nodes.");
        }
        if (zeta[u] >= zeta.upperBound()) {
            throw std::invalid_argument(
                "Coverage requires all subset ids to be below the partition's upper bound.");
        }
    });

    // cluster -> weight of its internal edges
    std::vector<double> intraEdgeWeight(zeta.upperBound(), 0.0);

    // compute intra-cluster edge weights per cluster
    // TODO: Make parallel, protect intraEdgeWeight[c]
    G.forEdges([&](node u, node v, edgeweight ew) {
        assert(u < zeta.numberOfElements());
        assert(v < zeta.numberOfElements());
        index c = zeta[u];
        index d = zeta[v];
        if (c == d) {
#ifdef DEBUG
            if ((c >= zeta.upperBound()) || (c < zeta.lowerBound())) {
                ERROR("c=", c, " = zeta(", u, ") is larger than upper bound: ", zeta.upperBound());
            }
#endif
            assert((zeta.lowerBound()) <= c && (c < zeta.upperBound()));
            intraEdgeWeight[c] += ew;
        } // else ignore edge
    });

    double intraEdgeWeightSum = 0.0; //!< term $\sum_{C \in \zeta} \sum_{ e \in E(C) } \omega(e)$
#pragma omp parallel for reduction(+ : intraEdgeWeightSum)
    for (omp_index c = static_cast<omp_index>(zeta.lowerBound());
         c < static_cast<omp_index>(zeta.upperBound()); ++c) {
        intraEdgeWeightSum += intraEdgeWeight[c];
    }
    TRACE("total intra-cluster edge weight = ", intraEdgeWeightSum);

    cov = intraEdgeWeightSum / totalEdgeWeight;
    DEBUG("coverage = ", cov);

    assert(cov <= 1.0);
    assert(cov >= 0.0);
    return cov;
}

} /* namespace NetworKit */
