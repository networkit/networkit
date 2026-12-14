/*
 * SampledGraphStructuralRandMeasure.cpp
 *
 *  Created on: 01.07.2013
 *      Author: cls
 */

#include <stdexcept>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/community/SampledGraphStructuralRandMeasure.hpp>

namespace NetworKit {

SampledGraphStructuralRandMeasure::SampledGraphStructuralRandMeasure(count maxSamples)
    : maxSamples(maxSamples) {}

double SampledGraphStructuralRandMeasure::getDissimilarity(const Graph &G, const Partition &first,
                                                           const Partition &second) {
    // was debug-only asserts; release builds proceeded into
    // Aux::Random::integer(z - 1) with z <= 1 (UB) or spun forever in the
    // uncapped sampling loop (edgeless graphs never satisfy degree(u) > 0).
    if (G.numberOfNodes() == 0) {
        throw std::invalid_argument(
            "SampledGraphStructuralRandMeasure: the graph must have at least one node");
    }
    if (maxSamples <= 0 || maxSamples >= G.numberOfEdges()) {
        throw std::invalid_argument(
            "SampledGraphStructuralRandMeasure: maxSamples must be within (0, numberOfEdges)");
    }
    if (first.numberOfElements() < G.upperNodeIdBound() ||
        second.numberOfElements() < G.upperNodeIdBound()) {
        throw std::invalid_argument(
            "SampledGraphStructuralRandMeasure: partitions must cover all node ids");
    }
    G.forNodes([&](node u) {
        if (first[u] == none || second[u] == none) {
            throw std::invalid_argument(
                "SampledGraphStructuralRandMeasure: partitions must assign all nodes");
        }
    });

    double e11 = 0.0; // number of node pairs for which clusterings agree
    double e00 = 0.0; // number of node pairs for which clusterings disagree

    count nSamples = 0;

    index z = G.upperNodeIdBound();

    // Bound the attempts so pathological sparsity (many-hole graphs) fails
    // with a clear error instead of spinning forever.
    const count maxAttempts = 10000 + 1000 * maxSamples;
    count attempts = 0;
    while (nSamples < maxSamples) {
        if (++attempts > maxAttempts) {
            throw std::runtime_error(
                "SampledGraphStructuralRandMeasure: sampling failed to draw "
                "enough valid edges");
        }
        node u = Aux::Random::integer(z - 1);
        if (G.hasNode(u) && (G.degree(u) > 0)) {
            std::vector<node> neighbors(G.neighborRange(u).begin(), G.neighborRange(u).end());
            index i = Aux::Random::integer(neighbors.size() - 1);
            node v = neighbors.at(i);
            assert(G.hasEdge(u, v));
            if ((first[u] == first[v]) && (second[u] == second[v])) {
                e11 += 1;
            } else if ((first[u] != first[v]) && (second[u] != second[v])) {
                e00 += 1;
            }
            nSamples += 1;
        }
    }

    DEBUG("e11 = ", e11, " e00 = ", e00, " nSamples = ", nSamples);

    double dis = 1.0 - ((e00 + e11) / static_cast<double>(nSamples));
    return dis;
}

} /* namespace NetworKit */
