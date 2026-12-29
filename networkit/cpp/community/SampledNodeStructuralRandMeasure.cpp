/*
 * SampledNodeStructuralRandMeasure.cpp
 *
 *  Created on: 01.07.2013
 *      Author: cls
 */

#include <stdexcept>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/community/SampledNodeStructuralRandMeasure.hpp>

namespace NetworKit {

SampledNodeStructuralRandMeasure::SampledNodeStructuralRandMeasure(count maxSamples)
    : maxSamples(maxSamples) {}

double SampledNodeStructuralRandMeasure::getDissimilarity(const Graph &G, const Partition &first,
                                                          const Partition &second) {
    // The sampling loop draws distinct live node pairs; an empty graph,
    // out-of-range maxSamples, or partially assigned partitions make it read
    // out of bounds or spin (e.g. Graph(1): u != v never holds), so reject
    // them up front.
    if (G.numberOfNodes() == 0) {
        throw std::invalid_argument(
            "SampledNodeStructuralRandMeasure: the graph must have at least one node");
    }
    if (maxSamples <= 0 || maxSamples >= G.numberOfNodes()) {
        throw std::invalid_argument(
            "SampledNodeStructuralRandMeasure: maxSamples must be within (0, numberOfNodes)");
    }
    if (first.numberOfElements() < G.upperNodeIdBound()
        || second.numberOfElements() < G.upperNodeIdBound()) {
        throw std::invalid_argument(
            "SampledNodeStructuralRandMeasure: partitions must cover all node ids");
    }
    G.forNodes([&](node u) {
        if (first[u] == none || second[u] == none) {
            throw std::invalid_argument(
                "SampledNodeStructuralRandMeasure: partitions must assign all nodes");
        }
    });

    double n11 = 0; // number of node pairs for which clusterings agree
    double n00 = 0; // number of node pairs for which clusterings disagree

    count nSamples = 0;

    index z = G.upperNodeIdBound();

    // Bound the attempts so pathological sparsity (many-hole graphs) fails
    // with a clear error instead of spinning forever.
    const count maxAttempts = 10000 + 1000 * maxSamples;
    count attempts = 0;
    while (nSamples < maxSamples) {
        if (++attempts > maxAttempts) {
            throw std::runtime_error("SampledNodeStructuralRandMeasure: sampling failed to draw "
                                     "enough valid node pairs");
        }
        node u = Aux::Random::integer(z);
        node v = Aux::Random::integer(z);
        if (u != v) {                           // nodes should be distinct
            if (G.hasNode(u) && G.hasNode(v)) { // nodes should exist in the graph
                if ((first[u] == first[v]) && (second[u] == second[v])) {
                    n11 += 1;
                } else if ((first[u] != first[v]) && (second[u] != second[v])) {
                    n00 += 1;
                }
                nSamples += 1;
            }
        }
    }

    DEBUG("n11 = ", n11, " n00 = ", n00, " nSamples = ", nSamples);

    double dis = 1.0 - ((n00 + n11) / static_cast<double>(nSamples));
    return dis;
}

} /* namespace NetworKit */
