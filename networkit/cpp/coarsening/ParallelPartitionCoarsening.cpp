/*
 * ParallelPartitionCoarsening.cpp
 *
 *  Created on: 28.01.2014
 *      Author: cls
 */

#include <algorithm>
#include <atomic>
#include <numeric>
#include <utility>

#include <networkit/coarsening/ParallelPartitionCoarsening.hpp>
#include <networkit/graph/GraphBuilder.hpp>

namespace NetworKit {

ParallelPartitionCoarsening::ParallelPartitionCoarsening(const Graph &G, const Partition &zeta,
                                                         bool parallel)
    : GraphCoarsening(G), zeta(zeta), parallel(parallel) {}

void ParallelPartitionCoarsening::run() {
    Partition nodeToSuperNode = zeta;
    nodeToSuperNode.compact((zeta.upperBound() <= G->upperNodeIdBound()));
    index numParts = nodeToSuperNode.upperBound();

    // sort fine vertices by coarse vertices
    std::vector<index> partBegin(numParts + 2, 0);
    std::vector<node> nodesSortedByPart(G->numberOfNodes());
    G->forNodes([&](const node u) { partBegin[nodeToSuperNode[u] + 2]++; });
    std::partial_sum(partBegin.begin(), partBegin.end(), partBegin.begin());
    G->forNodes([&](const node u) { nodesSortedByPart[partBegin[nodeToSuperNode[u] + 1]++] = u; });

    const bool directed = G->isDirected();
    Gcoarsened = Graph(numParts, true, directed);
    std::vector<index> incomingOffsets(directed ? numParts + 1 : 0, 0);

    auto aggregateEdgeWeights = [&](node su, count &numEdges, count &numSelfLoops,
                                    std::vector<edgeweight> &incidentPartWeights,
                                    std::vector<node> &incidentParts,
                                    std::vector<bool> &incidentPartSeen) {
        auto aggregateEdge = [&](node v, edgeweight ew) {
            const node sv = nodeToSuperNode[v];
            // Track presence separately: a zero weight is still an edge.
            if (!incidentPartSeen[sv]) {
                incidentPartSeen[sv] = true;
                incidentParts.push_back(sv);
            }
            incidentPartWeights[sv] += ew;
        };

        for (index i = partBegin[su]; i < partBegin[su + 1]; ++i) {
            node u = nodesSortedByPart[i];
            G->forNeighborsOf(u, [&](node v, edgeweight ew) {
                const node sv = nodeToSuperNode[v];
                if (directed || sv != su || u >= v) {
                    aggregateEdge(v, ew);
                }
            });
        }

        numEdges += incidentParts.size();
        if (incidentPartSeen[su]) {
            numSelfLoops += 1;
            numEdges -= 1;
        }

        if (directed) {
            Gcoarsened.preallocateDirectedOutEdges(su, incidentParts.size());
        } else {
            Gcoarsened.preallocateUndirected(su, incidentParts.size());
        }
        for (node sv : incidentParts) {
            if (directed) {
                Gcoarsened.addPartialOutEdge(unsafe, su, sv, incidentPartWeights[sv]);
                if (parallel) {
#pragma omp atomic
                    incomingOffsets[sv + 1]++;
                } else {
                    incomingOffsets[sv + 1]++;
                }
            } else {
                Gcoarsened.addPartialEdge(unsafe, su, sv, incidentPartWeights[sv]);
            }
            incidentPartSeen[sv] = false;
            incidentPartWeights[sv] = 0.0;
        }
        incidentParts.clear();
    };

    count numEdges = 0;
    count numSelfLoops = 0;
    if (!parallel) {
        // The code has duplication because even the overhead of opening the parallel section was
        // too much if used on lots of very small graphs, as in Ego-Splitting for example
        std::vector<edgeweight> incidentPartWeights(numParts, 0.0);
        std::vector<node> incidentParts;
        incidentParts.reserve(numParts);
        std::vector<bool> incidentPartSeen(numParts, false);
        for (node su = 0; su < numParts; ++su) {
            aggregateEdgeWeights(su, numEdges, numSelfLoops, incidentPartWeights, incidentParts,
                                 incidentPartSeen);
        }
    } else {
#pragma omp parallel
        {
            std::vector<edgeweight> incidentPartWeights(numParts, 0.0);
            std::vector<node> incidentParts;
            incidentParts.reserve(numParts);
            std::vector<bool> incidentPartSeen(numParts, false);

            count localEdges = 0;
            count localSelfLoops = 0;

#pragma omp for schedule(guided) nowait
            for (omp_index su = 0; su < static_cast<omp_index>(numParts); ++su) {
                aggregateEdgeWeights(su, localEdges, localSelfLoops, incidentPartWeights,
                                     incidentParts, incidentPartSeen);
            }

#pragma omp atomic
            numEdges += localEdges;

#pragma omp atomic
            numSelfLoops += localSelfLoops;
        }
    }

    if (directed) {
        // Copy finalized outgoing weights: summing incoming edges separately could round
        // differently.
        std::partial_sum(incomingOffsets.begin(), incomingOffsets.end(), incomingOffsets.begin());
        std::vector<std::atomic<index>> nextIncoming(numParts);
        for (index sv = 0; sv < numParts; ++sv) {
            nextIncoming[sv].store(incomingOffsets[sv], std::memory_order_relaxed);
        }
        std::vector<std::pair<node, edgeweight>> incomingEdges(incomingOffsets.back());
        auto collectIncomingEdges = [&](node su) {
            Gcoarsened.forNeighborsOf(su, [&](node sv, edgeweight ew) {
                index position;
                if (parallel) {
                    position = nextIncoming[sv].fetch_add(1, std::memory_order_relaxed);
                } else {
                    position = nextIncoming[sv].load(std::memory_order_relaxed);
                    nextIncoming[sv].store(position + 1, std::memory_order_relaxed);
                }
                incomingEdges[position] = {su, ew};
            });
        };
        auto addIncomingEdges = [&](node sv) {
            // Parallel collection does not preserve the sequential source order.
            std::sort(incomingEdges.begin() + incomingOffsets[sv],
                      incomingEdges.begin() + incomingOffsets[sv + 1],
                      [](const auto &left, const auto &right) { return left.first < right.first; });
            Gcoarsened.preallocateDirectedInEdges(sv,
                                                  incomingOffsets[sv + 1] - incomingOffsets[sv]);
            for (index i = incomingOffsets[sv]; i < incomingOffsets[sv + 1]; ++i) {
                const auto &[su, ew] = incomingEdges[i];
                Gcoarsened.addPartialInEdge(unsafe, sv, su, ew);
            }
        };
        if (parallel) {
            Gcoarsened.parallelForNodes(collectIncomingEdges);
            Gcoarsened.parallelForNodes(addIncomingEdges);
        } else {
            Gcoarsened.forNodes(collectIncomingEdges);
            Gcoarsened.forNodes(addIncomingEdges);
        }
    }

    Gcoarsened.setNumberOfSelfLoops(unsafe, numSelfLoops);
    Gcoarsened.setEdgeCount(unsafe, (directed ? numEdges : numEdges / 2) + numSelfLoops);

    this->nodeMapping = nodeToSuperNode.getVector();
    hasRun = true;
}

} /* namespace NetworKit */
