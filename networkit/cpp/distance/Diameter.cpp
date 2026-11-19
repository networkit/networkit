/*
 * Diameter.cpp
 *
 *  Created on: 19.02.2014
 *      Author: Daniel Hoske, Christian Staudt
 */

#include <algorithm>
#include <limits>
#include <numeric>
#include <queue>
#include <span>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/components/WeaklyConnectedComponents.hpp>
#include <networkit/distance/BFS.hpp>
#include <networkit/distance/Diameter.hpp>
#include <networkit/distance/Dijkstra.hpp>
#include <networkit/graph/BFS.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/structures/Partition.hpp>

#include "DirectedEccentricityBounds.hpp"
#include "VertexDiameterBound.hpp"

namespace NetworKit {

Diameter::Diameter(const Graph &G, DiameterAlgo algo, double error, count nSamples)
    : Algorithm(), G(&G), error(error), nSamples(nSamples) {
    if (algo == DiameterAlgo::AUTOMATIC) {
        this->algo = DiameterAlgo::exact;
    } else {
        this->algo = algo;
        if (this->algo == DiameterAlgo::ESTIMATED_RANGE) {
            if (error == -1.f)
                throw std::invalid_argument(
                    "For Diameter::estimatedRange the parameter error(>=0) has to be supplied");
        } else if (this->algo == DiameterAlgo::ESTIMATED_SAMPLES) {
            if (nSamples == 0)
                throw std::invalid_argument(
                    "For Diameter::estimatedSamples the parameter nSamples(>0) has to be supplied");
        }
    }
}

void Diameter::run() {
    diameterBounds = {0, 0};

    if (G->isEmpty()) {
        hasRun = true;
        return;
    }

    if (algo == DiameterAlgo::EXACT) {
        std::get<0>(diameterBounds) = this->exactDiameter(*G);
    } else if (algo == DiameterAlgo::ESTIMATED_RANGE) {
        diameterBounds = this->estimatedDiameterRange(*G, error);
    } else if (algo == DiameterAlgo::ESTIMATED_SAMPLES) {
        std::get<0>(diameterBounds) = this->estimatedVertexDiameter(*G, nSamples);
    } else if (algo == DiameterAlgo::ESTIMATED_PEDANTIC) {
        std::get<0>(diameterBounds) = this->estimatedVertexDiameterPedantic(*G);
    } else {
        throw std::runtime_error("should never reach this code as the algorithm should be set "
                                 "correctly in the constructor or fail there");
    }
    hasRun = true;
}

std::pair<count, count> Diameter::getDiameter() const {
    return diameterBounds;
}

edgeweight Diameter::exactDiameter(const Graph &G) {
    using namespace std;

    Aux::SignalHandler handler;

    edgeweight diameter = 0.0;

    if (!G.isWeighted()) {
        std::tie(diameter, std::ignore) = estimatedDiameterRange(G, 0);
    } else {
        G.forNodes([&](node v) {
            handler.assureRunning();
            Dijkstra dijkstra(G, v);
            dijkstra.run();
            auto distances = dijkstra.getDistances();
            G.forNodes([&](node u) {
                if (diameter < distances[u]
                    && (!G.isDirected()
                        || distances[u] != std::numeric_limits<edgeweight>::max())) {
                    diameter = distances[u];
                }
            });
        });
    }

    if (diameter == std::numeric_limits<edgeweight>::max()) {
        throw std::runtime_error("Graph not connected - diameter is infinite");
    }
    return diameter;
}

std::pair<edgeweight, edgeweight> Diameter::estimatedDiameterRange(const Graph &G, double error) {
    if (G.isWeighted()) {
        WARN("The input graph is weighted, but this algorithm ignores weights.");
    }
    if (G.isDirected()) {
        return estimatedDirectedDiameterRange(G, error);
    }

    Aux::SignalHandler handler;
    /*
     * This is an implementation of a slightly modified version of the exactSumSweep algorithm as
     * presented in Fast diameter and radius BFS-based computation in (weakly connected) real-world
     * graphs: With an application to the six degrees of separation games by Michele Borassi,
     * Pierluigi Crescenzi, Michel Habib, Walter A. Kosters, Andrea Marino, Frank W. Takes
     * http://www.sciencedirect.com/science/article/pii/S0304397515001644
     */

    std::vector<count> eccLowerBound(G.upperNodeIdBound()), eccUpperBound(G.upperNodeIdBound());
    std::vector<bool> finished(G.upperNodeIdBound());

    G.parallelForNodes([&](node u) { eccUpperBound[u] = G.numberOfNodes(); });

    ConnectedComponents comp(G);
    comp.run();
    count numberOfComponents = comp.numberOfComponents();

    std::vector<count> distFirst;
    std::vector<count> ecc(numberOfComponents, 0);
    std::vector<count> distances(G.upperNodeIdBound(), 0);

    count numBFS = 0;

    auto runBFS = [&](const std::vector<node> &startNodes) {
        ++numBFS;
        distFirst.clear();
        distFirst.resize(numberOfComponents, 0);
        std::vector<bool> foundFirstDeg2Node(numberOfComponents, false);

        Traversal::BFSfrom(G, startNodes.begin(), startNodes.end(), [&](node v, count dist) {
            distances[v] = dist;

            index c = comp.componentOfNode(v);
            ecc[c] = std::max(dist, ecc[c]);

            if (!foundFirstDeg2Node[c] && G.degree(v) > 1) {
                foundFirstDeg2Node[c] = true;
                distFirst[c] = dist;
            }
        });

        G.forNodes([&](node u) {
            if (finished[u])
                return;

            auto c = comp.componentOfNode(u);

            auto eccValue = std::max(distances[u], ecc[c] - distances[u]);
            eccLowerBound[u] = std::max(eccValue, eccLowerBound[u]);

            if (distances[u] <= distFirst[c]) {
                eccUpperBound[u] = eccValue;
            } else {
                eccUpperBound[u] =
                    std::min(eccUpperBound[u], distances[u] + ecc[c] - 2 * distFirst[c]);
            }

            finished[u] = (eccUpperBound[u] == eccLowerBound[u]);
        });

        ecc.clear();
        ecc.resize(numberOfComponents, 0);
    };

    auto diameterBounds = [&]() {
        count maxExact = *std::max_element(eccLowerBound.begin(), eccLowerBound.end());
        count maxPotential = *std::max_element(eccUpperBound.begin(), eccUpperBound.end());
        return std::make_pair(maxExact, maxPotential);
    };

    std::vector<node> startNodes(numberOfComponents, 0), maxDist(numberOfComponents, 0);
    std::vector<count> maxDeg(numberOfComponents, 0);

    count lb = 0, ub = G.numberOfNodes();

    auto printStartNodes = [&]() {
        DEBUG("Start nodes (lb = ", lb, ", ub = ", ub, "): ");
        for (node u : startNodes) {
            (void)u; // prevent unused variable warning
            DEBUG("Node ", u, " with distance ", distances[u], ", lower bound ", eccLowerBound[u],
                  ", upper bound ", eccUpperBound[u]);
        }
    };

    // for each component, find the node with the maximum degree and add it as start node
    G.forNodes([&](node v) {
        count d = G.degree(v);
        count c = comp.componentOfNode(v);
        if (d >= maxDeg[c]) {
            startNodes[c] = v;
            maxDeg[c] = d;
        }
    });

    handler.assureRunning();

    runBFS(startNodes);

    std::tie(lb, ub) = diameterBounds();

    for (index i = 0; i < 2 * G.numberOfNodes() && ub > (lb + error * lb); ++i) {
        handler.assureRunning();
        startNodes.clear();
        startNodes.resize(numberOfComponents, none);

        if ((i % 2) == 0) {
            G.forNodes([&](node u) {
                auto c = comp.componentOfNode(u);
                if (startNodes[c] == none
                    || std::tie(eccUpperBound[u], distances[u])
                           > std::tie(eccUpperBound[startNodes[c]], distances[startNodes[c]])) {
                    startNodes[c] = u;
                }
            });
        } else {
            G.forNodes([&](node u) {
                auto c = comp.componentOfNode(u);
                // Idea: we select a node that is central (i.e. has a low lower bound) but that is
                // also close to the previous, non-central node. More generally, the best upper
                // bound we can hope for a node v is eccLowerBound[u] + distance(u, v). We select
                // the node the provides the best upper bound for the previous node u in the hope
                // that in its neighborhood there are more nodes for which the bounds can be
                // decreased. Among all these nodes we select the one that has the largest distance
                // to the previous start node.
                if (startNodes[c] == none) {
                    startNodes[c] = u;
                } else {
                    auto compU = eccLowerBound[u] + distances[u],
                         compStart = eccLowerBound[startNodes[c]] + distances[startNodes[c]];
                    if (distances[u] > distFirst[c]
                        && (compU < compStart
                            || (compU == compStart && distances[u] > distances[startNodes[c]]))) {
                        startNodes[c] = u;
                    }
                }
            });
        }

        handler.assureRunning();

        printStartNodes();
        runBFS(startNodes);

        std::tie(lb, ub) = diameterBounds();
    }

    INFO(numBFS, " BFS used");

    return {lb, ub};
}

std::pair<edgeweight, edgeweight> Diameter::estimatedDirectedDiameterRange(const Graph &G,
                                                                           double error) {
    using Bounds = DiameterDetails::DirectedEccentricityBounds;

    Aux::SignalHandler handler;
    Bounds bounds(G);
    // Terminates after at most 2n sweeps: bounds only decrease and the target only increases, so
    // nodes never become candidates again, and each sweep drops its source's bound to its exact
    // eccentricity, which is at most the lower bound, so it stops being a candidate.
    while (true) {
        handler.assureRunning();
        const count lower = bounds.lowerBound();
        const count target =
            std::max(lower, static_cast<count>(static_cast<double>(lower) * (1. + error)));
        bounds.refine(target);

        const count forward = bounds.numberOfCandidates(Bounds::FORWARD, target);
        const count backward = bounds.numberOfCandidates(Bounds::BACKWARD, target);
        const Bounds::Direction direction =
            forward <= backward ? Bounds::FORWARD : Bounds::BACKWARD;
        if (std::min(forward, backward) == 0) {
            return {bounds.lowerBound(), bounds.largestBound(direction)};
        }
        bounds.sweep(direction, bounds.nodeWithLargestBound(direction));
    }
}

edgeweight Diameter::estimatedVertexDiameter(const Graph &G, count samples) {
    if (G.isEmpty()) {
        return 0;
    }

    if (G.isWeighted()) {
        std::vector<unsigned char> visited(G.upperNodeIdBound(), 0);
        std::queue<node> queue;
        count vdMax = 0;
        for (count i = 0; i < samples; ++i) {
            const node source = GraphTools::randomNode(G);
            if (visited[source]) {
                continue;
            }
            visited[source] = 1;
            queue.push(source);
            count componentSize = 0;
            while (!queue.empty()) {
                const node u = queue.front();
                queue.pop();
                ++componentSize;
                const auto visit = [&](node v) -> void {
                    if (!visited[v]) {
                        visited[v] = 1;
                        queue.push(v);
                    }
                };
                G.forNeighborsOf(u, visit);
                if (G.isDirected()) {
                    G.forInNeighborsOf(u, visit);
                }
            }
            vdMax = std::max(vdMax, componentSize);
        }
        return static_cast<edgeweight>(vdMax);
    }

    const Graph transposed = G.isDirected() ? GraphTools::transpose(G) : Graph();

    auto estimateFrom = [&](node v) -> count {
        BFS bfs(G, v);
        bfs.run();
        if (G.isDirected()) {
            // A path through v consists of a path to v and a path from v.
            BFS transposedBfs(transposed, v);
            transposedBfs.run();
            const auto largestDistance = [](std::span<const edgeweight> distances) -> edgeweight {
                edgeweight largest = 0;
                for (edgeweight dist : distances) {
                    if (dist != std::numeric_limits<edgeweight>::max()) {
                        largest = std::max(largest, dist);
                    }
                }
                return largest;
            };
            return static_cast<count>(largestDistance(bfs.getDistances())
                                      + largestDistance(transposedBfs.getDistances()))
                   + 1;
        }

        return DiameterDetails::vertexDiameterBound<edgeweight>(bfs.getDistances());
    };

    edgeweight vdMax = 0;
#pragma omp parallel for
    for (omp_index i = 0; i < static_cast<omp_index>(samples); ++i) {
        node u = GraphTools::randomNode(G);
        edgeweight vd = estimateFrom(u);
        DEBUG("sampled vertex diameter from node ", u, ": ", vd);
#pragma omp critical
        vdMax = std::max(vdMax, vd);
    }

    return vdMax;
}

edgeweight Diameter::estimatedVertexDiameterPedantic(const Graph &G) {
    if (G.isEmpty()) {
        return 0;
    }

    if (!G.isWeighted()) {
        if (G.isDirected()) {
            using Bounds = DiameterDetails::DirectedEccentricityBounds;
            Bounds bounds(G);
            bounds.refine(bounds.lowerBound());
            return std::min(bounds.largestBound(Bounds::FORWARD),
                            bounds.largestBound(Bounds::BACKWARD))
                   + 1;
        }

        count vd = 0;
        std::vector<bool> visited(G.upperNodeIdBound(), false);
        // perform breadth-first searches
        G.forNodes([&](node u) {
            if (visited[u] == false) {
                count maxDist = 0, maxDist2 = 0;
                Traversal::BFSfrom(G, u, [&](node v, count dist) {
                    visited[v] = true;
                    if (dist > maxDist) {
                        maxDist2 = maxDist;
                        maxDist = dist;
                    } else if (dist > maxDist2) {
                        maxDist2 = dist;
                    }
                });
                if (maxDist + maxDist2 > vd) {
                    vd = maxDist + maxDist2;
                }
                assert(visited[u] == true);
            }
        });
        return vd + 1; // we need the number of nodes, not the number of edges
    }

    auto largestComponentSize = [](ComponentDecomposition &cc) -> count {
        DEBUG("finding connected components");
        cc.run();
        INFO("Number of components ", cc.numberOfComponents());
        DEBUG("Estimating size of the largest component");
        const auto compSizes = cc.getComponentSizes();
        const count vd = std::max_element(compSizes.begin(), compSizes.end(),
                                          [](const auto &c1, const auto &c2) -> bool {
                                              return c1.second < c2.second;
                                          })
                             ->second;
        INFO("Largest component size: ", vd);
        return vd;
    };
    if (G.isDirected()) {
        WeaklyConnectedComponents wcc(G);
        return largestComponentSize(wcc);
    }
    ConnectedComponents cc(G);
    return largestComponentSize(cc);
}

} /* namespace NetworKit */
