/*
 * Betweenness.cpp
 *
 *  Created on: 29.07.2014
 *      Author: cls, ebergamini
 */

#include <memory>
#include <omp.h>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/centrality/Betweenness.hpp>
#include <networkit/distance/BFS.hpp>
#include <networkit/distance/Dijkstra.hpp>

namespace NetworKit {

Betweenness::Betweenness(const Graph &G, bool normalized, bool computeEdgeCentrality)
    : Centrality(G, normalized, computeEdgeCentrality) {}

void Betweenness::run() {
    Aux::SignalHandler handler;
    const count z = G.upperNodeIdBound();
    scoreData.clear();
    scoreData.resize(z);
    if (computeEdgeCentrality) {
        count z2 = G.upperEdgeIdBound();
        edgeScoreData.clear();
        edgeScoreData.resize(z2);
    }

    if (G.numberOfNodes() == 0) {
        hasRun = true;
        return;
    }

    std::vector<std::vector<double>> dependencies(omp_get_max_threads(), std::vector<double>(z));
    std::vector<std::unique_ptr<SSSP>> sssps;
    sssps.resize(omp_get_max_threads());
    // Placeholder source for the per-thread SSSP objects; it must be an existing node
    // because the SSSP constructor validates it (the real source is set per iteration).
    const node initialSource = *G.nodeRange().begin();
#pragma omp parallel
    {
        omp_index i = omp_get_thread_num();
        if (G.isWeighted()) {
            sssps[i] = std::unique_ptr<SSSP>(new Dijkstra(G, initialSource, true, true));
        } else {
            sssps[i] = std::unique_ptr<SSSP>(new BFS(G, initialSource, true, true));
        }
    }

    auto computeDependencies = [&](node s) -> void {
        std::vector<double> &dependency = dependencies[omp_get_thread_num()];
        std::fill(dependency.begin(), dependency.end(), 0);

        // run SSSP algorithm and keep track of everything
        auto &sssp = *sssps[omp_get_thread_num()];
        sssp.setSource(s);
        if (!handler.isRunning())
            return;
        sssp.run();
        if (!handler.isRunning())
            return;
        // compute dependencies for nodes in order of decreasing distance from s
        std::vector<node> stack = sssp.getNodesSortedByDistance();
        while (!stack.empty()) {
            node t = stack.back();
            stack.pop_back();
            for (node p : sssp.getPredecessors(t)) {
                // workaround for integer overflow in large graphs
                bigfloat tmp = sssp.numberOfPaths(p) / sssp.numberOfPaths(t);
                double weight;
                tmp.ToDouble(weight);
                double c = weight * (1 + dependency[t]);
                dependency[p] += c;

                if (computeEdgeCentrality) {
                    const edgeid edgeId = G.edgeId(p, t);
#pragma omp atomic
                    edgeScoreData[edgeId] += c;
                }
            }

            if (t != s)
#pragma omp atomic
                scoreData[t] += dependency[t];
        }
    };
    handler.assureRunning();
    G.balancedParallelForNodes(computeDependencies);
    handler.assureRunning();

    if (normalized) {
        // divide by the number of possible pairs
        const double n = static_cast<double>(G.numberOfNodes());
        const double pairs = (n - 2.) * (n - 1.);
        const double edges = n * (n - 1.);

        if (pairs > 0) { // n < 3: no intermediate nodes exist, scores stay zero
            G.parallelForNodes([&](node u) { scoreData[u] /= pairs; });
        }

        if (computeEdgeCentrality) {
#pragma omp parallel for
            for (omp_index i = 0; i < static_cast<omp_index>(edgeScoreData.size()); ++i) {
                edgeScoreData[i] = edgeScoreData[i] / edges;
            }
        }
    }

    hasRun = true;
}

double Betweenness::maximum() {
    if (normalized) {
        return 1;
    }

    const double n = static_cast<double>(G.numberOfNodes());
    double score = (n - 1) * (n - 2);
    if (!G.isDirected())
        score /= 2.;
    return score;
}

} /* namespace NetworKit */
