/*  Dinic.cpp
 *
 *	Created on: 20.06.2025
 *  Authors: Andreas Scharf (andreas.b.scharf@gmail.com)
 *
 */
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>

#include <networkit/flow/Dinic.hpp>

namespace NetworKit {

Dinic::Dinic(const Graph &G, node src, node dst) : graph(&G), source(src), target(dst) {

    if (!graph->isDirected()) {
        throw std::invalid_argument("Dinic algorithm requires directed graph!");
    }
    if (!graph->isWeighted()) {
        throw std::invalid_argument("Dinic algorithm requires weighted graph!");
    }
    if (source == target) {
        throw std::invalid_argument(
            "Dinic algorithm requires `source` and `target` node to be different!");
    }
    if (!graph->hasNode(source)) {
        throw std::invalid_argument("Dinic: source node is not in the graph");
    }
    if (!graph->hasNode(target)) {
        throw std::invalid_argument("Dinic: target node is not in the graph");
    }
}

void Dinic::initializeResidualNetwork() {
    const count n = graph->upperNodeIdBound();

    // Count the arcs leaving each node: one per out-edge and one per in-edge (the reverse arc).
    arcBegin.assign(n + 1, 0);
    graph->forEdges([&](node u, node v, edgeweight w) {
        if (!std::isfinite(w) || w < 0.0) {
            throw std::invalid_argument("Dinic requires finite, non-negative capacities!");
        }
        ++arcBegin[u + 1];
        ++arcBegin[v + 1];
    });
    std::partial_sum(arcBegin.begin(), arcBegin.end(), arcBegin.begin());

    const count numArcs = arcBegin[n];
    arcHead.resize(numArcs);
    reverseArc.resize(numArcs);
    residualCapacity.resize(numArcs);

    // Antiparallel and parallel edges each get their own pair of arcs, so no capacity is lost.
    nextArc.assign(arcBegin.begin(), arcBegin.end() - 1);
    graph->forEdges([&](node u, node v, edgeweight w) {
        const index forward = nextArc[u]++;
        const index backward = nextArc[v]++;
        arcHead[forward] = v;
        arcHead[backward] = u;
        residualCapacity[forward] = w;
        residualCapacity[backward] = 0.0;
        reverseArc[forward] = backward;
        reverseArc[backward] = forward;
    });

    level.resize(n);
}

bool Dinic::canReachTargetInLevelGraph() {
    std::fill(level.begin(), level.end(), -1);
    std::queue<node> queue;
    level[source] = 0;
    queue.push(source);
    do {
        const node u = queue.front();
        queue.pop();
        // Nodes at the level of the target or deeper cannot be on a shortest path to it.
        if (level[target] != -1 && level[u] >= level[target]) {
            break;
        }
        for (index a = arcBegin[u]; a < arcBegin[u + 1]; ++a) {
            const node v = arcHead[a];
            // We only consider connections with positive remaining capacity
            if (level[v] == -1 && residualCapacity[a] > 0.0) {
                level[v] = level[u] + 1;
                queue.push(v);
            }
        }
    } while (!queue.empty());

    return level[target] != -1;
}

edgeweight Dinic::augment(std::vector<index> &path) {
    edgeweight bottleneck = std::numeric_limits<edgeweight>::infinity();
    for (const index a : path) {
        bottleneck = std::min(bottleneck, residualCapacity[a]);
    }

    index firstSaturated = path.size();
    for (index i = 0; i < path.size(); ++i) {
        const index a = path[i];
        const index reverse = reverseArc[a];
        // The residual capacities of the two arcs of an edge add up to the capacity of the edge.
        const edgeweight capacity = residualCapacity[a] + residualCapacity[reverse];
        residualCapacity[a] -= bottleneck;
        residualCapacity[reverse] += bottleneck;
        // A remainder within the rounding error of the capacity of the edge saturates the arc.
        if (residualCapacity[a] <= RELATIVE_TOLERANCE * capacity) {
            residualCapacity[a] = 0.0;
            residualCapacity[reverse] = capacity;
            firstSaturated = std::min(firstSaturated, i);
        }
    }

    // Retreat to the tail of the first saturated arc.
    path.resize(firstSaturated);
    return bottleneck;
}

edgeweight Dinic::computeBlockingFlow() {
    edgeweight totalFlow = 0.0;
    nextArc.assign(arcBegin.begin(), arcBegin.end() - 1);

    // The current path from the source, as the arcs on it. Searched iteratively, since a path can
    // be as long as the number of nodes.
    std::vector<index> path;
    node u = source;
    while (true) {
        if (u == target) {
            totalFlow += augment(path);
            u = path.empty() ? source : arcHead[path.back()];
            continue;
        }

        // Advance along the next arc of the level graph that still has capacity.
        index &a = nextArc[u];
        while (a < arcBegin[u + 1]
               && (residualCapacity[a] <= 0.0 || level[arcHead[a]] != level[u] + 1)) {
            ++a;
        }

        if (a < arcBegin[u + 1]) {
            path.push_back(a);
            u = arcHead[a];
        } else {
            // Dead end: no path to the target leads through u in this phase.
            if (u == source) {
                break;
            }
            const index last = path.back();
            path.pop_back();
            u = arcHead[reverseArc[last]];
            ++nextArc[u];
        }
    }

    return totalFlow;
}

void Dinic::run() {
    initializeResidualNetwork();
    maxFlow = 0.0;
    while (canReachTargetInLevelGraph()) {
        maxFlow += computeBlockingFlow();
    }
    hasRun = true;
}

edgeweight Dinic::getMaxFlow() const {
    assureFinished();
    return maxFlow;
}

} // namespace NetworKit
