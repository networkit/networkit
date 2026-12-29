/*
 *  EffectiveDiameter.cpp
 *
 *  Created on: 16.06.2014
 *      Author: Marc Nemes
 */

#include <cmath>
#include <stdexcept>
#include <vector>

#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/distance/EffectiveDiameter.hpp>

namespace NetworKit {

EffectiveDiameter::EffectiveDiameter(const Graph &G, const double ratio)
    : Algorithm(), G(&G), ratio(ratio) {
    if (!(ratio > 0. && ratio <= 1.)) {
        throw std::invalid_argument("EffectiveDiameter: ratio must be in (0, 1]");
    }
    if (G.isDirected())
        throw std::runtime_error("current implementation can only deal with undirected graphs");
    ConnectedComponents cc(G);
    cc.run();
    if (cc.numberOfComponents() > 1)
        throw std::runtime_error(
            "current implementation only runs on graphs with 1 connected component");
}

void EffectiveDiameter::run() {
    const count z = G->upperNodeIdBound();
    // the number of nodes that each node needs to reach, itself included
    const auto threshold =
        static_cast<count>(std::ceil(ratio * static_cast<double>(G->numberOfNodes())));
    // sums over the number of edges needed to reach the threshold from each node
    count sum = 0;

#pragma omp parallel reduction(+ : sum)
    {
        // A BFS from each node, level by level, until it reaches the threshold. The buffers are
        // reused across sources; a node is visited in the current search iff visited[u] == search.
        std::vector<count> visited(z, 0);
        std::vector<node> queue;
        queue.reserve(G->numberOfNodes());
        count search = 0;

#pragma omp for schedule(dynamic, 16)
        for (omp_index source = 0; source < static_cast<omp_index>(z); ++source) {
            if (!G->hasNode(static_cast<node>(source))) {
                continue;
            }
            ++search;
            queue.clear();
            queue.push_back(static_cast<node>(source));
            visited[source] = search;

            // The first level is h = 1, even if the node alone reaches the threshold.
            count h = 0;
            index levelBegin = 0;
            while (true) {
                ++h;
                const index levelEnd = queue.size();
                // Once the threshold is reached, the rest of the level cannot change h.
                for (index i = levelBegin; i < levelEnd && queue.size() < threshold; ++i) {
                    G->forNeighborsOf(queue[i], [&](node v) {
                        if (visited[v] != search) {
                            visited[v] = search;
                            queue.push_back(v);
                        }
                    });
                }
                if (queue.size() >= threshold) {
                    break;
                }
                levelBegin = levelEnd;
            }
            sum += h;
        }
    }

    effectiveDiameter = static_cast<double>(sum) / static_cast<double>(G->numberOfNodes());
    hasRun = true;
}

double EffectiveDiameter::getEffectiveDiameter() const {
    if (!hasRun) {
        throw std::runtime_error("Call run()-function first.");
    }
    return effectiveDiameter;
}

} // namespace NetworKit
