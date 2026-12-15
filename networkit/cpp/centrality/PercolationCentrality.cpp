#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>

#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/centrality/PercolationCentrality.hpp>
#include <networkit/distance/BFS.hpp>
#include <networkit/distance/Dijkstra.hpp>

namespace NetworKit {

PercolationCentrality::PercolationCentrality(const Graph &G, std::vector<double> states)
    : Centrality(G, true), states(std::move(states)) {
    if (this->states.size() != G.upperNodeIdBound()) {
        throw std::invalid_argument("The states vector must have G.upperNodeIdBound() entries.");
    }
    if (std::ranges::any_of(this->states, [](double state) -> bool {
            return !std::isfinite(state) || state < 0.0 || state > 1.0;
        })) {
        throw std::invalid_argument("Percolation states must be finite and in [0, 1].");
    }
}

void PercolationCentrality::run() {
    hasRun = false;
    const count z = G.upperNodeIdBound();
    if (states.size() != z) {
        throw std::invalid_argument("The states vector must have G.upperNodeIdBound() entries.");
    }
    scoreData.assign(z, 0.0);
    const count n = G.numberOfNodes();
    if (n < 3) {
        hasRun = true;
        return;
    }

    std::vector<node> sources;
    G.forNodes([&](node s) -> void {
        if (states[s] > 0.0) {
            sources.push_back(s);
        }
    });
    if (sources.empty()) {
        hasRun = true;
        return;
    }

    // Sum without the largest state first so that even tiny states are
    // retained when the largest state is the one excluded.
    const node largest =
        *std::ranges::max_element(sources, {}, [&](node s) -> double { return states[s]; });
    double remainingState = 0.0;
    for (node s : sources) {
        if (s != largest) {
            remainingState += states[s];
        }
    }
    std::vector<double> otherState(z);
    G.forNodes([&](node v) -> void {
        otherState[v] =
            v == largest ? remainingState : states[largest] + (remainingState - states[v]);
    });

    Aux::SignalHandler handler;
#pragma omp parallel
    {
        std::unique_ptr<SSSP> sssp;
        if (G.isWeighted()) {
            sssp = std::make_unique<Dijkstra>(G, sources.front(), true, true);
        } else {
            sssp = std::make_unique<BFS>(G, sources.front(), true, true);
        }
        std::vector<double> dependency(z);
#pragma omp for schedule(dynamic)
        for (omp_index i = 0; i < static_cast<omp_index>(sources.size()); ++i) {
            if (!handler.isRunning()) {
                continue;
            }
            const node s = sources[i];
            std::ranges::fill(dependency, 0.0);
            sssp->setSource(s);
            sssp->run();

            // Brandes' dependency recurrence, visited in reverse distance order.
            const auto &order = sssp->getNodesSortedByDistance();
            for (auto it = order.rbegin(); it != order.rend(); ++it) {
                const node v = *it;
                if (v == s) {
                    break;
                }

                // Here s contributes a positive state to otherState[v].
                const double contribution = (states[s] / otherState[v]) * dependency[v];
#pragma omp atomic
                scoreData[v] += contribution;

                const auto pathsToV = sssp->numberOfPaths(v);
                for (node p : sssp->getPredecessors(v)) {
                    const bigfloat pathFraction = sssp->numberOfPaths(p) / pathsToV;
                    double fraction;
                    pathFraction.ToDouble(fraction);
                    dependency[p] += fraction * (1.0 + dependency[v]);
                }
            }
        }
    }
    handler.assureRunning();

    const double normalizer = static_cast<double>(n - 2);
    G.forNodes([&](node v) -> void { scoreData[v] /= normalizer; });
    hasRun = true;
}

double PercolationCentrality::maximum() {
    return 1.0;
}

} // namespace NetworKit
