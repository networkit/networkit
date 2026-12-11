#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/centrality/PercolationCentrality.hpp>
#include <networkit/distance/BFS.hpp>

namespace NetworKit {

PercolationCentrality::PercolationCentrality(const Graph &G, std::vector<double> states)
    : Centrality(G, true), states(std::move(states)) {
    if (G.isWeighted())
        throw std::invalid_argument("PercolationCentrality requires an unweighted graph.");
    if (this->states.size() != G.upperNodeIdBound())
        throw std::invalid_argument("The states vector must have G.upperNodeIdBound() entries.");
    if (std::ranges::any_of(this->states,
                            [](double x) { return !std::isfinite(x) || x < 0.0 || x > 1.0; }))
        throw std::invalid_argument("Percolation states must be finite and in [0, 1].");
}

void PercolationCentrality::run() {
    hasRun = false;
    const count z = G.upperNodeIdBound();
    if (states.size() != z)
        throw std::invalid_argument("The states vector must have G.upperNodeIdBound() entries.");
    scoreData.assign(z, 0.0);
    const count n = G.numberOfNodes();
    if (n < 3) {
        hasRun = true;
        return;
    }

    std::vector<node> sources;
    G.forNodes([&](node s) {
        if (states[s] > 0.0)
            sources.push_back(s);
    });
    if (sources.empty()) {
        hasRun = true;
        return;
    }

    // Sum without the largest state first so that even tiny states are
    // retained when the largest state is the one excluded.
    const node largest = *std::ranges::max_element(sources, {}, [&](node s) { return states[s]; });
    double remainingState = 0.0;
    for (node s : sources) {
        if (s != largest)
            remainingState += states[s];
    }
    std::vector<double> otherState(z);
    G.forNodes([&](node v) {
        otherState[v] =
            v == largest ? remainingState : states[largest] + (remainingState - states[v]);
    });

    Aux::SignalHandler handler;
#pragma omp parallel
    {
        BFS bfs(G, sources.front(), true, true);
        std::vector<double> dependency(z);
#pragma omp for schedule(dynamic)
        for (omp_index i = 0; i < static_cast<omp_index>(sources.size()); ++i) {
            if (!handler.isRunning())
                continue;
            const node s = sources[i];
            std::ranges::fill(dependency, 0.0);
            bfs.setSource(s);
            bfs.run();

            // Brandes' dependency recurrence, visited in reverse distance order.
            const auto &order = bfs.getNodesSortedByDistance();
            for (auto it = order.rbegin(); it != order.rend(); ++it) {
                const node v = *it;
                if (v == s)
                    break;

                // Here s contributes a positive state to otherState[v].
                const double contribution = (states[s] / otherState[v]) * dependency[v];
#pragma omp atomic
                scoreData[v] += contribution;

                const auto pathsToV = bfs.numberOfPaths(v);
                for (node p : bfs.getPredecessors(v)) {
                    const bigfloat pathFraction = bfs.numberOfPaths(p) / pathsToV;
                    double fraction;
                    pathFraction.ToDouble(fraction);
                    dependency[p] += fraction * (1.0 + dependency[v]);
                }
            }
        }
    }
    handler.assureRunning();

    const double normalizer = static_cast<double>(n - 2);
    G.forNodes([&](node v) { scoreData[v] /= normalizer; });
    hasRun = true;
}

double PercolationCentrality::maximum() {
    return 1.0;
}

} // namespace NetworKit
