#include <omp.h>
#include <networkit/centrality/LocalSquareClusteringCoefficient.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

LocalSquareClusteringCoefficient::LocalSquareClusteringCoefficient(const Graph &G)
    : Centrality(G, false, false) {
    if (G.isDirected())
        throw std::runtime_error("Not implemented: Local square clustering coefficient is "
                                 "currently not implemented for directed graphs");
    if (G.numberOfSelfLoops())
        throw std::runtime_error(
            "Local square clustering coefficient implementation does not support graphs with "
            "self-loops. Call Graph.removeSelfLoops() first.");
}

void LocalSquareClusteringCoefficient::run() {
    count z = G.upperNodeIdBound();
    scoreData.clear();
    scoreData.resize(z);

    // Per thread: the number of paths of length two from u to each node, and the nodes reached.
    std::vector<std::vector<count>> paths(omp_get_max_threads(), std::vector<count>(z, 0));
    std::vector<std::vector<node>> reached(omp_get_max_threads());

    G.balancedParallelForNodes([&](const node u) {
        auto &numPaths = paths[omp_get_thread_num()];
        auto &ends = reached[omp_get_thread_num()];
        const count degree = G.degree(u);
        if (degree < 2) {
            return;
        }

        count squares = 0;         // Number of squares found.
        count neighborDegrees = 0; // Sum of the neighbors' degrees.
        count edgesBetween = 0;    // Twice the number of edges between neighbors.
        G.forNeighborsOf(u, [&](node v) {
            neighborDegrees += G.degree(v);
            G.forNeighborsOf(v, [&](node x) {
                if (x == u) {
                    return;
                }
                if (numPaths[x] == 0) {
                    ends.push_back(x);
                }
                // Each earlier path to x closes one square with this one.
                squares += numPaths[x]++;
            });
        });
        G.forNeighborsOf(u, [&](node v) { edgesBetween += numPaths[v]; });
        for (node x : ends) {
            numPaths[x] = 0;
        }
        ends.clear();

        // Sum of deg(v) + deg(w) - |N(v) & N(w)| - 1 - 2 [v ~ w] over all pairs v, w of neighbors.
        const double potential = static_cast<double>((degree - 1) * neighborDegrees) - squares
                                 - degree * (degree - 1) - edgesBetween;
        scoreData[u] = potential > 0 ? squares / potential : squares;
    });

    hasRun = true;
}

double LocalSquareClusteringCoefficient::maximum() {
    return 1.0;
}

} // namespace NetworKit
