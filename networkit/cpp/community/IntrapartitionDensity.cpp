#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>

#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/community/IntrapartitionDensity.hpp>

void NetworKit::IntrapartitionDensity::run() {
    hasRun = false;

    Aux::SignalHandler handler;

    minimumValue = std::numeric_limits<double>::max();
    maximumValue = std::numeric_limits<double>::lowest();
    unweightedAverage = 0;
    weightedAverage = 0;
    values.clear();

    G->forNodes([&](node u) -> void {
        if (!P->contains(u)) {
            throw std::invalid_argument(
                "IntrapartitionDensity: the partition must assign all nodes");
        }
    });

    std::vector<count> clusterSizes(P->upperBound(), 0);
    std::vector<count> intraEdges(P->upperBound(), 0);

    handler.assureRunning();

    G->forEdges([&](node u, node v) {
        if ((*P)[u] == (*P)[v]) {
            ++intraEdges[(*P)[u]];
        }
    });

    handler.assureRunning();

    G->forNodes([&](node u) { ++clusterSizes[(*P)[u]]; });

    handler.assureRunning();

    count numClusters = 0;
    count intraEdgesSum = 0;
    count possibleIntraEdgesSum = 0;

    values.resize(P->upperBound(), 0);

    for (index i = 0; i < clusterSizes.size(); ++i) {
        if (clusterSizes[i] > 0) {
            double id = 1;
            count possibleEdges = clusterSizes[i] * (clusterSizes[i] - 1) / 2;
            if (possibleEdges > 0) {
                id = intraEdges[i] * 1.0 / possibleEdges;
            }

            values[i] = id;

            unweightedAverage += id;
            weightedAverage += id * clusterSizes[i];
            minimumValue = std::min(id, minimumValue);
            maximumValue = std::max(id, maximumValue);

            possibleIntraEdgesSum += possibleEdges;
            intraEdgesSum += intraEdges[i];
            ++numClusters;
        } else {
            clusterSizes[i] = none;
        }
    }

    handler.assureRunning();

    if (numClusters > 0) {
        unweightedAverage /= numClusters;
    }
    if (G->numberOfNodes() > 0) {
        weightedAverage /= G->numberOfNodes();
    }

    // All-singleton (or empty) clusterings have no possible intra-cluster edge; the
    // per-cluster loop counts such clusters as fully dense, so do the same here
    // instead of dividing 0 by 0.
    globalValue = (possibleIntraEdgesSum > 0) ? intraEdgesSum * 1.0 / possibleIntraEdgesSum : 1.0;
    hasRun = true;
}
