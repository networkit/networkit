#include <cmath>
#include <stdexcept>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/community/GraphClusteringTools.hpp>

namespace NetworKit {

namespace GraphClusteringTools {

namespace {
constexpr index noneIndex = Partition::noneIndex;

float computeMaxClusterSize(const Partition &zeta) {
    std::vector<count> clusterSizes = zeta.subsetSizes();
    return (float)*std::max_element(clusterSizes.begin(), clusterSizes.end());
}

void checkCoversLiveNodes(const Graph &G, const Partition &zeta) {
    for (node u = zeta.numberOfElements(); u < G.upperNodeIdBound(); ++u) {
        if (G.hasNode(u)) {
            throw std::invalid_argument("Node " + std::to_string(u)
                                        + " is not inside the partition. The partition only has "
                                        + std::to_string(zeta.numberOfElements()) + " elements.");
        }
    }
}
} // namespace

float getImbalance(const Partition &zeta) {
    // TODO number of nodes and not number of elements
    if (zeta.numberOfSubsets() == 0) { // computeMaxClusterSize would dereference
                                       // std::max_element on an empty vector
        throw std::runtime_error("Partition has no subsets");
    }
    float avg = std::ceil((float)zeta.numberOfElements() / (float)zeta.numberOfSubsets());
    return computeMaxClusterSize(zeta) / avg;
}

float getImbalance(const Partition &zeta, const Graph &graph) {
    if (zeta.numberOfSubsets() == 0) {
        throw std::runtime_error("Partition has no subsets");
    }
    float avg = std::ceil((float)graph.numberOfNodes() / (float)zeta.numberOfSubsets());
    return computeMaxClusterSize(zeta) / avg;
}

Graph communicationGraph(const Graph &graph, const Partition &zeta) {
    checkCoversLiveNodes(graph, zeta);

    std::vector<bool> used(zeta.upperBound(), false);
    graph.forNodes([&](node u) {
        if (zeta[u] != noneIndex) {
            // operator[] does not update the upper bound
            if (zeta[u] >= used.size()) {
                throw std::invalid_argument("Subset id of node " + std::to_string(u)
                                            + " is not below zeta.upperBound()");
            }
            used[zeta[u]] = true;
        }
    });

    Graph commGraph(zeta.upperBound(), true);

    // Remove the subsets that contain no live node of the graph
    for (index s = 0; s < zeta.upperBound(); ++s) {
        if (!used[s]) {
            commGraph.removeNode(s);
        }
    }

    if (graph.isWeighted()) {
        DEBUG("weighted");

        graph.forEdges([&](node u, node v, edgeweight w) {
            if (zeta[u] != noneIndex && zeta[v] != noneIndex && zeta[u] != zeta[v]) {
                commGraph.increaseWeight(zeta[u], zeta[v], w);
                TRACE("increase weight of ", zeta[u], " and ", zeta[v], " by ", w);
            }
        });
    } else {
        DEBUG("not weighted");

        graph.forEdges([&](node u, node v) {
            if (zeta[u] != noneIndex && zeta[v] != noneIndex && zeta[u] != zeta[v]) {
                commGraph.increaseWeight(zeta[u], zeta[v], 1);
                TRACE("increase weight of ", zeta[u], " and ", zeta[v], " by 1");
            }
        });
    }

    return commGraph;
}

edgeweight weightedDegreeWithCluster(const Graph &graph, const Partition &zeta, node u, index cid) {
    if (!graph.hasNode(u)) {
        throw std::invalid_argument("Node " + std::to_string(u) + " is not in the graph");
    }
    checkCoversLiveNodes(graph, zeta);

    edgeweight wdeg = 0;

    if (graph.isWeighted()) {
        graph.forEdgesOf(u, [&](node, node v, edgeweight w) {
            if (zeta[v] == cid) {
                wdeg += w;
            }
        });
    } else {
        graph.forEdgesOf(u, [&](node, node v) {
            if (zeta[v] == cid) {
                wdeg += 1;
            }
        });
    }
    return wdeg;
}

bool isProperClustering(const Graph &G, const Partition &zeta) {
    // test whether each node has been assigned to a cluster
    bool success = true;
    G.forNodes([&](node v) {
        bool contained = zeta.contains(v);
        if (!contained) {
            ERROR("Clustering does not contain node ", v);
            success = false;
        }
    });
    return success;
}

bool isOneClustering(const Graph &G, const Partition &zeta) {
    index first = noneIndex;
    for (const node u : G.nodeRange()) {
        if (!zeta.contains(u)) {
            return false;
        }
        if (first == noneIndex) {
            first = zeta[u];
        } else if (zeta[u] != first) {
            return false;
        }
    }
    return true;
}

bool isSingletonClustering(const Graph &G, const Partition &zeta) {
    std::vector<bool> seen(zeta.upperBound());
    for (const node u : G.nodeRange()) {
        // operator[] does not update the upper bound, so check the subset id before indexing
        if (!zeta.contains(u) || zeta[u] >= seen.size() || seen[zeta[u]]) {
            return false;
        }
        seen[zeta[u]] = true;
    }
    return true;
}

bool equalClusterings(const Partition &zeta, const Partition &eta, const Graph &G) {
    for (const node u : G.nodeRange()) {
        if (!zeta.contains(u)) {
            throw std::invalid_argument("Zeta does not contain node " + std::to_string(u));
        }
        if (!eta.contains(u)) {
            throw std::invalid_argument("Eta does not contain node " + std::to_string(u));
        }
    }

    // number of edges on which the two partitions disagree
    count disagreeing = G.parallelSumForEdges([&](node u, node v) -> count {
        return zeta.inSameSubset(u, v) != eta.inSameSubset(u, v) ? 1 : 0;
    });
    return disagreeing == 0;
}

} // namespace GraphClusteringTools

} // namespace NetworKit
