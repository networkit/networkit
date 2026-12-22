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
                                        + " is not inside the partition");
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

    // Remove the subsets that contain no live node of G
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

// Current behaviour:
// - Debug build: an edge with a 'none' endpoint hits an assert in inSameSubset and aborts.
// - Release build: 'none' is compared like an ordinary subset id, so two 'none' endpoints count
//   as "same subset".
// - Node pairs without an edge, including isolated nodes, are never compared
bool equalClusterings(const Partition &zeta, const Partition &eta, const Graph &G) {
    checkCoversLiveNodes(G, zeta);
    checkCoversLiveNodes(G, eta);

    bool eq = true;
    G.parallelForEdges([&](node u, node v) {
        if (zeta.inSameSubset(u, v)) {
            if (!eta.inSameSubset(u, v)) {
                eq = false;
            }
        } else {
            if (eta.inSameSubset(u, v)) {
                eq = false;
            }
        }
    });
    return eq;
}

} // namespace GraphClusteringTools

} // namespace NetworKit
