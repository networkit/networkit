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

// Current behaviour:
// - Each subset of the partition that contains live nodes of G becomes one node of the
// communication graph
// - Partition subsets that only contain removed nodes or elements past G.upperNodeIdBound() have no
// effect
// - Edges with a 'none' endpoint are skipped silently, including edges between two 'none' nodes
// - Edges inside one subset are skipped as well
Graph communicationGraph(const Graph &graph, const Partition &zeta) {
    // Quick reject
    if (zeta.numberOfElements() < graph.numberOfNodes()) {
        throw std::invalid_argument("Partition is shorter than the number of nodes in the graph");
    }

    // Number the subsets that contain a live node of G in ascending order of their old ids,
    // the same numbering compact() produces. Subsets without live nodes get no id.
    std::vector<index> newId(zeta.upperBound(), noneIndex);
    graph.forNodes([&](node u) {
        // Ensure that all live nodes are inside zeta
        if (u >= zeta.numberOfElements()) {
            throw std::invalid_argument("Node " + std::to_string(u)
                                        + " is not inside the partition");
        }
        if (zeta[u] != noneIndex) {
            newId[zeta[u]] = 0; // mark as used
        }
    });

    count n = 0;
    for (index s = 0; s < zeta.upperBound(); ++s) {
        if (newId[s] != noneIndex) {
            newId[s] = n++;
        }
    }

    Graph commGraph(n, true);

    if (graph.isWeighted()) {
        DEBUG("weighted");

        graph.forEdges([&](node u, node v, edgeweight w) {
            if (zeta[u] != noneIndex && zeta[v] != noneIndex && zeta[u] != zeta[v]) {
                commGraph.increaseWeight(newId[zeta[u]], newId[zeta[v]], w);
                TRACE("increase weight of ", newId[zeta[u]], " and ", newId[zeta[v]], " by ", w);
            }
        });
    } else {
        DEBUG("not weighted");

        graph.forEdges([&](node u, node v) {
            if (zeta[u] != noneIndex && zeta[v] != noneIndex && zeta[u] != zeta[v]) {
                commGraph.increaseWeight(newId[zeta[u]], newId[zeta[v]], 1);
                TRACE("increase weight of ", newId[zeta[u]], " and ", newId[zeta[v]], " by 1");
            }
        });
    }

    return commGraph;
}

// Current behaviour:
// - Neighbour v with zeta[v] == none is never counted for a real cid, so edges to unassigned
//   nodes are silently ignored.
// - If cid == none, the function sums the edges from u to unassigned nodes. That is a count of
//   unassigned neighbours, not the degree of a cluster.
// - u's own assignment is never read.
edgeweight weightedDegreeWithCluster(const Graph &graph, const Partition &zeta, node u, index cid) {
    if (!graph.hasNode(u)) {
        throw std::invalid_argument("Node " + std::to_string(u) + " is not in the graph");
    }

    // Quick reject
    if (zeta.numberOfElements() < graph.numberOfNodes()) {
        throw std::invalid_argument("Partition is shorter than the number of nodes in the graph");
    }

    // Ensure that all live nodes are inside zeta
    for (node v = zeta.numberOfElements(); v < graph.upperNodeIdBound(); ++v) {
        if (graph.hasNode(v)) {
            throw std::invalid_argument("Node " + std::to_string(v)
                                        + " is not inside the partition");
        }
    }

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
    // Quick reject
    if (zeta.numberOfElements() < G.numberOfNodes()) {
        return false;
    }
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

    /*	index one = data[0];	// first subset id should be equal to all others
        // TODO: use iterator forEntries and pair-wise comparison?
        for (index e = 0; e < this->z; ++e) { // FIXME constructor initializes data with z+1, so <=
       is necessary. if (data[e] != one) { return false;
            }
        }
        return true;*/
}

bool isSingletonClustering(const Graph &G, const Partition &zeta) {
    // Quick reject
    if (zeta.numberOfElements() < G.numberOfNodes()) {
        return false;
    }
    // Fast path, only valid if G has no removed nodes
    if (G.numberOfNodes() == G.upperNodeIdBound() && G.numberOfNodes() == zeta.numberOfElements()) {
        return (zeta.numberOfSubsets() == G.numberOfNodes());
    }

    Partition singletonClustering(zeta.numberOfElements());
    singletonClustering.setUpperBound(zeta.upperBound());

    for (const node u : G.nodeRange()) {
        if (!zeta.contains(u)) {
            return false;
        }
        singletonClustering[u] = zeta[u];
    }

    return (singletonClustering.numberOfSubsets() == G.numberOfNodes());
}

// Current behaviour:
// - Debug build: an edge with a 'none' endpoint hits an assert in inSameSubset and aborts.
// - Release build: 'none' is compared like an ordinary subset id, so two 'none' endpoints count
//   as "same subset".
// - Node pairs without an edge, including isolated nodes, are never compared
bool equalClusterings(const Partition &zeta, const Partition &eta, const Graph &G) {
    // Quick reject
    if (zeta.numberOfElements() < G.numberOfNodes()) {
        throw std::invalid_argument("Partition is shorter than the number of nodes in the graph");
    }

    // Ensure that all live nodes are inside zeta and eta
    for (node u = zeta.numberOfElements(); u < G.upperNodeIdBound(); ++u) {
        if (G.hasNode(u)) {
            throw std::invalid_argument("Node " + std::to_string(u)
                                        + " is not inside partition zeta");
        }
    }
    for (node u = eta.numberOfElements(); u < G.upperNodeIdBound(); ++u) {
        if (G.hasNode(u)) {
            throw std::invalid_argument("Node " + std::to_string(u)
                                        + " is not inside partition eta");
        }
    }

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
