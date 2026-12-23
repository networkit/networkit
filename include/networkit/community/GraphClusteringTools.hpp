/*
 * GraphClusteringTools.hpp
 */

#ifndef NETWORKIT_COMMUNITY_GRAPH_CLUSTERING_TOOLS_HPP_
#define NETWORKIT_COMMUNITY_GRAPH_CLUSTERING_TOOLS_HPP_

#include <networkit/graph/Graph.hpp>
#include <networkit/structures/Partition.hpp>

namespace NetworKit {

/**
 * @ingroup community
 */
namespace GraphClusteringTools {

/**
 * Get the imbalance of clusters in the given partition zeta.
 *
 * @param zeta Input partition
 * @return total imbalance between clusters
 * @throws std::runtime_error if the partition has no subsets
 */
float getImbalance(const Partition &zeta);

/**
 * Get the imbalance of clusters in the given partition zeta compared to a given graph.
 *
 * @param zeta Input partition
 * @param graph Input graph
 * @return total imbalance between clusters
 * @throws std::runtime_error if the partition has no subsets
 */
float getImbalance(const Partition &zeta, const Graph &graph);

/**
 * Get the communication graph for a given graph and a partition zeta. Entries of zeta beyond the
 * node ids of the graph are ignored. A communication graph consists of one node for each subset id
 * of the partition, so node s is subset s. Subsets that contain no live node of the graph are
 * removed nodes. To get consecutive node ids, call zeta.compact() before communicationGraph. The
 * edges between nodes in the communication graph account for the total edge weight for all edges
 * between two clusters. Edges with an unassigned endpoint are ignored. For unweighted graphs, the
 * edge weight in the communication graph is equal to the number of edges between two clusters.
 *
 * @param graph The input graph
 * @param zeta Partition, which contains information about clusters in the graph
 * @return communication graph
 * @throws std::invalid_argument if a live node of the graph has no entry in zeta or if the subset
 * id of a live node is not below zeta.upperBound()
 */
Graph communicationGraph(const Graph &graph, const Partition &zeta);

/**
 * Get weightedDegree of node u for a cluster (represented by a partition zeta) of index cid.
 * Entries of zeta beyond the node ids of the graph are ignored. Unassigned neighbors of u are
 * ignored, unless cid is none. In that case, the weighted degree sums the weights of the edges from
 * u to its unassigned neighbors. The assignment of u can be none.
 *
 * @param graph The input graph
 * @param zeta Partition, which contains information about clusters in the graph
 * @param u node
 * @param cid index of cluster
 * @return weighted degree of node u for cluster index cid
 * @throws std::invalid_argument if u is not a node of the graph or if a node of the graph has no
 * entry in zeta
 */
edgeweight weightedDegreeWithCluster(const Graph &graph, const Partition &zeta, node u, index cid);

/**
 * Check whether a partition zeta is a proper clustering for a given graph G. Entries of zeta beyond
 * the node ids of G are ignored.
 *
 * @param G The input graph
 * @param zeta Partition, which contains information about clusters in G
 * @return True if the partition is a proper clustering, False if not
 */
bool isProperClustering(const Graph &G, const Partition &zeta);

/**
 * Check whether a partition zeta is a proper singleton clustering for a given graph G. Entries of
 * zeta beyond the node ids of G are ignored.
 *
 * @param G The input graph
 * @param zeta Partition, which contains information about clusters in G
 * @return True if the partition is a proper singleton clustering, False if not
 */
bool isSingletonClustering(const Graph &G, const Partition &zeta);

/**
 * Check whether a partition zeta is a proper one clustering for a given graph G. Entries of zeta
 * beyond the node ids of G are ignored.
 *
 * @param G The input graph
 * @param zeta Partition, which contains information about clusters in G
 * @return True if the partition is a proper one clustering, False if not
 */
bool isOneClustering(const Graph &G, const Partition &zeta);

/**
 * Check whether two partitions zeta and eta agree on every edge of a given graph G. All live nodes
 * of G must have an entry in both partitions and the entries cannot be none, i.e. zeta and eta must
 * be proper clusterings for G. Entries of zeta and eta beyond the node ids of G are ignored.
 * Disclaimer: Node pairs without an edge, including isolated nodes, are never compared.
 *
 * @param G The input graph
 * @param zeta Partition, which contains information about clusters in G
 * @param eta Partition, which contains information about clusters in G
 * @return True if the partitions agree on every edge of G, False if not
 * @throws std::invalid_argument if zeta or eta are not proper clusterings for G
 */
bool equalClusterings(const Partition &zeta, const Partition &eta, const Graph &G);

} // namespace GraphClusteringTools

} // namespace NetworKit

#endif // NETWORKIT_COMMUNITY_GRAPH_CLUSTERING_TOOLS_HPP_
