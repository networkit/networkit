
#ifndef NETWORKIT_GRAPH_GRAPH_TOOLS_HPP_
#define NETWORKIT_GRAPH_GRAPH_TOOLS_HPP_

#include <span>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include <tlx/unused.hpp>
#include <networkit/GlobalState.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/TopologicalSort.hpp>

namespace NetworKit {
namespace GraphTools {
template <class GraphT>
count computeMaxDegree(const GraphT &G, bool inDegree = false);

template <class GraphT>
typename GraphT::EdgeWeightT computeMaxWeightedDegree(const GraphT &G, bool inDegree = false);

/**
 * Returns the maximum out-degree of the graph.
 *
 * @param G The input graph.
 * @return The maximum out-degree of the graph.
 */
template <class GraphT>
count maxDegree(const GraphT &G) {
    return computeMaxDegree(G);
}

/**
 * Returns the maximum in-degree of the graph.
 *
 * @param G The input graph.
 * @return The maximum in-degree of the graph.
 */
template <class GraphT>
count maxInDegree(const GraphT &G) {
    return computeMaxDegree(G, true);
}

/**
 * Returns the maximum weighted out-degree of the graph.
 *
 * @param G The input graph.
 * @return Maximum weighted degree of the graph.
 */
template <class GraphT>
GraphT::EdgeWeightT maxWeightedDegree(const GraphT &G) {
    return computeMaxWeightedDegree(G);
}

/**
 * Returns the maximum weighted in-degree of the graph.
 *
 * @param G The input graph.
 * @return Maximum weighted in degree of the graph.
 */
template <class GraphT>
GraphT::EdgeWeightT maxWeightedInDegree(const GraphT &G) {
    return computeMaxWeightedDegree(G, true);
}

/**
 * Returns a random node of the input graph.
 *
 * @param G The input graph.
 * @return A random node.
 */
template <class GraphT>
GraphT::NodeT randomNode(const GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    if (!G.numberOfNodes())
        return NullNodeId<NodeT>;

    auto &gen = Aux::Random::getURNG();
    std::uniform_int_distribution<NodeT> distr{NodeT{0},
                                               static_cast<NodeT>(G.upperNodeIdBound() - 1)};
    NodeT v;

    do {
        // When there are many deleted nodes, we might call Aux::Random::integer
        // many times, and it is very expensive.
        v = distr(gen);
    } while (!G.hasNode(v));

    return v;
}

/**
 * Returns n distinct random nodes of the input graph.
 *
 * @param G The input graph.
 * @param n The number of desired nodes.
 * @return A vector of n distinct random nodes.
 */
template <class GraphT>
std::vector<typename GraphT::NodeT> randomNodes(const GraphT &G, count n);

/**
 * Returns a random neighbor of node @a u. Returns none if degree is zero.
 *
 * @param G The input graph.
 * @param u Node.
 * @return A random neighbor of @a u.
 */
template <class GraphT>
GraphT::NodeT randomNeighbor(const GraphT &G, typename GraphT::NodeT u) {
    if (!G.degree(u))
        return NullNodeId<typename GraphT::NodeT>;

    return G.getIthNeighbor(u, Aux::Random::integer(G.degree(u) - 1));
}

/**
 * Returns a random edge. By default a random node u is chosen and then
 * some random neighbor v. So the probability of choosing (u, v) highly
 * depends on the degree of u. Setting uniformDistribution to true, will
 * give you a real uniform distributed edge, but will be slower.
 * Exp. time complexity: O(1) for uniformDistribution = false, O(n) otherwise.
 *
 * @param G The input graph.
 * @param uniformDistribution Whether the random edge should be extracted uniformly at
 * random.
 * @return std::pair<node, node> A random edge.
 */
template <class GraphT>
std::pair<typename GraphT::NodeT, typename GraphT::NodeT>
randomEdge(const GraphT &G, bool uniformDistribution = false);

/**
 * Returns a vector with @a nr random edges. The edges are chosen uniformly
 * random.
 *
 * @param G The input graph.
 * @param nr The number of random edges to be returned.
 * @return std::vector<std::pair<node, node>> Vector with random edges.
 */
template <class GraphT>
std::vector<std::pair<typename GraphT::NodeT, typename GraphT::NodeT>> randomEdges(const GraphT &G,
                                                                                   count nr);

/**
 * Efficiently removes all the edges adjacent to a set of nodes that is
 * not connected to the rest of the graph. This is meant to optimize the
 * Kadabra algorithm.
 *
 * @param G The input graph.
 * @param first Start of the range that contains the nodes in the set.
 * @param last End of the range that contains the nodes in the set.
 * is isolated from the rest of the graph.
 */
template <class InputIt>
void removeEdgesFromIsolatedSet(Graph &G, InputIt first, InputIt last) {
    count removedEdges = 0;
    while (first != last) {
        const auto u = *first++;
        removedEdges += G.degree(u);
        G.removePartialOutEdges(unsafe, u);
        if (G.isDirected()) {
            G.removePartialInEdges(unsafe, u);
        }
    }

    G.setEdgeCount(unsafe, G.numberOfEdges() - (G.isDirected() ? removedEdges : removedEdges / 2));
}

/**
 * Returns the number of nodes and the number of edges of the input graph.
 *
 * @param G The input graph.
 * @return std::pair<count, count> with the number of nodes and the number
 * of edges of the input graph.
 */
template <class GraphT>
std::pair<count, count> size(const GraphT &G) noexcept {
    return {G.numberOfNodes(), G.numberOfEdges()};
}

/**
 * Return the density of the input graph.
 *
 * @param G The input graph.
 *
 * @return double The density of the input graph.
 */
template <class GraphT>
double density(const GraphT &G) noexcept {
    if (G.numberOfNodes() <= 1)
        return 0;
    const auto n = static_cast<double>(G.numberOfNodes());
    const auto m =
        static_cast<double>((G.numberOfEdges() - G.numberOfSelfLoops()) * (G.isDirected() ? 1 : 2));
    return m / (n * (n - 1));
}

/**
 * Returns the volume of the input graph.
 *
 * @param G The input graph.
 * @return Volume of the graph.
 */
template <class GraphT>
auto volume(const GraphT &G) -> std::common_type_t<typename GraphT::EdgeWeightT, double> {
    using WeightSumT = std::common_type_t<typename GraphT::EdgeWeightT, double>;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    using NodeT = typename GraphT::NodeT;

    WeightSumT result = 0;
    G.forEdges([&](NodeT, NodeT, EdgeWeightT weight, edgeid) {
        result += static_cast<WeightSumT>(weight);
    });
    return G.isDirected() ? result : result * WeightSumT{2};
}

/**
 * Returns the volume (sum of the weighted out-degree of all nodes) of a range
 * of nodes. Self-loops are counted twice in undirected graphs.
 *
 * @param G The input graph.
 * @param first,last The range of nodes to insert
 * @return Volume of the graph.
 */
template <class InputIt, typename GraphT>
auto volume(const GraphT &G, InputIt first,
            InputIt last) -> std::common_type_t<typename GraphT::EdgeWeightT, double> {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    using WeightSumT = std::common_type_t<EdgeWeightT, double>;
    WeightSumT outVolume = 0;

    for (; first != last; ++first) {
        const NodeT u = *first;
        G.forNeighborsOf(u, [&](NodeT, NodeT v, EdgeWeightT weight, edgeid) {
            const WeightSumT value = static_cast<WeightSumT>(weight);
            outVolume += !G.isDirected() && u == v ? WeightSumT{2} * value : value;
        });
    }

    return outVolume;
}

/**
 * Returns the inVolume (sum of the weighted in-degree of all nodes) of a range
 * of nodes. Self-loops are counted twice in undirected graphs.
 *
 * @param G The input graph.
 * @param first,last The range of nodes to insert
 * @return inVolume of the subgraph.
 */
template <class InputIt, typename GraphT>
auto inVolume(const GraphT &G, InputIt first,
              InputIt last) -> std::common_type_t<typename GraphT::EdgeWeightT, double> {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    using WeightSumT = std::common_type_t<EdgeWeightT, double>;
    WeightSumT inVolume = 0;

    for (; first != last; ++first) {
        const NodeT u = *first;
        G.forInNeighborsOf(u, [&](NodeT, NodeT v, EdgeWeightT weight, edgeid) {
            const WeightSumT value = static_cast<WeightSumT>(weight);
            inVolume += !G.isDirected() && u == v ? WeightSumT{2} * value : value;
        });
    }

    return inVolume;
}

/**
 * Copies all nodes of the input graph to a new graph (edges are not copied).
 *
 * @param G The input graph.
 *
 * @return Graph with the same nodes as the input graph (and without any edge).
 */
template <typename GraphT>
GraphT copyNodes(const GraphT &G) {
    GraphT C(G.upperNodeIdBound(), G.isWeighted(), G.isDirected());
    for (typename GraphT::NodeT u = 0; u < G.upperNodeIdBound(); ++u) {
        if (!G.hasNode(u)) {
            C.removeNode(u);
        }
    }
    return C;
}
/**
 * Returns an induced subgraph of the input graph (including potential edge weights/directions)
 *
 * The subgraph contains all given nodes and all edges which have both end points in nodes.
 *
 * @param G The input graph.
 * @param nodes The nodes of the induced subgraph.
 *
 * @return Induced subgraph.
 */
template <typename GraphT>
GraphT subgraphFromNodes(const GraphT &G, const std::unordered_set<typename GraphT::NodeT> &nodes);

/**
 * Returns an induced subgraph of the input graph (including potential edge weights/directions)
 *
 * The subgraph contains all nodes in the given node range and all edges which have both end points
 * in nodes.
 *
 * @param G The input graph.
 * @param first,last The range of nodes of the induced subgraph.
 * @param compact If the resulting graph shall have compact, continuous node ids, alternatively,
 * node ids of the input graph are kept.
 *
 * @return Induced subgraph.
 */
template <class InputIt, typename GraphT>
GraphT subgraphFromNodes(const GraphT &G, InputIt first, InputIt last, bool compact = false) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    count subgraphIdBound = 0;
    std::unordered_map<NodeT, NodeT> reverseMapping;

    if (compact) {
        for (InputIt it = first; it != last; ++it) {
            reverseMapping[*it] = static_cast<NodeT>(subgraphIdBound);
            ++subgraphIdBound;
        }
    } else {
        subgraphIdBound = G.upperNodeIdBound();
    }

    GraphT S(subgraphIdBound, G.isWeighted(), G.isDirected());

    if (compact) {
        for (const auto &[u, localU] : reverseMapping) {
            G.forNeighborsOf(u, [&](NodeT, NodeT v, EdgeWeightT weight, edgeid) {
                if (!G.isDirected() && u > v)
                    return;

                const auto vMapping = reverseMapping.find(v);
                if (vMapping != reverseMapping.end())
                    S.addEdge(localU, vMapping->second, weight);
            });
        }
    } else {
        // First, delete all nodes
        for (NodeT u = 0; u < G.upperNodeIdBound(); ++u) {
            S.removeNode(u);
        }

        // Restore all given nodes
        for (InputIt it = first; it != last; ++it) {
            S.restoreNode(*it);
        }

        G.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid) {
            if (S.hasNode(u) && S.hasNode(v)) {
                S.addEdge(u, v, weight);
            }
        });
    }

    return S;
}

template <typename GraphT>
GraphT subgraphFromNodes(const GraphT &G, const std::unordered_set<typename GraphT::NodeT> &nodes) {
    return subgraphFromNodes(G, nodes.begin(), nodes.end(), false);
}

/**
 * Returns an induced subgraph of this graph (including potential edge weights/directions)
 *
 * There a two relevant sets of nodes:
 *  - Nodes are such passed as arguments.
 *  - Neighbors are empty by default.
 *
 * The subgraph contains all nodes in Nodes + Neighbors and all edges which have one end point
 * in Nodes and the other in Nodes or Neighbors.
 *
 * @param G The input graph.
 * @param nodes Nodes of the induced subgraph.
 * @param includeOutNeighbors If set to true, all out-neighbors will also be included.
 * @param includeInNeighbors If set to true, all in-neighbors will also be included
 * (relevant only for directed graphs).
 *
 * @return Induced subgraph.
 */
template <class GraphT>
GraphT subgraphAndNeighborsFromNodes(const GraphT &G,
                                     const std::unordered_set<typename GraphT::NodeT> &nodes,
                                     bool includeOutNeighbors = false,
                                     bool includeInNeighbors = false);

/**
 * Returns an undirected copy of the input graph.
 *
 * @param G The input graph.
 *
 * @return Undirected copy of the input graph.
 */
template <class GraphT>
GraphT toUndirected(const GraphT &G) {
    if (!G.isDirected()) {
        WARN("The graph is already undirected");
    }

    return GraphT(G, G.isWeighted(), false);
}

/**
 * Return an unweighted copy of the input graph.
 *
 * @param G The input graph.
 *
 * @return Unweighted copy of the input graph.
 */
template <class GraphT>
GraphT toUnweighted(const GraphT &G) {
    if (!G.isWeighted()) {
        WARN("The graph is already unweighted");
    }

    return GraphT(G, false, G.isDirected(), G.hasEdgeIds());
}

/**
 * Return a weighted copy of the input graph.
 *
 * @param G The input graph.
 *
 * @return Weighted copy of the input graph.
 */
template <class GraphT>
GraphT toWeighted(const GraphT &G) {
    if (G.isWeighted()) {
        WARN("The graph is already weighted");
    }

    return GraphT(G, true, G.isDirected(), G.hasEdgeIds());
}

/**
 * Returns the transpose of the input graph. The graph must be directed.
 *
 * @param G The input graph.
 *
 * @return Transpose of the input graph.
 */
template <class GraphT>
GraphT transpose(const GraphT &G);

/**
 * Appends graph @a G1 to graph @a G as a new subgraph. Performs node id remapping.
 *
 * @param G Graph where @G1 will be appended to.
 * @param G1 Graph that will be appended to @a G.
 */
template <class GraphT>
void append(GraphT &G, const GraphT &G1);

/**
 * Modifies graph @a G to be the union of it and graph @a G1.
 * Nodes with the same ids are identified with each other.
 *
 * @param G Result of the merge.
 * @param G1 Graph that will be merged with @a G.
 */
template <class GraphT>
void merge(GraphT &G, const GraphT &G1);

/**
 * Computes a graph with the same structure but with continuous node ids.
 * @param  graph     The graph to be compacted.
 * @param  nodeIdMap The map providing the information about the node ids.
 * @return           Returns a compacted Graph.
 */
template <typename GraphT>
GraphT getCompactedGraph(const GraphT &graph, const std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT> &nodeIdMap);

/**
 * Rename nodes in a graph using a callback which translates each old id to a new one.
 * For each node u in input graph, oldIdToNew(u) < numNodes.
 *
 * @param graph Input graph.
 * @param numNodes    Number of nodes in the output graph.
 * @param oldIdToNew  Translate old id to new ones. Must be thread-safe
 * @param skipNode    Skip all nodes (and incident edges) for old node
 *                    ids u where deleteNode(u) == true, Must be thread-safe
 * @param preallocate Preallocates memory before adding neighbors
 *                    (Preallocation does not account for deleted nodes
 *                    and hence may need more memory)
 *
 * @node preallocate is currently not implemented
 */
template <typename UnaryIdMapper, typename SkipEdgePredicate, typename GraphT>
GraphT getRemappedGraph(const GraphT &graph, count numNodes, UnaryIdMapper &&oldIdToNew,
                       SkipEdgePredicate &&skipNode, bool preallocate = true) {
    using NodeT = GraphT::NodeT;
    using EdgeWeightT = GraphT::EdgeWeightT;
    tlx::unused(preallocate); // TODO: Add perallocate as soon as Graph supports it

#ifndef NDEBUG
    graph.forNodes([&](NodeT u) { assert(skipNode(u) || oldIdToNew(u) < numNodes); });
#endif // NDEBUG

    const auto directed = graph.isDirected();
    GraphT Gnew(numNodes, graph.isWeighted(), directed);

    graph.forNodes([&](const NodeT u) { // TODO: Make parallel when graph support addHalfEdge
        if (skipNode(u))
            return;

        const NodeT mapped_u = oldIdToNew(u);
        graph.forNeighborsOf(u, [&](NodeT, NodeT v, EdgeWeightT ew, edgeid) {
            if (!directed && v < u)
                return;
            if (skipNode(v))
                return;

            const NodeT mapped_v = oldIdToNew(v);
            Gnew.addEdge(mapped_u, mapped_v, ew);
        });
    });

    return Gnew;
}

template <typename GraphT, typename UnaryIdMapper>
GraphT getRemappedGraph(const GraphT &graph, count numNodes, UnaryIdMapper &&oldIdToNew,
                       bool preallocate = true) {
    using NodeT = GraphT::NodeT;
    return getRemappedGraph(
        graph, numNodes, std::forward<UnaryIdMapper>(oldIdToNew), [](NodeT) { return false; },
        preallocate);
}

/**
 * Computes a map of node ids.
 * @param	graph	The graph of which the node id map is wanted.
 * @return			Returns the node id map.
 */
template <typename GraphT>
std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT>
getContinuousNodeIds(const GraphT &graph);

/**
 * Computes a map of random node ids
 * @param	graph	The graph of which the node id map is wanted.
 * @return		Returns the node id map.
 */
template <typename GraphT>
std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT>
getRandomContinuousNodeIds(const GraphT &graph);

/**
 * Inverts a given mapping of node ids from a graph with deleted nodes to continuous node ids.
 * @param 	nodeIdMap	The mapping from node ids with gaps to continuous node ids (i.e. from
 * @getContinuousNodeIds)
 * @param 	G 			The compacted graph (currently only needed for the upper node id bound)
 * @return 				A vector of nodes id where the index is the node id of the compacted graph
 * and the value is the node id of the noncontinuous graph.
 */
template <typename GraphT>
std::vector<typename GraphT::NodeT> invertContinuousNodeIds(
    const std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT> &nodeIdMap,
    const GraphT &G);

/**
 * Constructs a new graph that has the same node ids as before it was compacted.
 * @param  invertedIdMap The node id mapping from continuous node ids to noncontinuous node ids.
 * @param  G             The compacted graph.
 * @return               The original graph.
 */
template <typename GraphT>
GraphT restoreGraph(std::span<const typename GraphT::NodeT> invertedIdMap, const GraphT &G);

/**
 * Augments the input graph in-place as required by ForestCentrality. With respect to the input
 * graph G, the augmented graph has a new root node connected to all the other nodes in the graph.
 */
template <typename GraphT>
typename GraphT::NodeT augmentGraph(GraphT &G);

/**
 * Constructs an augmented graph as required by ForestCentrality. With respect to the input graph G,
 * the augmented graph has a new root node connected to all the other nodes in the graph.
 */
template <typename GraphT>
std::pair<GraphT, typename GraphT::NodeT> createAugmentedGraph(const GraphT &G);

/**
 * Sorts the adjacency arrays by increasing or decreasing edge weight. Edge ids are used
 * to break ties.
 *
 * @param G The input graph.
 * @param decreasing If true the adjacency arrays are sorted by non-increasing edge weights, if
 * false, the adjacency arrays are sorted by non-decreasing edge weights. Ties are broken by
 * using node ids.
 */
template <typename GraphT>
void sortEdgesByWeight(GraphT &G, bool decreasing = false);

/**
 * Given a directed graph G, the topology sort algorithm creates one valid topology order of nodes.
 * Undirected graphs are not accepted as input, since a topology sort is a linear ordering of
 * vertices such that for every edge u -> v, node u comes before v in the ordering.
 * Node ids must either be continuous or you must provide a continuous node id mapping.
 *
 * This is a helper function. Instead of calling it via GraphTools, it is also possible to create a
 * TopologicalSort-object from the base-class.
 * @param   G               Directed input graph
 * @return                  A vector of node-ids sorted according to their topology.
 */
template <typename GraphT>
std::vector<typename GraphT::NodeT> topologicalSort(const GraphT &G);

/**
 * Given a directed graph G, the topology sort algorithm creates one valid topology order of nodes.
 * Undirected graphs are not accepted as input, since a topology sort is a linear ordering of
 * vertices such that for every edge u -> v, node u comes before v in the ordering.
 * Node ids must either be continuous or you must provide a continuous node id mapping.
 *
 * This is a helper function. Instead of calling it via GraphTools, it is also possible to create a
 * TopologicalSort-object from the base-class.
 * @param   G               Directed input graph
 * @param   nodeIdMapping   Optional continuous node id mapping
 * @param   checkMapping    Check whether the given node id map is continuous.
 * @return                  A vector of node-ids sorted according to their topology.
 */
template <typename GraphT>
std::vector<typename GraphT::NodeT> topologicalSort(
    const GraphT &G,
    const typename GenericTopologicalSort<GraphT>::NodeIdMapping &nodeIdMapping,
    bool checkMapping = false);

[[deprecated("Use topologicalSort<Graph>(...) instead.")]]
std::vector<node> topologicalSort(
    const Graph &G, const std::unordered_map<node, node> &nodeIdMapping,
    bool checkMapping = false);

/**
 * Randomizes the weights of the given graph. The weights are uniformly distributed in
 * the range [0, 1] by default, unless a different distribution is provided. However it
 * is only strictly in-place for already weighted graphs. For unweighted graphs a copy is
 * created before randomizing weights.
 *
 * @param   G           Directed input graph
 * @param   distr       Random distribution
 */
template <class Distribution = std::uniform_real_distribution<edgeweight>>
void randomizeWeights(Graph &G, Distribution distr = std::uniform_real_distribution<edgeweight>{
                                    0, std::nexttoward(1.0, 2.0)}) {
    if (!G.isWeighted())
        G = toWeighted(G);
#pragma omp parallel
    {
        std::mt19937 gen;
        // each thread is given is own seed
        const auto baseSeed =
            (GlobalState::getGlobalSeed() != 0 && !GlobalState::getSeedUseThreadId())
                ? Aux::Random::integer()
                : Aux::Random::getSeed();

// static combined with giving each thread its own seed ensures that this process is determinisc
#pragma omp for schedule(static)
        for (omp_index u = 0; u < G.upperNodeIdBound(); ++u) {
            // we use the hash of the origin node so that the weights are independent
            // of  processing order
            gen.seed(std::hash<node>()(u) + 0x9e3779b9 + (baseSeed << 6) + (baseSeed >> 2));
            index j = 0;
            G.forEdgesOf(u, [&](node v) {
                if (u > v && !G.isDirected()) { // avoid visiting edges twice in undirected graphs
                    ++j;
                    return;
                }
                edgeweight ew = distr(gen);
                G.setWeightAtIthNeighbor(Unsafe{}, u, j, ew);
                ++j;
                index k = 0;
                // we need to set the other direction of the edge to the same weight
                if (G.isDirected()) {
                    G.forInEdgesOf(v, [&](node w) {
                        if (w == u) {
                            G.setWeightAtIthInNeighbor(Unsafe{}, v, k, ew);
                        }
                        ++k;
                    });
                } else if (u != v) {
                    G.forEdgesOf(v, [&](node w) {
                        if (w == u) {
                            G.setWeightAtIthNeighbor(Unsafe{}, v, k, ew);
                        }
                        ++k;
                    });
                }
            });
        }
    }
}

/**
 * Implements a BFS-based algorithm to check whether a given graph is bipartite.
 * A graph is bipartite if its vertices can be divided into two disjoint sets such that
 * no two adjacent vertices belong to the same set.
 *
 * This algorithm uses a Breadth-First Search (BFS) traversal to attempt a two-coloring
 * of the graph. If a conflict is found (i.e., two adjacent nodes are assigned the same
 * color), the graph is not bipartite.
 *
 * The algorithm runs in O(V + E) time complexity, where:
 * - V is the number of vertices.
 * - E is the number of edges.
 *
 * @param  graph The input graph to check for bipartiteness. The graph should be undirected.
 * @throws std::runtime_error if the input graph is directed, as bipartiteness is
 *         typically defined for undirected graphs.
 * @returns true if the graph is bipartite, else false
 */
template <typename GraphT>
bool isBipartite(const GraphT &graph);

} // namespace GraphTools

} // namespace NetworKit

#include "GraphToolsImpl.hpp"

#endif // NETWORKIT_GRAPH_GRAPH_TOOLS_HPP_
