#ifndef NETWORKIT_GRAPH_GRAPH_TOOLS_IMPL_HPP_
#define NETWORKIT_GRAPH_GRAPH_TOOLS_IMPL_HPP_

#include <algorithm>
#include <limits>
#include <queue>
#include <span>
#include <stdexcept>
#include <networkit/Globals.hpp>

namespace NetworKit::GraphTools {

namespace Impl {

template <class GraphT>
count computeMaxDegree(const GraphT &G, bool inDegree) {
    count result = 0;
#ifndef NETWORKIT_OMP2
#pragma omp parallel for reduction(max : result)
    for (omp_index u = 0; u < static_cast<omp_index>(G.upperNodeIdBound()); ++u) {
        if (!G.hasNode(u)) {
            continue;
        }
        result = std::max(result, inDegree ? G.degreeIn(u) : G.degreeOut(u));
    }
#else
    G.forNodes([&](const typename GraphT::NodeT u) {
        result = std::max(result, inDegree ? G.degreeIn(u) : G.degreeOut(u));
    });
#endif // NETWORKIT_OMP2
    return result;
}

template <class GraphT>
typename GraphT::EdgeWeightT computeMaxWeightedDegree(const GraphT &G, bool inDegree) {
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    if (G.numberOfNodes() == 0) {
        return 0;
    }
    EdgeWeightT result = std::numeric_limits<EdgeWeightT>::lowest();
    if constexpr (std::numeric_limits<EdgeWeightT>::has_infinity) {
        result = -std::numeric_limits<EdgeWeightT>::infinity();
    }
#ifndef NETWORKIT_OMP2
#pragma omp parallel for reduction(max : result)
    for (omp_index u = 0; u < static_cast<omp_index>(G.upperNodeIdBound()); ++u) {
        if (!G.hasNode(u)) {
            continue;
        }
        result = std::max(result, inDegree ? G.weightedDegreeIn(u) : G.weightedDegree(u));
    }
#else
    G.forNodes([&](const typename GraphT::NodeT u) {
        result = std::max(result, inDegree ? G.weightedDegreeIn(u) : G.weightedDegree(u));
    });
#endif // NETWORKIT_OMP2
    return result;
}

} // namespace Impl

template <class GraphT>
std::vector<typename GraphT::NodeT> randomNodes(const GraphT &G, count n) {
    using NodeT = typename GraphT::NodeT;
    // Reject oversized samples before complement sampling can underflow.
    if (n > G.numberOfNodes()) {
        throw std::invalid_argument(
            "GraphTools::randomNodes: n must not exceed the number of nodes in the graph");
    }
    std::vector<NodeT> selectedNodes;
    // This vector is indexed by node ID, which can exceed the number of live nodes.
    std::vector<bool> alreadySelected(G.upperNodeIdBound(), false);

    if (n == G.numberOfNodes()) {
        selectedNodes.insert(selectedNodes.begin(), G.nodeRange().begin(), G.nodeRange().end());
    } else if (n > G.numberOfNodes() / 2) { // in order to minimize the calls to randomNode
        // we randomize the ones that aren't pivot
        // if the are more to be selected than not-selected
        for (count i = 0; i < G.numberOfNodes() - n; ++i) { // we have to sample distinct nodes
            NodeT v = GraphTools::randomNode(G);
            while (alreadySelected[v]) {
                v = GraphTools::randomNode(G);
            }
            alreadySelected[v] = true;
        }

        for (const auto sample : G.nodeRange()) {
            if (!alreadySelected[sample]) { // recall that we selected the non-pivot nodes
                selectedNodes.push_back(sample);
                if (selectedNodes.size() == n)
                    break;
            }
        }
    } else {
        for (count i = 0; i < n; ++i) { // we have to selected distinct nodes
            NodeT v = GraphTools::randomNode(G);
            while (alreadySelected[v]) {
                v = GraphTools::randomNode(G);
            }
            selectedNodes.push_back(v);
            alreadySelected[v] = true;
        }
    }
    return selectedNodes;
}

template <class GraphT>
std::pair<typename GraphT::NodeT, typename GraphT::NodeT> randomEdge(const GraphT &G,
                                                                     bool uniformDistribution) {
    using NodeT = typename GraphT::NodeT;
    if (!G.numberOfEdges()) {
        throw std::runtime_error("Error: the graph has no edges!");
    }

    if (uniformDistribution) {
        const auto degree = [&G](NodeT u) -> count { return G.hasNode(u) ? G.degree(u) : 0; };

        /*
         * The simple idea here is to interpret all neighborhoods next to each other, resulting
         * in a virtual vector of size m. Then we draw a random index and return the edge.
         * For undirected edges, the vector has size 2m; but the idea remains. There is one minor
         * complication for undirected edges with self-loops: each edge {u,v} with u != v is stored
         * twice (once in the neighborhood of u, once in v) but a loop (u, u) is only stored once.
         * To equalize the probabilities we reject edges {u,v} with u > v and try again. This leads
         * to less than two expected trails in and is only done for undirected graphs with
         * self-loops.
         */

        do {
            const auto upper =
                G.isDirected() ? G.numberOfEdges() : 2 * G.numberOfEdges() - G.numberOfSelfLoops();
            auto idx = Aux::Random::index(upper);

            NodeT u, v;

            if (idx > upper / 2) {
                // assuming degrees are somewhat distributed uniformly, it's better to start with
                // larger nodes for large indices. In this case we have to mirror the index:
                idx = (upper - 1) - idx;

                for (u = static_cast<NodeT>(G.upperNodeIdBound() - 1); idx >= degree(u); --u) {
                    idx -= degree(u);
                }

                v = G.getIthNeighbor(u, degree(u) - 1 - idx);

            } else {
                for (u = 0; idx >= degree(u); ++u) {
                    assert(u < G.upperNodeIdBound());
                    idx -= degree(u);
                }

                v = G.getIthNeighbor(u, idx);
            }

            if (G.numberOfSelfLoops() && !G.isDirected() && u > v)
                // reject (see above)
                continue;

            return {u, v};
        } while (true);
    }

    NodeT u; // we will return edge (u, v)

    // fast way, but not a uniform random edge!
    do {
        u = GraphTools::randomNode(G);
    } while (!G.degree(u));

    const NodeT v = GraphTools::randomNeighbor(G, u);

    return {u, v};
}

template <class GraphT>
std::vector<std::pair<typename GraphT::NodeT, typename GraphT::NodeT>> randomEdges(const GraphT &G,
                                                                                   count nr) {
    using NodeT = typename GraphT::NodeT;
    if (!nr)
        return {};

    if (!G.numberOfEdges()) {
        throw std::runtime_error(
            "Graph has no edges to sample from. Add edges to the graph first.");
    }

    std::vector<std::pair<NodeT, NodeT>> edges;

    auto &gen = Aux::Random::getURNG();
    std::vector<count> outDeg(G.upperNodeIdBound());
    G.forNodes([&outDeg, &G](const NodeT u) { outDeg[u] = G.degree(u); });

    std::discrete_distribution<count> distribution(outDeg.begin(), outDeg.end());

    for (index i = 0; i < nr; i++) {
        NodeT u, v; // we will pick edge (u, v)
        if (G.isDirected()) {
            u = static_cast<NodeT>(distribution(gen));
            // should always be the case as  without
            // edges should have probability 0
            assert(G.degree(u));
            v = randomNeighbor(G, u);
        } else {
            // self-loops which appear only once in the outEdge arrays
            // easiest way it to ignore edges (u, v) with u > v
            do {
                u = distribution(gen);
                // should always be the case as  without
                // edges should have probability 0
                assert(G.degree(u));
                v = randomNeighbor(G, u);
            } while (u > v);
        }
        edges.emplace_back(u, v);
    }

    return edges;
}

template <class GraphT>
GraphT transpose(const GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    if (!G.isDirected()) {
        throw std::runtime_error("The transpose of an undirected graph is "
                                 "identical to the original graph.");
    }

    GraphT GTranspose(G.upperNodeIdBound(), G.isWeighted(), true);

    // prepare edge id storage if input has indexed edges
    if (G.hasEdgeIds()) {
        GTranspose.indexEdges();
    }

#pragma omp parallel for
    for (omp_index u = 0; u < static_cast<omp_index>(G.upperNodeIdBound()); ++u) {
        if (G.hasNode(u)) {
            GTranspose.preallocateDirected(u, G.degreeIn(u), G.degreeOut(u));

            G.forInEdgesOf(u, [&](NodeT, NodeT v, EdgeWeightT w, edgeid id) {
                GTranspose.addPartialOutEdge(unsafe, u, v, w, id);
            });

            G.forEdgesOf(u, [&](NodeT, NodeT v, EdgeWeightT w, edgeid id) {
                GTranspose.addPartialInEdge(unsafe, u, v, w, id);
            });

        } else {
#pragma omp critical
            GTranspose.removeNode(u);
        }
    }

    GTranspose.setEdgeCount(unsafe, G.numberOfEdges());
    GTranspose.setNumberOfSelfLoops(unsafe, G.numberOfSelfLoops());
    GTranspose.setUpperEdgeIdBound(unsafe, G.upperEdgeIdBound());
    assert(GTranspose.checkConsistency());

    return GTranspose;
}

template <class GraphT>
void append(GraphT &G, const GraphT &G1) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    std::unordered_map<NodeT, NodeT> nodeMap;
    G1.forNodes([&](NodeT u) {
        NodeT u_ = G.addNode();
        nodeMap[u] = u_;
    });

    if (G.isWeighted()) {
        G1.forEdges([&](NodeT u, NodeT v, EdgeWeightT ew, edgeid) {
            G.addEdge(nodeMap[u], nodeMap[v], ew);
        });
    } else {
        G1.forEdges([&](NodeT u, NodeT v) { G.addEdge(nodeMap[u], nodeMap[v]); });
    }
}

template <class GraphT>
void merge(GraphT &G, const GraphT &G1) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    if (G1.upperNodeIdBound() > G.upperNodeIdBound()) {
        const NodeT prevBound = G.upperNodeIdBound();
        for (NodeT i = prevBound; i < G1.upperNodeIdBound(); ++i) {
            G.addNode();
        }
        for (NodeT i = prevBound; i < G1.upperNodeIdBound(); ++i) {
            if (!G1.hasNode(i)) {
                G.removeNode(i);
            }
        }
    }

    for (NodeT i = 0; i < G.upperNodeIdBound(); ++i) {
        if (!G.hasNode(i) && G1.hasNode(i)) {
            G.restoreNode(i);
        }
    }

    G1.forEdges([&](NodeT u, NodeT v, EdgeWeightT w, edgeid) {
        // naive implementation takes $O(m \cdot d)$ for $m$ edges and max. degree
        // $d$ in this graph
        if (!G.hasEdge(u, v)) {
            G.addEdge(u, v, w);
        }
    });
}

template <class GraphT>
GraphT subgraphAndNeighborsFromNodes(const GraphT &G,
                                     const std::unordered_set<typename GraphT::NodeT> &nodes,
                                     bool includeOutNeighbors, bool includeInNeighbors) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    const auto neighbors = [&] {
        std::unordered_set<NodeT> neighbors;

        if (!includeOutNeighbors && !includeInNeighbors)
            return neighbors;

        for (NodeT u : nodes) {
            if (includeOutNeighbors)
                for (const NodeT v : G.neighborRange(u))
                    neighbors.insert(v);

            if (includeInNeighbors && (G.isDirected() || !includeOutNeighbors)) {
                G.forInNeighborsOf(u, [&](NodeT v) -> void { neighbors.insert(v); });
            }
        }

        return neighbors;
    }();

    /*
     * returns one of three different relevance scores:
     * 2: Is in the original nodes set
     * 1: Is a relevant neighbor (i.e., respective include*Neighbor was set)
     * 0: Neither of both
     */
    auto isRelevantNode = [&](const NodeT u) {
        if (nodes.find(u) != nodes.end())
            return 2;
        if (!neighbors.empty() && neighbors.find(u) != neighbors.end())
            return 1;
        return 0;
    };

    GraphT S(G.upperNodeIdBound(), G.isWeighted(), G.isDirected());
    // Delete nodes outside the selected set and its included neighbors.
    S.forNodes([&](NodeT u) {
        if (!isRelevantNode(u)) {
            S.removeNode(u);
        }
    });

    G.forEdges([&](NodeT u, NodeT v, EdgeWeightT w, edgeid) {
        // only include edges if at least one endpoint is in nodes (relevance 2),
        // and the other is either in nodes or in neighbors (relevance >= 1)
        if (isRelevantNode(u) + isRelevantNode(v) > 2) {
            S.addEdge(u, v, w);
        }
    });

    return S;
}

template <class GraphT>
GraphT getCompactedGraph(
    const GraphT &graph,
    const std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT> &nodeIdMap) {
    using NodeT = typename GraphT::NodeT;
    const count numNodes = nodeIdMap.size();
    return getRemappedGraph(graph, numNodes, [&](NodeT u) {
        const auto it = nodeIdMap.find(u);
        // A debug-only assert does not protect release builds, which would
        // dereference end() and feed garbage target ids into the remapping
        // (out-of-bounds adds).
        if (it == nodeIdMap.cend()) {
            throw std::invalid_argument(
                "getCompactedGraph: nodeIdMap must contain an entry for every node");
        }
        if (it->second >= numNodes) {
            throw std::invalid_argument(
                "getCompactedGraph: mapped node ids must be within [0, nodeIdMap.size())");
        }
        return it->second;
    });
}

template <class GraphT>
std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT>
getContinuousNodeIds(const GraphT &graph) {
    using NodeT = typename GraphT::NodeT;
    std::unordered_map<NodeT, NodeT> nodeIdMap;
    count continuousId = 0;
    auto addToMap = [&nodeIdMap, &continuousId](NodeT v) {
        nodeIdMap.insert(std::make_pair(v, continuousId++));
    };
    graph.forNodes(addToMap);
    return nodeIdMap;
}

template <class GraphT>
std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT>
getRandomContinuousNodeIds(const GraphT &graph) {
    using NodeT = typename GraphT::NodeT;
    std::unordered_map<NodeT, NodeT> nodeIdMap;
    std::vector<NodeT> nodes;
    nodes.reserve(graph.numberOfNodes());

    graph.forNodes([&](NodeT u) { nodes.push_back(u); });

    std::shuffle(nodes.begin(), nodes.end(), Aux::Random::getURNG());

    count continuousId = 0;
    for (NodeT v : nodes) {
        nodeIdMap.insert(std::make_pair(v, continuousId++));
    };

    return nodeIdMap;
}

template <class GraphT>
std::vector<typename GraphT::NodeT> invertContinuousNodeIds(
    const std::unordered_map<typename GraphT::NodeT, typename GraphT::NodeT> &nodeIdMap,
    const GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    if (nodeIdMap.size() != G.numberOfNodes()) {
        throw std::invalid_argument(
            "invertContinuousNodeIds: nodeIdMap must contain exactly one entry per node");
    }
    std::vector<NodeT> invertedIdMap(G.numberOfNodes() + 1);
    // store upper node id bound
    invertedIdMap[G.numberOfNodes()] = G.upperNodeIdBound();
    // inverted node mapping
    for (const auto &x : nodeIdMap) {
        if (x.second >= G.numberOfNodes()) {
            throw std::invalid_argument(
                "invertContinuousNodeIds: mapped node ids must be within [0, numberOfNodes)");
        }
        invertedIdMap[x.second] = x.first;
    }
    return invertedIdMap;
}

template <class GraphT>
GraphT restoreGraph(std::span<const typename GraphT::NodeT> invertedIdMap, const GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    GraphT Goriginal(invertedIdMap.back(), G.isWeighted(), G.isDirected());

    std::vector<bool> present(invertedIdMap.back(), false);
    G.forNodes([&](NodeT u) {
        assert(invertedIdMap[u] < invertedIdMap.back());
        present[invertedIdMap[u]] = true;
    });
    Goriginal.forNodes([&](NodeT u) {
        if (!present[u]) {
            Goriginal.removeNode(u);
        }
    });
    G.forEdges([&](NodeT u, NodeT v, EdgeWeightT w, edgeid) {
        Goriginal.addEdge(invertedIdMap[u], invertedIdMap[v], w);
    });
    return Goriginal;
}

template <class GraphT>
typename GraphT::NodeT augmentGraph(GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    const NodeT root = G.addNode();
    G.forNodes([&](NodeT u) {
        if (u != root)
            G.addEdge(u, root);
    });
    return root;
}

template <class GraphT>
std::pair<GraphT, typename GraphT::NodeT> createAugmentedGraph(const GraphT &G) {
    using NodeT = typename GraphT::NodeT;
    GraphT augmented(G);
    NodeT root = augmentGraph(augmented);
    return {augmented, root};
}

template <class GraphT>
void sortEdgesByWeight(GraphT &G, bool decreasing) {
    if (decreasing)
        G.sortEdges([](auto e1, auto e2) {
            if (e1.weight == e2.weight)
                return e1.v < e2.v;
            return e1.weight > e2.weight;
        });
    else
        G.sortEdges([](auto e1, auto e2) {
            if (e1.weight == e2.weight)
                return e1.v < e2.v;
            return e1.weight < e2.weight;
        });
}

template <class GraphT>
std::vector<typename GraphT::NodeT> topologicalSort(const GraphT &G) {
    GenericTopologicalSort<GraphT> topSort(G);
    topSort.run();

    return topSort.getResult();
}

template <class GraphT>
std::vector<typename GraphT::NodeT>
topologicalSort(const GraphT &G,
                const typename GenericTopologicalSort<GraphT>::NodeIdMapping &nodeIdMapping,
                bool checkMapping) {
    GenericTopologicalSort<GraphT> topSort(G, nodeIdMapping, checkMapping);
    topSort.run();

    return topSort.getResult();
}

template <class GraphT>
bool isBipartite(const GraphT &graph) {
    using NodeT = typename GraphT::NodeT;
    if (graph.isDirected()) {
        throw std::runtime_error("The graph is not an undirected graph!");
    }
    constexpr int8_t uncolored = -1;
    constexpr int8_t black = 0;
    constexpr int8_t red = 1;
    std::vector<int8_t> colors(graph.upperNodeIdBound(), uncolored);
    bool isBipartite = true;

    auto bfs = [&](NodeT u) {
        if (colors[u] != uncolored)
            return;
        colors[u] = black;
        std::queue<NodeT> queue;
        queue.push(u);
        do {
            const NodeT currentNode = queue.front();
            queue.pop();
            for (const NodeT neighbor : graph.neighborRange(currentNode)) {
                if (colors[neighbor] == uncolored) {
                    colors[neighbor] = red - colors[currentNode];
                    queue.push(neighbor);
                } else if (colors[neighbor] == colors[currentNode]) {
                    isBipartite = false;
                    return;
                }
            }
        } while (!queue.empty());
    };

    graph.forNodesWhile([&]() { return isBipartite; }, bfs);

    return isBipartite;
}

template <class Distribution, class GraphT>
void randomizeWeights(GraphT &G, Distribution distr) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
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
        for (omp_index nodeIndex = 0; nodeIndex < static_cast<omp_index>(G.upperNodeIdBound());
             ++nodeIndex) {
            const NodeT u = static_cast<NodeT>(nodeIndex);
            // we use the hash of the origin node so that the weights are independent
            // of  processing order
            gen.seed(std::hash<NodeT>()(u) + 0x9e3779b9 + (baseSeed << 6) + (baseSeed >> 2));
            index j = 0;
            G.forEdgesOf(u, [&](NodeT v) {
                if (u > v && !G.isDirected()) { // avoid visiting edges twice in undirected graphs
                    ++j;
                    return;
                }
                const EdgeWeightT ew = static_cast<EdgeWeightT>(distr(gen));
                G.setWeightAtIthNeighbor(Unsafe{}, u, j, ew);
                ++j;
                index k = 0;
                // we need to set the other direction of the edge to the same weight
                if (G.isDirected()) {
                    G.forInEdgesOf(v, [&](NodeT w) {
                        if (w == u) {
                            G.setWeightAtIthInNeighbor(Unsafe{}, v, k, ew);
                        }
                        ++k;
                    });
                } else if (u != v) {
                    G.forEdgesOf(v, [&](NodeT w) {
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

template <class GraphT>
std::vector<index> greedyEdgeColoring(const GraphT &graph) {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

    if (graph.isDirected()) {
        throw std::runtime_error("The graph is not an undirected graph!");
    }

    if (graph.numberOfSelfLoops() != 0) {
        throw std::runtime_error("The graph contains self loops!");
    }

    if (!graph.hasEdgeIds()) {
        throw std::runtime_error("The graph has no edge IDs!");
    }

    std::vector<index> colors(graph.upperEdgeIdBound(), none);
    // For each color, stores the edge ID for which it was last marked as forbidden.
    std::vector<edgeid> colorForbiddenForEdge;

    graph.forEdges([&](NodeT u, NodeT v, EdgeWeightT, edgeid eid) {
        auto markForbidden = [&](NodeT, NodeT, EdgeWeightT, edgeid adjacentId) {
            if (const index color = colors[adjacentId]; color != none) {
                colorForbiddenForEdge[color] = eid;
            }
        };
        // Mark colors already used by edge endpoints
        graph.forEdgesOf(u, markForbidden);
        graph.forEdgesOf(v, markForbidden);

        // Find the smallest available color
        index color = 0;
        while (color < colorForbiddenForEdge.size() && colorForbiddenForEdge[color] == eid) {
            ++color;
        }

        // We need more colors
        if (color == colorForbiddenForEdge.size()) {
            colorForbiddenForEdge.push_back(nullEdgeId);
        }

        colors[eid] = color;
    });

    return colors;
}

} // namespace NetworKit::GraphTools
#endif // NETWORKIT_GRAPH_GRAPH_TOOLS_IMPL_HPP_
