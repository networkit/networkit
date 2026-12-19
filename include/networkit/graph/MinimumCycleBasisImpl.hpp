#ifndef NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_IMPL_HPP_
#define NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_IMPL_HPP_

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <omp.h>

#include <networkit/auxiliary/Parallel.hpp>
#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/graph/ShortestPathTree.hpp>
#include <networkit/structures/GenericUnionFind.hpp>

#include <tlx/math/div_ceil.hpp>

namespace NetworKit {

// A tree is stored as the id of the edge from every node to its parent. The endpoints of the edges
// then give the parent itself.
template <class GraphT>
struct MinimumCycleBasis<GraphT>::Trees {
    std::size_t z;
    // The endpoints of every edge, by edge id.
    std::vector<std::pair<NodeT, NodeT>> endpoints;
    // For every root, by node: the id of the tree edge to the parent of the node. It is none for
    // the root itself and for nodes outside of its tree.
    std::vector<edgeid> parentEdge;

    explicit Trees(const GraphT &graph)
        : z(static_cast<std::size_t>(graph.upperNodeIdBound())),
          endpoints(graph.upperEdgeIdBound()), parentEdge(z * z, none) {
        graph.forEdges(
            [&](NodeT u, NodeT v, EdgeWeightT, edgeid id) -> void { endpoints[id] = {u, v}; });
    }

    edgeid *ofRoot(NodeT root) { return &parentEdge[static_cast<std::size_t>(root) * z]; }

    const edgeid *ofRoot(NodeT root) const {
        return &parentEdge[static_cast<std::size_t>(root) * z];
    }

    // Walks from u to the root and calls handle(node, id) for every node before the root, where id
    // is the tree edge to the parent of the node.
    template <class Handle>
    void forPathToRoot(NodeT root, NodeT u, Handle handle) const {
        const edgeid *tree = ofRoot(root);
        while (u != root) {
            const edgeid id = tree[u];
            handle(u, id);
            const auto [a, b] = endpoints[id];
            u = a == u ? b : a;
        }
    }

    // Calls handle(id) for every edge of the cycle that the candidate closes: the candidate edge
    // and the tree paths from its endpoints to the root.
    template <class Handle>
    void forCycleEdges(const Candidate &candidate, Handle handle) const {
        handle(candidate.edge);
        const auto [x, y] = endpoints[candidate.edge];
        for (const NodeT end : {x, y}) {
            forPathToRoot(candidate.root, end, [&](NodeT, edgeid id) -> void { handle(id); });
        }
    }

    // The nodes of this cycle: from the root down to one endpoint of the candidate edge, and from
    // the other endpoint up to the last node before the root.
    std::vector<NodeT> cycleNodes(const Candidate &candidate) const {
        const auto [x, y] = endpoints[candidate.edge];
        std::vector<NodeT> cycle;
        const auto append = [&](NodeT u, edgeid) -> void { cycle.push_back(u); };
        forPathToRoot(candidate.root, x, append);
        cycle.push_back(candidate.root);
        std::ranges::reverse(cycle);
        forPathToRoot(candidate.root, y, append);
        return cycle;
    }
};

// A cycle is determined by its edges outside of a spanning forest. These edges are the coordinates
// of the cycle space, and a witness is a set of coordinates. The open witnesses span the orthogonal
// complement of the basis, so a cycle is independent of the basis if and only if it shares an odd
// number of coordinates with an open witness.
template <class GraphT>
class MinimumCycleBasis<GraphT>::Witnesses {
public:
    // Opens one witness for every coordinate, which contains this coordinate only.
    explicit Witnesses(std::size_t dimension)
        : dimension(dimension), words(tlx::div_ceil(dimension, wordBits)),
          columns(dimension * words, 0), open(words, 0), odd(words, 0) {
        for (std::size_t k = 0; k < dimension; ++k) {
            setBit(&columns[k * words], k);
            setBit(open.data(), k);
        }
    }

    // Starts with a new cycle, which has no coordinates yet.
    void resetParity() { std::ranges::fill(odd, 0); }

    // Adds the coordinate to the cycle, or removes it if the cycle has it.
    void flip(index coordinate) {
        const uint64_t *column = &columns[coordinate * words];
        for (std::size_t w = 0; w < words; ++w) {
            odd[w] ^= column[w];
        }
    }

    // Closes an open witness that shares an odd number of coordinates with the cycle. Adding it to
    // the other such witnesses makes them orthogonal to the cycle. Returns false if there is no
    // such witness: the cycle then depends on the basis.
    bool closeOddWitness() {
        std::size_t pivotWord = words;
        for (std::size_t w = words; w-- > 0;) {
            odd[w] &= open[w];
            if (odd[w] != 0) {
                pivotWord = w;
            }
        }
        if (pivotWord == words) {
            return false;
        }

        const uint64_t pivotBit = uint64_t{1} << std::countr_zero(odd[pivotWord]);
        open[pivotWord] ^= pivotBit;
        odd[pivotWord] ^= pivotBit;
        if (std::ranges::any_of(odd, [](uint64_t word) -> bool { return word != 0; })) {
#pragma omp parallel for if (dimension * words > minWordsForThreads)
            for (omp_index k = 0; k < static_cast<omp_index>(dimension); ++k) {
                uint64_t *column = &columns[static_cast<std::size_t>(k) * words];
                if ((column[pivotWord] & pivotBit) != 0) {
                    for (std::size_t w = 0; w < words; ++w) {
                        column[w] ^= odd[w];
                    }
                }
            }
        }
        return true;
    }

private:
    static constexpr std::size_t wordBits = std::numeric_limits<uint64_t>::digits;
    // Updating fewer words than this is faster without threads.
    static constexpr std::size_t minWordsForThreads = 65536;

    static void setBit(uint64_t *bits, std::size_t k) {
        bits[k / wordBits] |= uint64_t{1} << (k % wordBits);
    }

    std::size_t dimension;
    // The number of words that hold one bit per witness.
    std::size_t words;
    // The witnesses are stored by column: bit j of column k tells whether witness j contains
    // coordinate k.
    std::vector<uint64_t> columns;
    // Bit j tells whether witness j is open.
    std::vector<uint64_t> open;
    // Bit j tells whether witness j shares an odd number of coordinates with the cycle.
    std::vector<uint64_t> odd;
};

template <class GraphT>
MinimumCycleBasis<GraphT>::MinimumCycleBasis(const GraphT &G) : G(&G) {
    if (G.isDirected()) {
        throw std::runtime_error("MinimumCycleBasis: the graph must be undirected.");
    }
    G.forEdges([](NodeT, NodeT, EdgeWeightT weight, edgeid) -> void {
        if (!(weight > 0)) {
            throw std::runtime_error("MinimumCycleBasis: edge weights must be positive.");
        }
        if constexpr (std::is_floating_point_v<EdgeWeightT>) {
            if (!std::isfinite(weight)) {
                throw std::runtime_error("MinimumCycleBasis: edge weights must be finite.");
            }
        }
    });
    // Edges are identified by their ids, which parallel edges share at one of their endpoints.
    std::vector<bool> isNeighbor(G.upperNodeIdBound(), false);
    G.forNodes([&](NodeT u) -> void {
        G.forNeighborsOf(u, [&](NodeT v) -> void {
            if (isNeighbor[v]) {
                throw std::runtime_error(
                    "MinimumCycleBasis: the graph must not have parallel edges.");
            }
            isNeighbor[v] = true;
        });
        G.forNeighborsOf(u, [&](NodeT v) -> void { isNeighbor[v] = false; });
    });
}

template <class GraphT>
void MinimumCycleBasis<GraphT>::run() {
    Aux::SignalHandler handler;
    hasRun = false;
    cycles.clear();
    totalWeight = 0;

    // Edges are identified by their ids.
    std::optional<GraphT> indexedCopy;
    if (!G->hasEdgeIds()) {
        indexedCopy.emplace(*G);
        indexedCopy->indexEdges();
    }
    const GraphT &graph = indexedCopy ? *indexedCopy : *G;

    std::vector<index> coordinate;
    const std::size_t dimension = computeCoordinates(graph, coordinate);
    if (dimension == 0) {
        // The self-loops are the only cycles.
        hasRun = true;
        return;
    }
    const std::size_t basisSize = cycles.size() + dimension;

    Trees trees(graph);
    const std::vector<Candidate> candidates = computeCandidates(graph, trees);
    handler.assureRunning();

    Witnesses witnesses(dimension);
    for (const Candidate &candidate : candidates) {
        if (cycles.size() == basisSize) {
            break;
        }
        handler.assureRunning();
        witnesses.resetParity();
        trees.forCycleEdges(candidate, [&](edgeid id) -> void {
            if (coordinate[id] != none) {
                witnesses.flip(coordinate[id]);
            }
        });
        if (witnesses.closeOddWitness()) {
            cycles.push_back(trees.cycleNodes(candidate));
            totalWeight += candidate.weight;
        }
    }
    // A node at infinite distance is in no tree, so candidates are missing.
    if (cycles.size() != basisSize) {
        throw std::runtime_error("MinimumCycleBasis: the sums of edge weights overflow.");
    }

    hasRun = true;
}

template <class GraphT>
std::size_t MinimumCycleBasis<GraphT>::computeCoordinates(const GraphT &graph,
                                                          std::vector<index> &coordinate) {
    coordinate.assign(graph.upperEdgeIdBound(), none);
    GenericUnionFind<NodeT> components(graph.upperNodeIdBound());
    std::size_t dimension = 0;
    graph.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid id) -> void {
        if (u == v) {
            cycles.push_back({u});
            totalWeight += static_cast<WeightSumT>(weight);
        } else if (components.find(u) == components.find(v)) {
            coordinate[id] = dimension++;
        } else {
            components.merge(u, v);
        }
    });
    return dimension;
}

template <class GraphT>
auto MinimumCycleBasis<GraphT>::computeCandidates(const GraphT &graph, Trees &trees)
    -> std::vector<Candidate> {
    const std::size_t z = trees.z;
    std::vector<std::vector<Candidate>> candidatesOfThread(omp_get_max_threads());

#pragma omp parallel
    {
        // For every node of the tree of the current root: its distance from the root, and the
        // child of the root that it descends from.
        std::vector<WeightSumT> distance(z);
        std::vector<NodeT> branch(z);
        std::vector<Candidate> &found = candidatesOfThread[omp_get_thread_num()];

#pragma omp for schedule(dynamic)
        for (omp_index i = 0; i < static_cast<omp_index>(z); ++i) {
            const auto root = static_cast<NodeT>(i);
            if (!graph.hasNode(root)) {
                continue;
            }
            edgeid *tree = trees.ofRoot(root);
            distance[root] = 0;
            branch[root] = root;
            const auto addTreeEdge = [&](NodeT u, NodeT v, EdgeWeightT weight, edgeid id) -> void {
                tree[v] = id;
                distance[v] = distance[u] + static_cast<WeightSumT>(weight);
                branch[v] = u == root ? v : branch[u];
            };
            Traversal::ShortestPathTreeFrom(graph, root, addTreeEdge);

            // An edge between two branches closes a cycle through the root. Outside of the tree,
            // distance and branch hold values of other roots.
            const auto inTree = [&](NodeT u) -> bool { return u == root || tree[u] != none; };
            graph.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid id) -> void {
                if (inTree(u) && inTree(v) && u != v && tree[u] != id && tree[v] != id
                    && branch[u] != branch[v]) {
                    found.push_back(
                        {distance[u] + distance[v] + static_cast<WeightSumT>(weight), root, id});
                }
            });
        }
    }

    std::vector<Candidate> candidates;
    for (const std::vector<Candidate> &found : candidatesOfThread) {
        candidates.insert(candidates.end(), found.begin(), found.end());
    }
    Aux::Parallel::sort(candidates.begin(), candidates.end());
    return candidates;
}

} /* namespace NetworKit */

#endif // NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_IMPL_HPP_
