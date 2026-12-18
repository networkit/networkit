#ifndef NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_IMPL_HPP_
#define NETWORKIT_GRAPH_MINIMUM_CYCLE_BASIS_IMPL_HPP_

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <omp.h>

#include <networkit/auxiliary/Parallel.hpp>
#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/graph/ShortestPathTree.hpp>
#include <networkit/structures/GenericUnionFind.hpp>

namespace NetworKit {

template <class GraphT>
MinimumCycleBasis<GraphT>::MinimumCycleBasis(const GraphT &G) : G(&G) {
    if (G.isDirected()) {
        throw std::runtime_error("MinimumCycleBasis: the graph must be undirected.");
    }
    G.forEdges([](NodeT, NodeT, EdgeWeightT weight, edgeid) -> void {
        if (!(weight > 0)) {
            throw std::runtime_error("MinimumCycleBasis: edge weights must be positive.");
        }
    });
}

template <class GraphT>
void MinimumCycleBasis<GraphT>::run() {
    Aux::SignalHandler handler;
    cycles.clear();
    totalWeight = 0;

    // Edges are identified by their ids.
    std::optional<GraphT> indexedCopy;
    if (!G->hasEdgeIds()) {
        indexedCopy.emplace(*G);
        indexedCopy->indexEdges();
    }
    const GraphT &graph = indexedCopy ? *indexedCopy : *G;
    const auto z = static_cast<std::size_t>(graph.upperNodeIdBound());

    // A cycle is determined by its edges outside of a spanning forest. These edges are the
    // coordinates of the cycle space.
    std::vector<std::pair<NodeT, NodeT>> endpoints(graph.upperEdgeIdBound());
    std::vector<index> coordinate(graph.upperEdgeIdBound(), none);
    GenericUnionFind<NodeT> components(graph.upperNodeIdBound());
    std::size_t dimension = 0;
    graph.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid id) -> void {
        endpoints[id] = {u, v};
        if (u == v) {
            cycles.push_back({u});
            totalWeight += static_cast<WeightSumT>(weight);
        } else if (components.find(u) == components.find(v)) {
            coordinate[id] = dimension++;
        } else {
            components.merge(u, v);
        }
    });
    const std::size_t basisSize = cycles.size() + dimension;

    std::vector<edgeid> parentEdge;
    const std::vector<Candidate> candidates = computeCandidates(graph, parentEdge);
    handler.assureRunning();

    // Witnesses are sets of coordinates, stored by column: bit j of column k tells whether
    // witness j contains coordinate k. The open witnesses span the orthogonal complement of the
    // basis, so a cycle is independent of the basis if and only if it shares an odd number of
    // coordinates with an open witness.
    const std::size_t words = (dimension + 63) / 64;
    std::vector<uint64_t> witnesses(dimension * words, 0);
    std::vector<uint64_t> open(words, 0);
    for (std::size_t k = 0; k < dimension; ++k) {
        witnesses[k * words + k / 64] = uint64_t{1} << (k % 64);
        open[k / 64] |= uint64_t{1} << (k % 64);
    }
    std::vector<uint64_t> odd(words);

    for (const Candidate &candidate : candidates) {
        if (cycles.size() == basisSize) {
            break;
        }
        handler.assureRunning();
        const NodeT root = candidate.root;
        const edgeid *tree = &parentEdge[static_cast<std::size_t>(root) * z];
        const NodeT x = endpoints[candidate.edge].first;
        const NodeT y = endpoints[candidate.edge].second;
        const auto parent = [&](NodeT u) -> NodeT {
            const std::pair<NodeT, NodeT> &edge = endpoints[tree[u]];
            return edge.first == u ? edge.second : edge.first;
        };

        // The open witnesses that share an odd number of coordinates with the cycle.
        std::ranges::fill(odd, 0);
        const auto addEdge = [&](edgeid id) -> void {
            if (coordinate[id] != none) {
                const uint64_t *column = &witnesses[coordinate[id] * words];
                for (std::size_t w = 0; w < words; ++w) {
                    odd[w] ^= column[w];
                }
            }
        };
        addEdge(candidate.edge);
        for (const NodeT end : {x, y}) {
            for (NodeT u = end; u != root; u = parent(u)) {
                addEdge(tree[u]);
            }
        }
        std::size_t pivotWord = words;
        for (std::size_t w = words; w-- > 0;) {
            odd[w] &= open[w];
            if (odd[w] != 0) {
                pivotWord = w;
            }
        }
        if (pivotWord == words) {
            continue;
        }

        // Close one of them. Adding it to the others makes them orthogonal to the cycle.
        const uint64_t pivotBit = odd[pivotWord] & (~odd[pivotWord] + 1);
        open[pivotWord] ^= pivotBit;
        odd[pivotWord] ^= pivotBit;
        if (std::ranges::any_of(odd, [](uint64_t word) -> bool { return word != 0; })) {
#pragma omp parallel for if (dimension * words > 65536)
            for (omp_index k = 0; k < static_cast<omp_index>(dimension); ++k) {
                uint64_t *column = &witnesses[static_cast<std::size_t>(k) * words];
                if ((column[pivotWord] & pivotBit) != 0) {
                    for (std::size_t w = 0; w < words; ++w) {
                        column[w] ^= odd[w];
                    }
                }
            }
        }

        std::vector<NodeT> cycle;
        for (NodeT u = x; u != root; u = parent(u)) {
            cycle.push_back(u);
        }
        cycle.push_back(root);
        std::ranges::reverse(cycle);
        for (NodeT u = y; u != root; u = parent(u)) {
            cycle.push_back(u);
        }
        cycles.push_back(std::move(cycle));
        totalWeight += candidate.weight;
    }
    assert(cycles.size() == basisSize);

    hasRun = true;
}

template <class GraphT>
auto MinimumCycleBasis<GraphT>::computeCandidates(const GraphT &graph,
                                                  std::vector<edgeid> &parentEdge)
    -> std::vector<Candidate> {
    const auto z = static_cast<std::size_t>(graph.upperNodeIdBound());
    parentEdge.assign(z * z, none);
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
            edgeid *tree = &parentEdge[static_cast<std::size_t>(i) * z];
            distance[root] = 0;
            branch[root] = root;
            const auto addTreeEdge = [&](NodeT u, NodeT v, EdgeWeightT weight, edgeid id) -> void {
                tree[v] = id;
                distance[v] = distance[u] + static_cast<WeightSumT>(weight);
                branch[v] = u == root ? v : branch[u];
            };
            Traversal::ShortestPathTreeFrom(graph, root, addTreeEdge);

            // An edge between two branches closes a cycle through the root.
            graph.forEdges([&](NodeT u, NodeT v, EdgeWeightT weight, edgeid id) -> void {
                const bool reached = u == root || tree[u] != none;
                if (reached && u != v && tree[u] != id && tree[v] != id && branch[u] != branch[v]) {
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
