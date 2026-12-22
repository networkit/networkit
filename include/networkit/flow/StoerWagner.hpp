#ifndef NETWORKIT_FLOW_STOER_WAGNER_HPP_
#define NETWORKIT_FLOW_STOER_WAGNER_HPP_

#include <algorithm>
#include <numeric>
#include <queue>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/base/Algorithm.hpp>

namespace NetworKit {

/**
 * @ingroup flow
 * Computes a global minimum cut of an undirected graph, i.e., a partition of its nodes into two
 * non-empty sets such that the total weight of the edges between them is minimal, with the
 * algorithm from "A simple min-cut algorithm" by M. Stoer and F. Wagner (1997). Unlike a maximum
 * flow, this requires neither a source nor a target.
 *
 * Unweighted graphs are treated as having unit weights. Self-loops are ignored and the weights of
 * parallel edges are summed up. The running time is in O(nm log n).
 */
template <class GraphT>
class StoerWagner final : public Algorithm {
    using NodeT = typename GraphT::NodeT;
    using EdgeWeightT = typename GraphT::EdgeWeightT;

public:
    /**
     * Constructs the algorithm for the Graph @a G.
     *
     * @param G An undirected graph with at least two nodes and non-negative edge weights.
     * @throws std::runtime_error if @a G is directed, has fewer than two nodes, or has an edge with
     * negative weight.
     */
    explicit StoerWagner(const GraphT &G);

    /**
     * Computes a global minimum cut of the graph passed in the constructor.
     */
    void run() override;

    /**
     * Returns the total weight of the edges of the minimum cut.
     *
     * @return The weight of the minimum cut.
     */
    EdgeWeightT getCutValue() const {
        assureFinished();
        return cutValue;
    }

    /**
     * Returns the nodes on one side of the minimum cut, in ascending order. The other side consists
     * of all the remaining nodes of the graph.
     *
     * @return The nodes on one side of the minimum cut.
     */
    const std::vector<NodeT> &getCutSide() const {
        assureFinished();
        return cutSide;
    }

private:
    // Super-nodes are sets of merged nodes with consecutive ids; neighbors[s] maps each neighbor
    // of super-node s to the total weight of the edges between them.
    using Adjacency = std::vector<std::unordered_map<index, EdgeWeightT>>;
    using Members = std::vector<std::vector<NodeT>>;

    struct Phase {
        index previous;
        index last;
        EdgeWeightT cutOfThePhase;
    };

    std::pair<Adjacency, Members> buildSuperNodes() const;

    static Phase maximumAdjacencyPhase(std::span<const index> active, const Adjacency &neighbors,
                                       std::vector<EdgeWeightT> &attachment,
                                       std::vector<unsigned char> &added);

    static index merge(index previous, index last, Adjacency &neighbors, Members &members);

    const GraphT *G;
    EdgeWeightT cutValue{};
    std::vector<NodeT> cutSide;
};

template <class GraphT>
StoerWagner<GraphT>::StoerWagner(const GraphT &G) : G(&G) {
    if (G.isDirected()) {
        throw std::runtime_error("StoerWagner: the graph must be undirected.");
    }
    if (G.numberOfNodes() < 2) {
        throw std::runtime_error("StoerWagner: the graph must have at least two nodes.");
    }
    G.forEdges([&](NodeT, NodeT, EdgeWeightT weight) -> void {
        if (weight < 0) {
            throw std::runtime_error("StoerWagner: edge weights must not be negative.");
        }
    });
}

template <class GraphT>
void StoerWagner<GraphT>::run() {
    Aux::SignalHandler handler;
    auto [neighbors, members] = buildSuperNodes();

    std::vector<index> active(members.size());
    std::iota(active.begin(), active.end(), index{0});
    std::vector<EdgeWeightT> attachment(members.size());
    std::vector<unsigned char> added(members.size());

    cutSide.clear();
    while (active.size() > 1) {
        handler.assureRunning();

        // The cut of the phase separates the last super-node from all the others. It is a minimum
        // cut between the last two super-nodes, so they can be merged once it has been recorded.
        const auto [previous, last, cutOfThePhase] =
            maximumAdjacencyPhase(active, neighbors, attachment, added);
        if (cutSide.empty() || cutOfThePhase < cutValue) {
            cutValue = cutOfThePhase;
            cutSide = members[last];
        }

        const index removed = merge(previous, last, neighbors, members);
        active.erase(std::ranges::find(active, removed));
    }

    std::ranges::sort(cutSide);
    hasRun = true;
}

template <class GraphT>
auto StoerWagner<GraphT>::buildSuperNodes() const -> std::pair<Adjacency, Members> {
    // Node ids may have gaps, super-node ids are consecutive.
    std::vector<index> superNodeOf(G->upperNodeIdBound(), none);
    Members members;
    members.reserve(G->numberOfNodes());
    G->forNodes([&](NodeT u) -> void {
        superNodeOf[u] = members.size();
        members.push_back({u});
    });

    Adjacency neighbors(members.size());
    G->forEdges([&](NodeT u, NodeT v, EdgeWeightT weight) -> void {
        if (u != v) {
            neighbors[superNodeOf[u]][superNodeOf[v]] += weight;
            neighbors[superNodeOf[v]][superNodeOf[u]] += weight;
        }
    });

    return {std::move(neighbors), std::move(members)};
}

template <class GraphT>
auto StoerWagner<GraphT>::maximumAdjacencyPhase(std::span<const index> active,
                                                const Adjacency &neighbors,
                                                std::vector<EdgeWeightT> &attachment,
                                                std::vector<unsigned char> &added) -> Phase {
    // Adds the super-nodes one by one, always picking the most tightly connected one to those
    // already added. Outdated queue entries are skipped when popped.
    std::priority_queue<std::pair<EdgeWeightT, index>> queue;
    for (index superNode : active) {
        attachment[superNode] = 0;
        added[superNode] = 0;
        queue.emplace(EdgeWeightT{0}, superNode);
    }

    index previous = none, last = none;
    for (count numberAdded = 0; numberAdded < active.size();) {
        const auto [priority, current] = queue.top();
        queue.pop();
        if (added[current] || priority != attachment[current]) {
            continue;
        }
        added[current] = 1;
        ++numberAdded;
        previous = last;
        last = current;

        for (const auto &[neighbor, weight] : neighbors[current]) {
            if (!added[neighbor]) {
                attachment[neighbor] += weight;
                queue.emplace(attachment[neighbor], neighbor);
            }
        }
    }

    return {previous, last, attachment[last]};
}

template <class GraphT>
index StoerWagner<GraphT>::merge(index previous, index last, Adjacency &neighbors,
                                 Members &members) {
    // Keep the super-node with more neighbors, so that fewer entries move.
    const auto [kept, removed] = neighbors[previous].size() >= neighbors[last].size()
                                     ? std::pair{previous, last}
                                     : std::pair{last, previous};

    neighbors[kept].erase(removed);
    for (const auto &[neighbor, weight] : neighbors[removed]) {
        if (neighbor != kept) {
            neighbors[kept][neighbor] += weight;
            neighbors[neighbor][kept] += weight;
            neighbors[neighbor].erase(removed);
        }
    }
    neighbors[removed].clear();

    if (members[kept].size() < members[removed].size()) {
        std::swap(members[kept], members[removed]);
    }
    members[kept].insert(members[kept].end(), members[removed].begin(), members[removed].end());
    members[removed].clear();

    return removed;
}

} // namespace NetworKit

#endif // NETWORKIT_FLOW_STOER_WAGNER_HPP_
