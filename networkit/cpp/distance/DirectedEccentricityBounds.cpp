#include <algorithm>
#include <array>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/components/StronglyConnectedComponents.hpp>
#include <networkit/graph/BFS.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>

#include "DirectedEccentricityBounds.hpp"

namespace NetworKit::DiameterDetails {

namespace {

const Graph &checkGraph(const Graph &G) {
    if (!G.isDirected()) {
        throw std::invalid_argument("DirectedEccentricityBounds requires a directed graph.");
    }
    if (G.isEmpty()) {
        throw std::invalid_argument("DirectedEccentricityBounds requires a non-empty graph.");
    }
    return G;
}

} // namespace

DirectedEccentricityBounds::DirectedEccentricityBounds(const Graph &G)
    : G(checkGraph(G)), transposed(GraphTools::transpose(G)), scc(G) {
    scc.run();
    membersOfComponent.resize(scc.numberOfComponents());
    G.forNodes([&](node u) -> void { membersOfComponent[scc.componentOfNode(u)].push_back(u); });
    bounds[FORWARD].assign(G.upperNodeIdBound(), G.numberOfNodes() - 1);
    bounds[BACKWARD] = bounds[FORWARD];

    // Find the largest SCC.
    const auto numCmpIter = std::ranges::max_element(
        membersOfComponent, {},
        [](std::span<const node> members) -> count { return members.size(); });
    largestComponentId = static_cast<index>(numCmpIter - membersOfComponent.begin());
    const std::span<const node> members = membersOfComponent[largestComponentId];
    const node pivot =
        *std::ranges::max_element(members, {}, [&](node u) -> count { return totalDegree(u); });
    distancesFromPivot[FORWARD] = sweep(FORWARD, pivot);
    distancesFromPivot[BACKWARD] = sweep(BACKWARD, pivot);
    propagate();
}

std::vector<count> DirectedEccentricityBounds::sweep(Direction direction, node source) {
    std::vector<count> distances(G.upperNodeIdBound(), none);
    count eccentricity = 0;
    Traversal::BFSfrom(graph(direction), source, [&](node u, count dist) -> void {
        distances[u] = dist;
        eccentricity = std::max(eccentricity, dist);
    });
    lower = std::max(lower, eccentricity);
    bounds[direction][source] = std::min(bounds[direction][source], eccentricity);

    // All the nodes of a component are connected to the same nodes, so they can go via source.
    const Direction otherDirection = opposite(direction);
    const count eccentricityOfSource = bounds[otherDirection][source];
    for (node u : membersOfComponent[scc.componentOfNode(source)]) {
        bounds[otherDirection][u] =
            std::min(bounds[otherDirection][u], distances[u] + eccentricityOfSource);
    }
    return distances;
}

void DirectedEccentricityBounds::refine(count target) {
    for (Direction direction : {FORWARD, BACKWARD}) {
        const Direction otherDirection = opposite(direction);
        count furthestCandidate = 0;
        G.forNodes([&](node u) -> void {
            if (bounds[otherDirection][u] > target && distancesFromPivot[direction][u] != none) {
                furthestCandidate = std::max(furthestCandidate, distancesFromPivot[direction][u]);
            }
        });
        for (node u : membersOfComponent[largestComponentId]) {
            bounds[direction][u] = std::min(
                bounds[direction][u],
                std::max(target, distancesFromPivot[otherDirection][u] + furthestCandidate));
        }
    }
    propagate();
}

count DirectedEccentricityBounds::numberOfCandidates(Direction direction, count target) const {
    count candidates = 0;
    G.forNodes([&](node u) -> void { candidates += bounds[direction][u] > target; });
    return candidates;
}

count DirectedEccentricityBounds::largestBound(Direction direction) const {
    count largest = 0;
    G.forNodes([&](node u) -> void { largest = std::max(largest, bounds[direction][u]); });
    return largest;
}

node DirectedEccentricityBounds::nodeWithLargestBound(Direction direction) const {
    node best = none;
    G.forNodes([&](node u) -> void {
        if (best == none
            || std::make_pair(bounds[direction][u], totalDegree(u))
                   > std::make_pair(bounds[direction][best], totalDegree(best))) {
            best = u;
        }
    });
    return best;
}

void DirectedEccentricityBounds::propagateComponent(Direction direction,
                                                    std::span<const node> members) {
    count boundAfterLeaving = 0;
    for (node u : members) {
        graph(direction).forNeighborsOf(u, [&](node v) -> void {
            if (scc.componentOfNode(u) != scc.componentOfNode(v)) {
                boundAfterLeaving = std::max(boundAfterLeaving, bounds[direction][v] + 1);
            }
        });
    }
    const count bound = members.size() - 1 + boundAfterLeaving;
    for (node u : members) {
        bounds[direction][u] = std::min(bounds[direction][u], bound);
    }
}

void DirectedEccentricityBounds::propagate() {
    for (std::span<const node> members : membersOfComponent) {
        propagateComponent(FORWARD, members);
    }
    for (auto membersIter = membersOfComponent.rbegin(); membersIter != membersOfComponent.rend();
         ++membersIter) {
        propagateComponent(BACKWARD, *membersIter);
    }
}

} // namespace NetworKit::DiameterDetails
