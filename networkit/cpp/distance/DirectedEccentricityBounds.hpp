#ifndef NETWORKIT_CPP_DISTANCE_DIRECTED_ECCENTRICITY_BOUNDS_HPP_
#define NETWORKIT_CPP_DISTANCE_DIRECTED_ECCENTRICITY_BOUNDS_HPP_

#include <array>
#include <span>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/components/StronglyConnectedComponents.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit::DiameterDetails {

/*
 * Bounds on the eccentricities of the nodes of a directed graph that does not have to be strongly
 * connected. The forward eccentricity of a node is its largest finite distance to another node, and
 * the backward eccentricity the largest finite distance from another node. The diameter is the
 * largest eccentricity of either kind, so it is enough to bound the eccentricities of one kind.
 *
 * This extends the idea of "On computing the diameter of real-world directed (weighted) graphs"
 * by Crescenzi et al. (SEA 2012), which assumes a strongly connected graph, in two ways: bounds
 * follow the edges between strongly connected components, and a longest shortest path that exceeds
 * the lower bound has to start and end at nodes whose eccentricity can exceed it.
 */
class DirectedEccentricityBounds {
public:
    enum Direction { FORWARD = 0, BACKWARD = 1 };

    static constexpr Direction opposite(Direction direction) {
        return direction == FORWARD ? BACKWARD : FORWARD;
    }

    explicit DirectedEccentricityBounds(const Graph &G);

    count lowerBound() const { return lower; }

    // Runs a BFS from source in the given direction and returns the distances, none for the
    // unreachable nodes.
    std::vector<count> sweep(Direction direction, node source);

    // Uses that a pair of nodes that is further apart than target consists of candidates.
    void refine(count target);

    count numberOfCandidates(Direction direction, count target) const;

    count largestBound(Direction direction) const;

    node nodeWithLargestBound(Direction direction) const;

private:
    const Graph &graph(Direction direction) const { return direction == FORWARD ? G : transposed; }

    count totalDegree(node u) const { return G.degreeOut(u) + G.degreeIn(u); }

    // A shortest path visits each component at most once, so a node is bounded by the path through
    // the rest of its component plus the bound of the node reached by the edge that leaves it.
    void propagateComponent(Direction direction, std::span<const node> members);

    // Components are numbered in reverse topological order, so the components that a component has
    // edges to are processed before it.
    void propagate();

    const Graph &G;
    const Graph transposed;
    StronglyConnectedComponents scc;
    std::vector<std::vector<node>> membersOfComponent;
    std::array<std::vector<count>, 2> bounds;
    std::array<std::vector<count>, 2> distancesFromPivot;
    index largestComponentId = 0;
    count lower = 0;
};

} // namespace NetworKit::DiameterDetails

#endif // NETWORKIT_CPP_DISTANCE_DIRECTED_ECCENTRICITY_BOUNDS_HPP_
