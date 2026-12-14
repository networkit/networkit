/*
 * EdmondsKarp.cpp
 *
 *  Created on: 11.06.2014
 *     Authors: Michael Wegner <michael.wegner@student.kit.edu>
 *              Michael Hamann <michael.hamann@kit.edu>
 */

#include <array>
#include <limits>
#include <queue>
#include <stdexcept>

#include <networkit/flow/EdmondsKarp.hpp>

namespace NetworKit {

EdmondsKarp::EdmondsKarp(const Graph &graph, node source, node sink)
    : graph(&graph), source(source), sink(sink) {
    if (!this->graph->hasNode(this->source)) {
        throw std::runtime_error("EdmondsKarp: source node is not in the graph");
    }
    if (!this->graph->hasNode(this->sink)) {
        throw std::runtime_error("EdmondsKarp: sink node is not in the graph");
    }
}

edgeweight EdmondsKarp::directedBFS(const std::vector<count> &reverseEdges,
                                    std::vector<node> &pred) const {
    std::fill(pred.begin(), pred.end(), none);
    pred.resize(graph->upperNodeIdBound(), none);
    std::vector<edgeweight> gain(graph->upperNodeIdBound(),
                                 std::numeric_limits<edgeweight>::infinity());

    std::queue<node> Q;
    Q.push(source);
    pred[source] = source;
    gain[source] = std::numeric_limits<edgeweight>::infinity();

    do {
        node u = Q.front();
        Q.pop();
        bool sinkReached = false;

        graph->forNeighborsOf(u, [&](node, node v, edgeweight weight, edgeid eid) {
            const edgeweight reverseFlow =
                reverseEdges[eid] == none ? 0.0 : flow[reverseEdges[eid]];
            const edgeweight residualCapacity = weight - flow[eid] + reverseFlow;
            if (!sinkReached && pred[v] == none && residualCapacity > 0) {
                pred[v] = u;
                if (v != sink && !sinkReached) {
                    Q.push(v);
                } else {
                    sinkReached = true;
                }

                gain[v] = std::min(gain[u], residualCapacity);
            }
        });

        if (sinkReached) {
            return gain[sink];
        }

        graph->forInNeighborsOf(u, [&](node, node v, edgeid eid) {
            if (!sinkReached && (reverseEdges[eid] == none) && (flow[eid] > 0)
                && (pred[v] == none)) {
                pred[v] = u;
                gain[v] = std::min(gain[u], flow[eid]);

                if (v != sink && !sinkReached) {
                    Q.push(v);
                } else {
                    sinkReached = true;
                }
            }
        });

        if (sinkReached) {
            return gain[sink];
        }
    } while (!Q.empty());

    return 0.0;
}

void EdmondsKarp::run() {
    if (!graph->hasEdgeIds()) {
        throw std::runtime_error("edges have not been indexed - call indexEdges first");
    }
    flow.clear();
    flow.resize(graph->upperEdgeIdBound(), 0.0);
    flowValue = 0;

    if (graph->isDirected()) {
        runDirected();
    } else {
        runUndirected();
    }

    hasRun = true;
}

void EdmondsKarp::runDirected() {
    std::vector<count> reverseEdges(graph->upperEdgeIdBound(), none);
    graph->parallelForEdges([&](node u, node v, edgeid eid) {
        reverseEdges[eid] = graph->hasEdge(v, u) ? graph->edgeId(v, u) : none;
    });
    std::vector<node> pred;

    edgeweight gain = directedBFS(reverseEdges, pred);
    while (gain > 0) {
        flowValue += gain;
        node v = sink;
        while (v != source) {
            node u = pred[v];

            if (graph->hasEdge(u, v)) {
                edgeid eid = graph->edgeId(u, v);
                auto reverseId = reverseEdges[eid];
                if (reverseId != none) {
                    assert(!((flow[reverseId] > 0) && (flow[eid] > 0)));
                    const edgeweight cancelled = std::min(flow[reverseId], gain);
                    flow[reverseId] -= cancelled;
                    flow[eid] += gain - cancelled;
                } else {
                    flow[eid] += gain;
                    assert(flow[eid] <= graph->weight(u, v));
                }
            } else {
                edgeid eid = graph->edgeId(v, u);
                flow[eid] -= gain;
                assert(flow[eid] >= 0);
            }

            v = u;
        }
        gain = directedBFS(reverseEdges, pred);
    }
}

void EdmondsKarp::runUndirected() {
    // Breadth-first search from the source (side 0) and from the sink (side 1), one level of the
    // smaller frontier at a time, until they meet. In each round, the search from a side marks the
    // nodes it reaches with 2 * round + side.
    std::vector<count> reached(graph->upperNodeIdBound(), 0);
    // The edge a node was reached over, and its residual capacity on the path.
    struct ParentEdge {
        node parent;
        edgeid id;
        edgeweight residual;
    };
    std::vector<ParentEdge> parent(graph->upperNodeIdBound());
    std::array<std::vector<node>, 2> frontier;
    std::vector<node> nextFrontier;

    // Flow is positive from the node with the larger id to the node with the smaller id.
    auto flowAlong = [&](node u, node v, edgeid eid) { return u > v ? flow[eid] : -flow[eid]; };

    for (count round = 1; source != sink; ++round) {
        frontier[0].assign(1, source);
        frontier[1].assign(1, sink);
        reached[source] = 2 * round;
        reached[sink] = 2 * round + 1;
        // The edge joining the two searches, directed from the source to the sink.
        node joinTail = none, joinHead = none;
        edgeid joinEdge = none;
        edgeweight joinResidual = 0;

        while (joinEdge == none && !frontier[0].empty() && !frontier[1].empty()) {
            const count side = frontier[0].size() <= frontier[1].size() ? 0 : 1;
            nextFrontier.clear();
            for (node u : frontier[side]) {
                graph->forNeighborsOf(u, [&](node, node v, edgeweight capacity, edgeid eid) {
                    if (joinEdge != none || reached[v] == 2 * round + side) {
                        return;
                    }
                    // A path uses the edge as u -> v on the source side, v -> u on the sink side.
                    const node tail = side == 0 ? u : v;
                    const node head = side == 0 ? v : u;
                    const edgeweight residual = capacity - flowAlong(tail, head, eid);
                    if (residual <= 0) {
                        return;
                    }
                    if (reached[v] == 2 * round + 1 - side) {
                        joinTail = tail;
                        joinHead = head;
                        joinEdge = eid;
                        joinResidual = residual;
                    } else {
                        reached[v] = 2 * round + side;
                        parent[v] = {u, eid, residual};
                        nextFrontier.push_back(v);
                    }
                });
                if (joinEdge != none) {
                    break;
                }
            }
            frontier[side].swap(nextFrontier);
        }
        if (joinEdge == none) {
            break;
        }

        auto forEdgesOfPath = [&](auto handle) {
            handle(joinTail, joinHead, joinEdge, joinResidual);
            for (node v = joinTail; v != source; v = parent[v].parent) {
                handle(parent[v].parent, v, parent[v].id, parent[v].residual);
            }
            for (node v = joinHead; v != sink; v = parent[v].parent) {
                handle(v, parent[v].parent, parent[v].id, parent[v].residual);
            }
        };
        edgeweight gain = std::numeric_limits<edgeweight>::infinity();
        forEdgesOfPath(
            [&](node, node, edgeid, edgeweight residual) { gain = std::min(gain, residual); });
        forEdgesOfPath(
            [&](node u, node v, edgeid eid, edgeweight) { flow[eid] += u > v ? gain : -gain; });
        flowValue += gain;
    }
}

edgeweight EdmondsKarp::getMaxFlow() const {
    assureFinished();
    return flowValue;
}

std::vector<node> EdmondsKarp::getSourceSet() const {
    assureFinished();
    // perform bfs from source
    std::vector<bool> visited(graph->upperNodeIdBound(), false);
    std::vector<node> sourceSet;

    std::queue<node> Q;
    Q.push(source);
    visited[source] = true;
    while (!Q.empty()) {
        node u = Q.front();
        Q.pop();
        sourceSet.push_back(u);

        if (graph->isDirected()) {
            graph->forNeighborsOf(u, [&](node, node v, edgeweight weight, edgeid eid) {
                if (!visited[v] && flow[eid] < weight) {
                    Q.push(v);
                    visited[v] = true;
                }
            });
            // Follow backwards edges in residual network
            graph->forInNeighborsOf(u, [&](node, node v, edgeid eid) {
                if (!visited[v] && flow[eid] > 0) {
                    Q.push(v);
                    visited[v] = true;
                }
            });
        } else {
            graph->forNeighborsOf(u, [&](node, node v, edgeweight weight, edgeid eid) {
                if (!visited[v]
                    && (
                        // follow all edges that have remaining capacity
                        ((u >= v && flow[eid] < weight) || (u < v && -flow[eid] < weight))
                        // follow all edges that have flow in the opposite direction
                        || ((u >= v && flow[eid] < 0) || (u < v && flow[eid] > 0)))) {
                    Q.push(v);
                    visited[v] = true;
                }
            });
        }
    }

    return sourceSet;
}

edgeweight EdmondsKarp::getFlow(node u, node v) const {
    assureFinished();
    // edgeId() -> indexInOutEdgeArray() reads outEdges[u] without
    // validating u; check first.
    if (!graph->hasNode(u) || !graph->hasNode(v)) {
        throw std::invalid_argument("EdmondsKarp::getFlow: node is not in the graph");
    }
    if (graph->isDirected()) {
        return flow[graph->edgeId(u, v)];
    } else {
        if (u >= v) {
            return flow[graph->edgeId(u, v)] > 0 ? flow[graph->edgeId(u, v)] : 0;
        } else {
            return flow[graph->edgeId(u, v)] < 0 ? -flow[graph->edgeId(u, v)] : 0;
        }
    }
}

const std::vector<edgeweight> &EdmondsKarp::getFlowVector() const {
    assureFinished();
    return flow;
}

} /* namespace NetworKit */
