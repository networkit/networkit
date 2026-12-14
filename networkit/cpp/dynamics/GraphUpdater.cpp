/*
 * GraphUpdater.cpp
 *
 *  Created on: 27.12.2013
 *      Author: cls
 */

#include <stdexcept>
#include <string>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/dynamics/GraphUpdater.hpp>

namespace NetworKit {

GraphUpdater::GraphUpdater(Graph &G) : G(&G) {}

void GraphUpdater::update(const std::vector<GraphEvent> &stream) {
    // Events used to be applied blindly: removeNode/restoreNode/addEdge/
    // removeEdge guard with debug-only asserts (debug abort; release OOB),
    // and setWeight silently INSERTS a missing edge — a malformed stream
    // mutated the topology or crashed instead of raising an error.
    auto requireLive = [&](node u, const char *what) {
        if (!G->hasNode(u)) {
            throw std::invalid_argument(std::string("GraphUpdater: ") + what +
                                        " references a node that is not in the graph (u=" +
                                        std::to_string(u) + ")");
        }
    };
    for (GraphEvent ev : stream) {
        TRACE("event: ", ev.toString());
        switch (ev.type) {
        case GraphEvent::NODE_ADDITION: {
            G->addNode();
            break;
        }
        case GraphEvent::NODE_REMOVAL: {
            requireLive(ev.u, "NODE_REMOVAL");
            G->removeNode(ev.u);
            break;
        }
        case GraphEvent::NODE_RESTORATION: {
            if (ev.u >= G->upperNodeIdBound() || G->hasNode(ev.u)) {
                throw std::invalid_argument(
                    "GraphUpdater: NODE_RESTORATION references a node that is "
                    "not deleted (or out of range)");
            }
            G->restoreNode(ev.u);
            break;
        }
        case GraphEvent::EDGE_ADDITION: {
            requireLive(ev.u, "EDGE_ADDITION");
            requireLive(ev.v, "EDGE_ADDITION");
            G->addEdge(ev.u, ev.v, ev.w);
            break;
        }
        case GraphEvent::EDGE_REMOVAL: {
            requireLive(ev.u, "EDGE_REMOVAL");
            requireLive(ev.v, "EDGE_REMOVAL");
            G->removeEdge(ev.u, ev.v);
            break;
        }
        case GraphEvent::EDGE_WEIGHT_UPDATE: {
            requireLive(ev.u, "EDGE_WEIGHT_UPDATE");
            requireLive(ev.v, "EDGE_WEIGHT_UPDATE");
            if (!G->hasEdge(ev.u, ev.v)) {
                throw std::invalid_argument(
                    "GraphUpdater: EDGE_WEIGHT_UPDATE references an edge that "
                    "does not exist");
            }
            G->setWeight(ev.u, ev.v, ev.w);
            break;
        }
        case GraphEvent::EDGE_WEIGHT_INCREMENT: {
            requireLive(ev.u, "EDGE_WEIGHT_INCREMENT");
            requireLive(ev.v, "EDGE_WEIGHT_INCREMENT");
            if (!G->hasEdge(ev.u, ev.v)) {
                // setWeight would silently INSERT the missing edge
                throw std::invalid_argument(
                    "GraphUpdater: EDGE_WEIGHT_INCREMENT references an edge "
                    "that does not exist");
            }
            G->setWeight(ev.u, ev.v, G->weight(ev.u, ev.v) + ev.w);
            break;
        }
        case GraphEvent::TIME_STEP: {
            G->timeStep();
            break;
        }
        default: {
            throw std::runtime_error("unknown event type");
        }
        }
    }
    // record graph size
    size.emplace_back(G->numberOfNodes(), G->numberOfEdges());
}

const std::vector<std::pair<count, count>> &GraphUpdater::getSizeTimeline() const {
    return size;
}

} /* namespace NetworKit */
