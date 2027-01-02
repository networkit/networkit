/*
 * GraphUpdater.hpp
 *
 *  Created on: 27.12.2013
 *      Author: cls
 */

#ifndef NETWORKIT_DYNAMICS_GRAPH_UPDATER_HPP_
#define NETWORKIT_DYNAMICS_GRAPH_UPDATER_HPP_

#include <networkit/dynamics/GraphEvent.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * @ingroup dynamics
 */
class GraphUpdater final {

public:
    GraphUpdater(Graph &G);

    /**
     * Applies the event stream to the graph.
     *
     * @throws std::invalid_argument if an event references a node or edge
     * that is not in the graph (or, for NODE_RESTORATION, a node that is
     * not deleted).
     */
    void update(const std::vector<GraphEvent> &stream);

    const std::vector<std::pair<count, count>> &getSizeTimeline() const;

    static bool compare(GraphEvent a, GraphEvent b);
    static bool equal(GraphEvent a, GraphEvent b);

private:
    Graph *G;
    std::vector<std::pair<count, count>> size;
};

} /* namespace NetworKit */

#endif // NETWORKIT_DYNAMICS_GRAPH_UPDATER_HPP_
