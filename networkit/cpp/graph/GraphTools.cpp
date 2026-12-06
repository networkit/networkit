#include <algorithm>
#include <queue>
#include <span>
#include <unordered_map>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/graph/TopologicalSort.hpp>

namespace NetworKit {

namespace GraphTools {

std::vector<node> topologicalSort(
    const Graph &G, const std::unordered_map<node, node> &nodeIdMapping, bool checkMapping) {
    return topologicalSort<Graph>(G, nodeIdMapping, checkMapping);
}

} // namespace GraphTools
} // namespace NetworKit
