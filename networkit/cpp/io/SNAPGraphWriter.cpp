/*
 * SNAPGraphWriter.cpp
 *
 *  Created on: 24.09.2013
 *      Author: cls
 */

#include <fstream>
#include <vector>

#include <networkit/auxiliary/Enforce.hpp>
#include <networkit/io/SNAPGraphWriter.hpp>

namespace NetworKit {

void SNAPGraphWriter::write(const Graph &G, std::string_view path) {
    std::ofstream file(path.data());
    Aux::enforceOpened(file);

    // write "problem line" - n, m, directed/undirected, weighted/weight type
    file << "p " << G.numberOfNodes() << " " << G.numberOfEdges() << " u u 0\n"; // FIXME: makeshift

    // forEdges yields ORIGINAL node ids; on graphs with deleted nodes they
    // exceed the declared node count, which made the written file unparseable
    // (edges referenced nodes beyond the header). Compact the ids to
    // 0..numberOfNodes()-1 like the other writers do.
    std::vector<node> idMap(G.upperNodeIdBound(), none);
    count next = 0;
    G.forNodes([&](node u) { idMap[u] = next++; });
    G.forEdges([&](node u, node v) { file << idMap[u] << " " << idMap[v] << '\n'; });

    file.close();
}

} /* namespace NetworKit */
