/*
 * GMLGraphWriter.cpp
 *
 *  Created on: 05.08.2013
 *      Author: Stefan Bertsch
 */

#include <fstream>
#include <iomanip>
#include <limits>

#include <networkit/auxiliary/Enforce.hpp>
#include <networkit/io/GMLGraphWriter.hpp>

namespace NetworKit {

void GMLGraphWriter::write(const Graph &G, std::string_view path) {
    std::ofstream file(path.data());
    Aux::enforceOpened(file);
    // write weights with enough digits to restore them exactly when reading
    file << std::setprecision(std::numeric_limits<edgeweight>::max_digits10);

    file << "graph [\n";
    if (G.isDirected()) {
        file << "  directed 1\n";
    }

    G.forNodes([&](node u) {
        file << "  node [\n";
        file << "    id " << u << "\n";
        file << "  ]\n";
    });

    G.forEdges([&](node u, node v, edgeweight w) {
        file << "  edge [\n";
        file << "    source " << u << "\n";
        file << "    target " << v << "\n";
        if (G.isWeighted()) {
            file << "    weight " << w << "\n";
        }
        file << "  ]\n";
    });
    file << "]\n";
}

} /* namespace NetworKit */
