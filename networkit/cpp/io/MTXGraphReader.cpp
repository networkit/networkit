#include <stdexcept>

#include <networkit/auxiliary/Enforce.hpp>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/io/MTXGraphReader.hpp>
#include <networkit/io/MTXParser.hpp>

namespace NetworKit {

Graph MTXGraphReader::read(std::string_view path) {
    MTXParser parser(path.data());

    auto header = parser.getHeader();
    auto size = parser.getMatrixSize();
    auto weighted = true;
    auto symmetric = true;

    if (header.field == MTXParser::Field::Pattern)
        weighted = false;
    if (header.symmetry == MTXParser::Symmetry::General)
        symmetric = false;

    Graph G(std::max(size.rows, size.columns), weighted, !symmetric);

    auto current_edge = parser.getNext(weighted);

    while (current_edge.has_value()) {
        WeightedEdge e = current_edge.value();
        if (e.u >= G.upperNodeIdBound() || e.v >= G.upperNodeIdBound()) {
            // addEdge's guard is assert-only; out-of-range ids would write
            // out of bounds in release.
            throw std::runtime_error("Invalid MTX file: node id out of range.");
        }
        G.addEdge(e.u, e.v, e.weight);
        current_edge = parser.getNext(weighted);
    }
    return G;
} // namespace NetworKit

} /* namespace NetworKit */
