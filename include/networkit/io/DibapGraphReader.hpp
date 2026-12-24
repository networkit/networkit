/*
 * DibapGraphReader.hpp
 *
 *  Created on: Jun 12, 2013
 *      Author: Henning
 */

#ifndef NETWORKIT_IO_DIBAP_GRAPH_READER_HPP_
#define NETWORKIT_IO_DIBAP_GRAPH_READER_HPP_

#ifndef NETWORKIT_WINDOWS

#include <stdexcept>
#include <string_view>
#include <vector>

#include <networkit/graph/Graph.hpp>
#include <networkit/io/GraphReader.hpp>
#include <networkit/viz/Point.hpp>

namespace NetworKit {

/**
 * @ingroup io
 * TODO: class documentation
 */
class DibapGraphReader final : public GraphReader {
public:
    DibapGraphReader() = default;

    /**
     * Reads a graph from a DibaP file.
     *
     * @param[in] path  Path to the DibaP file.
     * @return The graph read from the file.
     * @throws std::runtime_error if the file cannot be opened, is malformed, or contains a
     *         negative vertex count.
     */
    Graph read(std::string_view path) override;

    const std::vector<Point<coordinate>> &getCoordinates() const noexcept { return coordinates; }

    std::vector<Point<coordinate>> moveCoordinates() { return std::move(coordinates); }

private:
    std::vector<Point<coordinate>> coordinates;
};

} /* namespace NetworKit */

#endif // NETWORKIT_WINDOWS

#endif // NETWORKIT_IO_DIBAP_GRAPH_READER_HPP_
