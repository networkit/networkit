/*
 * DGSWriter.hpp
 *
 *  Created on: 14.01.2014
 *      Author: cls
 */

#ifndef NETWORKIT_DYNAMICS_DGS_WRITER_HPP_
#define NETWORKIT_DYNAMICS_DGS_WRITER_HPP_

#include <vector>

#include <networkit/dynamics/GraphEvent.hpp>

namespace NetworKit {

/**
 * @ingroup dynamics
 */
class DGSWriter final {
public:
    DGSWriter() = default;

    /**
     * Writes the event stream to a DGS file.
     *
     * @throws std::runtime_error if the file cannot be opened.
     */
    void write(std::vector<GraphEvent> &stream, std::string_view path);
};

} /* namespace NetworKit */

#endif // NETWORKIT_DYNAMICS_DGS_WRITER_HPP_
