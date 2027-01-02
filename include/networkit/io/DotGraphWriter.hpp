/*
 * DotGraphWriter.hpp
 *
 *  Created on: Jun 5, 2013
 *      Author: forigem
 */

#ifndef NETWORKIT_IO_DOT_GRAPH_WRITER_HPP_
#define NETWORKIT_IO_DOT_GRAPH_WRITER_HPP_

#include <string_view>

#include <networkit/graph/Graph.hpp>
#include <networkit/io/GraphWriter.hpp>

namespace NetworKit {

/**
 * @ingroup io
 *
 * Writes edges in Graphviz DOT format as undirected edges without weights.
 * Isolated nodes are omitted.
 */
template <class GraphT>
class GenericDotGraphWriter final : public GraphWriterBase<GraphT> {
public:
    /**
     * Write a graph to a DOT file.
     *
     * @param[in] G The graph to write.
     * @param[in] path The output file path.
     */
    void write(const GraphT &G, std::string_view path) override;
};

using DotGraphWriter = GenericDotGraphWriter<Graph>;

} /* namespace NetworKit */

#include <networkit/io/DotGraphWriterImpl.hpp>

#endif // NETWORKIT_IO_DOT_GRAPH_WRITER_HPP_
