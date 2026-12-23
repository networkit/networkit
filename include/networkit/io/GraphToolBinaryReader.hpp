/*
 * GraphToolBinaryReader.hpp
 *
 *  Created on: 02.12.14
 *      Author: Maximilian Vogel
 */

#ifndef NETWORKIT_IO_GRAPH_TOOL_BINARY_READER_HPP_
#define NETWORKIT_IO_GRAPH_TOOL_BINARY_READER_HPP_

#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <networkit/io/GraphReader.hpp>

namespace NetworKit {

/**
 * Reads graphs from files in the binary format defined by graph-tool[1].
 * [1]: http://graph-tool.skewed.de/static/doc/gt_format.html
 */
class GraphToolBinaryReader final : public GraphReader {

public:
    GraphToolBinaryReader() = default; // nullary constructor for Python shell

    /**
     * Given the path of an input file, read the graph contained.
     *
     * @param[in]  path  input file path
     * @throws std::runtime_error if the length of the comment, the number of nodes or an out-degree
     * is larger than the rest of the file allows, or if the size of the file is unknown.
     */
    Graph read(std::string_view path) override;

private:
    bool littleEndianness;

    // Returns the number of bytes between the read position and the end of the file.
    uint64_t getRemainingBytes(std::ifstream &file);

    // Reads the out-degree of node u and subtracts the size of its neighbor ids from
    // neighborBytes, the number of bytes that are left for neighbor ids.
    uint64_t getOutDegree(std::ifstream &file, uint64_t u, int width, uint64_t &neighborBytes);

    void addOutNeighbours(std::ifstream &file, uint64_t numNodes, Graph &G);

    std::vector<std::vector<uint64_t>> getOutNeighbours(std::ifstream &file, uint64_t numNodes);

    uint8_t getAdjacencyWidth(uint64_t n);

    uint64_t getNumNodes(std::ifstream &file);

    bool getDirected(std::ifstream &file);

    std::string readComment(std::ifstream &file);

    bool checkHeader(std::ifstream &file);

    template <typename Type>
    Type readType(std::ifstream &file, int width) {
        Type val = 0;
        uint8_t *bytes = new uint8_t[width];
        file.read((char *)bytes, width);
        if (file.gcount() != static_cast<std::streamsize>(width)) {
            delete[] bytes;
            throw std::runtime_error("Unexpected end of file while reading graph-tool binary file");
        }
        if (this->littleEndianness) {
            for (int i = 0; i < width; ++i) {
                val |= ((Type)bytes[i] << (i * 8));
            }
        } else {
            for (int i = 0; i < width; ++i) {
                val |= ((Type)bytes[i] << (width - 1 - i) * 8);
            }
        }
        delete[] bytes;
        return val;
    }
};

} /* namespace NetworKit */
#endif // NETWORKIT_IO_GRAPH_TOOL_BINARY_READER_HPP_
