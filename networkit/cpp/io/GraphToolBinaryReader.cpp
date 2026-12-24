/*
 * GraphToolBinaryReader.cpp
 *
 *  Created on: 02.12.14
 *      Author: Maximilian Vogel
 */

#include <cstdint>
#include <fstream>
#include <ios>
#include <stdexcept>
#include <string>
#include <vector>

#include <networkit/auxiliary/Enforce.hpp>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/io/GraphToolBinaryReader.hpp>

namespace NetworKit {

Graph GraphToolBinaryReader::read(std::string_view path) {
    std::ifstream file(path.data(), std::ios::binary | std::ios::in);
    Aux::enforceOpened(file);
    // if the header is ok, continue reading the file
    if (checkHeader(file)) {
        // TODO: write function to ignore the comment by skipping it.
        readComment(file);
        bool directed = getDirected(file);
        count n = getNumNodes(file);
        Graph G(n, false, directed);
        addOutNeighbours(file, n, G);
        file.close();
        G.shrinkToFit();
        return G;
    } else {
        throw std::runtime_error("File header is broken");
    }
}

bool GraphToolBinaryReader::checkHeader(std::ifstream &file) {
    uint8_t header[8];
    uint8_t reference[6] = {0xe2, 0x9b, 0xbe, 0x20, 0x67, 0x74};
    file.read((char *)header, 8);
    // compare the first 6 bytes of the header
    if (!std::equal(std::begin(reference), std::end(reference), std::begin(header))) {
        return false;
    }

    if (header[6] != 0x01) {
        // version byte not valid
        return false;
    }

    // get information about endianness
    if (header[7] == 0x00) {
        this->littleEndianness = true;
    } else if (header[7] == 0x01) {
        this->littleEndianness = false;
    } else {
        // endianness byte is wrong
        return false;
    }
    return true;
}

uint64_t GraphToolBinaryReader::getRemainingBytes(std::ifstream &file) {
    const std::streamoff position = file.tellg();
    file.seekg(0, std::ios::end);
    const std::streamoff end = file.tellg();
    file.seekg(position);
    if (!file || position < 0 || end < position)
        throw std::runtime_error("Cannot determine the size of the graph-tool file");
    return static_cast<uint64_t>(end - position);
}

std::string GraphToolBinaryReader::readComment(std::ifstream &file) {
    // get length of comment
    auto length = readType<uint64_t>(file, 8);
    if (length > getRemainingBytes(file))
        throw std::runtime_error("The comment of the graph-tool file is longer than the file");
    std::vector<char> comment(length);
    // read comment
    file.read(comment.data(), static_cast<std::streamsize>(length));
    if (static_cast<uint64_t>(file.gcount()) != length) {
        throw std::runtime_error("Unexpected end of file while reading graph-tool binary file");
    }
    return std::string(comment.data(), length);
}

bool GraphToolBinaryReader::getDirected(std::ifstream &file) {
    char c;
    file.read(&c, sizeof(char));
    if (file.gcount() != static_cast<std::streamsize>(sizeof(char))) {
        throw std::runtime_error("Unexpected end of file while reading graph-tool binary file");
    }
    if (c == 0x00) {
        return false;
    } else if (c == 0x01) {
        return true;
    }
    throw std::runtime_error("File contains invalid value for the directed flag");
}

uint64_t GraphToolBinaryReader::getNumNodes(std::ifstream &file) {
    const auto numNodes = readType<uint64_t>(file, 8);
    // Each node has at least its out-degree in the file.
    if (numNodes > getRemainingBytes(file) / sizeof(uint64_t))
        throw std::runtime_error("The number of nodes is too large for the graph-tool file");
    return numNodes;
}

uint64_t GraphToolBinaryReader::getOutDegree(std::ifstream &file, uint64_t u, int width,
                                             uint64_t &neighborBytes) {
    const auto degree = readType<uint64_t>(file, sizeof(uint64_t));
    if (degree > neighborBytes / width)
        throw std::runtime_error("The out-degree of node " + std::to_string(u)
                                 + " is too large for the graph-tool file");
    neighborBytes -= degree * width;
    return degree;
}

uint8_t GraphToolBinaryReader::getAdjacencyWidth(uint64_t n) {
    if (n < (uint64_t)1 << 8) {
        return 1;
    } else if (n < (uint64_t)1 << 16) {
        return 2;
    } else if (n < (uint64_t)1 << 32) {
        return 4;
    } else {
        return 8;
    } // error handling?
}

std::vector<std::vector<uint64_t>> GraphToolBinaryReader::getOutNeighbours(std::ifstream &file,
                                                                           uint64_t numNodes) {
    std::vector<std::vector<uint64_t>> adjacencies(numNodes);
    // value of numNodes determines the size of the unsigned integer type storing the node ids
    int width = (int)getAdjacencyWidth(numNodes);
    // getNumNodes has checked that the out-degrees of all nodes fit into the file
    uint64_t neighborBytes = getRemainingBytes(file) - numNodes * sizeof(uint64_t);
    // iterate over each node
    for (uint64_t u = 0; u < numNodes; ++u) {
        // get number of adjacencies for the current node
        uint64_t numOutNeighbours = getOutDegree(file, u, width, neighborBytes);
        // iterate over adjacencies of a noede
        for (uint64_t v = 0; v < numOutNeighbours; ++v) {
            // read current adjacency and add it to the adjacency list
            uint64_t node = readType<uint64_t>(file, width);
            if (node >= numNodes) {
                throw std::runtime_error("File contains neighbor id " + std::to_string(node)
                                         + " which is not smaller than the number of nodes ("
                                         + std::to_string(numNodes) + ")");
            }
            adjacencies[u].push_back(node);
        }
    }
    return adjacencies;
}

void GraphToolBinaryReader::addOutNeighbours(std::ifstream &file, uint64_t numNodes, Graph &G) {
    // value of numNodes determines the size of the unsigned integer type storing the node ids
    int width = (int)getAdjacencyWidth(numNodes);
    // getNumNodes has checked that the out-degrees of all nodes fit into the file
    uint64_t neighborBytes = getRemainingBytes(file) - numNodes * sizeof(uint64_t);
    // iterate over each node
    for (uint64_t u = 0; u < numNodes; ++u) {
        // get number of adjacencies for the current node
        uint64_t numOutNeighbours = getOutDegree(file, u, width, neighborBytes);
        for (uint64_t v = 0; v < numOutNeighbours; ++v) {
            // read current adjacency and add edge
            uint64_t node = readType<uint64_t>(file, width);
            if (node >= numNodes) {
                throw std::runtime_error("File contains neighbor id " + std::to_string(node)
                                         + " which is not smaller than the number of nodes ("
                                         + std::to_string(numNodes) + ")");
            }
            if (!G.addEdge(u, node, defaultEdgeWeight, true))
                WARN("Not adding edge ", u, "-", node, " since it is already present.");
        }
    }
}

} /* namespace NetworKit */
