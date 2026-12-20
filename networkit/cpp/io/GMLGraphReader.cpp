/*
 * GMLGraphReader.cpp
 *
 *  Created on: 18.09.2014
 *      Author: Maximilian Vogel (maximilian.vogel@student.kit.edu)
 */

#include <cmath>
#include <exception>
#include <fstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include <tlx/define/attribute_fallthrough.hpp>

#include <networkit/auxiliary/Enforce.hpp>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/StringTools.hpp>
#include <networkit/io/GMLGraphReader.hpp>

namespace NetworKit {

namespace {

// Parses the value of an edge weight. Throws if the value is not a number, is out of range, or is
// not finite (DevGuide I2).
edgeweight parseEdgeWeight(const std::string &value) {
    edgeweight w = 0;
    std::size_t pos = 0;
    try {
        w = std::stod(value, &pos);
    } catch (const std::logic_error &) {
        pos = 0;
    }
    // pos is 0 if no number was parsed; it differs from the size if trailing characters remain
    if (pos == 0 || pos != value.size()) {
        throw std::runtime_error("GML edge weight is not a number or out of range: " + value);
    }
    if (!std::isfinite(w)) {
        throw std::runtime_error("GML edge weight must be finite, got: " + value);
    }
    return w;
}

} // namespace

Graph GMLGraphReader::read(std::string_view path) {
    std::ifstream graphFile(path.data());
    Aux::enforceOpened(graphFile);
    std::string line;

    std::unordered_map<std::string, node> nodeMap;
    // edges are collected and added once all nodes and edges are read, because the graph
    // can only be marked as weighted when it is constructed
    std::vector<std::tuple<node, node, edgeweight>> edges;
    bool weighted = false;

    auto ignoreWhitespaces = [](std::string &s, index i) {
        index newIdx = i;
        index end = s.size();
        while (s[newIdx] == ' ' && newIdx < end)
            ++newIdx;
        return newIdx;
    };

    auto getPair = [&ignoreWhitespaces](std::string &s) {
        if (s.find("[") < s.size()) {
            throw std::runtime_error("found opening bracket");
        } else if (s.find("]") < s.size()) {
            throw std::runtime_error("found closing bracket");
        }
        index length = s.size();
        index start = ignoreWhitespaces(s, 0);
        index i = start;
        while (s[i] != ' ' && i < length)
            ++i;
        index end = i;
        std::string key = s.substr(start, end - start);
        i = ignoreWhitespaces(s, i + 1);
        start = i;
        while (s[i] != ' ' && i < length)
            ++i;
        end = i;
        std::string value = s.substr(start, end - start);
        return std::make_pair(key, value);
    };

    auto parseNode = [&](Graph &G) {
        bool closed = false;
        if (line.find("node") < line.size() && line.find("[") < line.size()) {
            std::getline(graphFile, line);
            closed = line.find("]") < line.size();
            while (!closed) {
                try {
                    auto pair = getPair(line);
                    if (pair.first == "id") {
                        // currently, node attributes are ignored and only the id is relevant for
                        // edges later on
                        node u = G.addNode();
                        nodeMap.insert(std::make_pair(pair.second, u));
                        DEBUG("added node: ", u, ", ", pair.second);
                    }
                } catch (const std::exception &e) {
                    return false;
                }
                std::getline(graphFile, line);
                closed = line.find("]") < line.size();
            }
        } else {
            return false;
        }
        if (closed) {
            return true;
        } else {
            return false;
        }
    };

    auto parseEdge = [&]() {
        if (line.find("edge") < line.size() && line.find("[") < line.size()) {
            std::getline(graphFile, line);
            node u = 0;
            node v = 0;
            // the weight is parsed after the loop, outside the try, so an invalid weight throws
            bool hasWeight = false;
            std::string weightValue;
            while (!(line.find("]") < line.size())) {
                try {
                    auto pair = getPair(line);
                    if (pair.first == "source") {
                        // currently, node attributes are ignored and only the id is relevant for
                        // edges later on
                        u = nodeMap[pair.second];
                    } else if (pair.first == "target") {
                        v = nodeMap[pair.second];
                    } else if (pair.first == "weight") {
                        weightValue = pair.second;
                        hasWeight = true;
                    }
                } catch (const std::exception &e) {
                    return false;
                }
                std::getline(graphFile, line);
            }
            edgeweight w = defaultEdgeWeight;
            if (hasWeight) {
                w = parseEdgeWeight(weightValue);
                weighted = true;
            }
            edges.emplace_back(u, v, w);
        } else {
            return false;
        }
        if (line.find("]") < line.size()) {
            return true;
        } else {
            return false;
        }
    };

    auto parseGraph = [&]() {
        Graph G;
        int key_type = 0; // 0 for graph keys, 1 for node, 2 for edges
        bool directed = false;
        std::getline(graphFile, line);
        index pos = line.find("graph");
        bool graphTagFound = pos < line.size();
        if (graphTagFound) {
            if (line.find("[", pos) < line.size()) {
                while (graphFile.good()) {
                    std::getline(graphFile, line);
                    switch (key_type) {
                    case 0:
                        try {
                            auto pair = getPair(line);
                            // currently, it is only interesting, if the graph is directed
                            if (pair.first == "directed" && pair.second == "1") {
                                directed = true;
                                DEBUG("set directed to true");
                            }
                            break;
                        } catch (const std::exception &e) {
                            if (directed) {
                                G = Graph(0, false, true);
                            } else {
                                G = Graph(0, false, false);
                            }
                            ++key_type;
                        }
                    case 1:
                        if (parseNode(G)) {
                            break;
                        } else {
                            ++key_type;
                            DEBUG("couldn't parse node; key type is now: ", key_type);
                        }
                        TLX_ATTRIBUTE_FALLTHROUGH;
                    case 2:
                        if (parseEdge()) {
                            break;
                        } else {
                            DEBUG("parsing edge went wrong");
                            ++key_type;
                        }
                        TLX_ATTRIBUTE_FALLTHROUGH;
                    default:
                        if (!(line.find("]") < line.size())) {
                            DEBUG("expected closing bracket \"]\", got: ", line);
                        }
                    }
                } // at the end of the file, make sure the closing bracket is there.
            } else {
                throw std::runtime_error("GML graph file broken");
            }
        } else {
            throw std::runtime_error("graph key not found");
        }
        Graph result(G.numberOfNodes(), weighted, G.isDirected());
        for (const auto &[u, v, w] : edges) {
            if (!result.addEdge(u, v, w, true)) {
                WARN("Not adding edge ", u, "-", v, " since it is already present.");
            } else {
                DEBUG("added edge ", u, ", ", v);
            }
        }
        return result;
    };

    Graph G = parseGraph();
    G.shrinkToFit();
    return G;
}

} /* namespace NetworKit */
