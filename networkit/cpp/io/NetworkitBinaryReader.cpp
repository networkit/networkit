/*
 * NetworkitBinaryReader.cpp
 *
 * Author: Charmaine Ndolo <charmaine.ndolo@b-tu.de>
 *
 */

#include <atomic>
#include <exception>
#include <fstream>
#include <limits>
#include <string>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/io/MemoryMappedFile.hpp>
#include <networkit/io/NetworkitBinaryGraph.hpp>
#include <networkit/io/NetworkitBinaryReader.hpp>

const char *accessData(const NetworKit::MemoryMappedFile &source) {
    return source.cbegin();
}

const char *accessData(const std::vector<uint8_t> &source) {
    return reinterpret_cast<const char *>(source.data());
}

namespace NetworKit {

Graph NetworkitBinaryReader::read(std::string_view path) {
    MemoryMappedFile mmfile(path);
    Graph G = readData(mmfile);
    return G;
}

Graph NetworkitBinaryReader::readFromBuffer(const std::vector<uint8_t> &data) {
    return readData(data);
}

template <class T>
Graph NetworkitBinaryReader::readData(const T &source) {
    nkbg::Header header{};
    nkbg::WeightFormat weightFormat;

    const uint64_t bufferSize = source.size();
    const char *startIt = accessData(source);
    if (bufferSize < sizeof(header.magic))
        throw std::runtime_error("Networkit binary graph is incomplete: missing header");

    memcpy(header.magic, startIt, sizeof(header.magic));
    if (!memcmp("nkbg002", header.magic, sizeof(header.magic))) {
        version = 2;
    } else if (!memcmp("nkbg003", header.magic, sizeof(header.magic))) {
        version = 3;
    } else if (!memcmp("nkbg004", header.magic, sizeof(header.magic))) {
        version = 4;
    } else {
        throw std::runtime_error("Reader expected another magic value");
    }

    const uint64_t headerSize =
        version > 2 ? sizeof(nkbg::Header) : offsetof(nkbg::Header, offsetAdjIdLists);
    if (bufferSize < headerSize)
        throw std::runtime_error("Networkit binary graph is incomplete: truncated header");
    memcpy(&header, startIt, headerSize);

    directed = header.features & nkbg::DIR_MASK;
    const uint64_t weightFormatValue = (header.features & nkbg::WGHT_MASK) >> nkbg::WGHT_SHIFT;
    if (weightFormatValue > static_cast<uint64_t>(nkbg::WeightFormat::FLOAT))
        throw std::runtime_error("Networkit binary graph has an invalid weight format");
    weightFormat = static_cast<nkbg::WeightFormat>(weightFormatValue);
    indexed = version >= 3 && (header.features & nkbg::INDEX_MASK) >> nkbg::INDEX_SHIFT;
    weighted = weightFormat != nkbg::WeightFormat::NONE;
    nodes = header.nodes;
    chunks = header.chunks;

    DEBUG("# nodes here = ", nodes);
    DEBUG("# chunks here = ", chunks);

    if (nodes == 0) {
        const uint64_t emptyGraphSize = headerSize + sizeof(uint64_t);
        if (bufferSize != emptyGraphSize)
            throw std::runtime_error(
                "Networkit binary graph has an invalid empty-graph representation");

        uint64_t zero;
        memcpy(&zero, startIt + headerSize, sizeof(zero));
        if (zero != 0)
            throw std::runtime_error(
                "Networkit binary graph has an invalid empty-graph representation");

        Graph G(nodes, weighted, directed);
        if (indexed)
            G.indexEdges();
        return G;
    }

    if (chunks == 0 || chunks > nodes)
        throw std::runtime_error("Networkit binary graph has an invalid number of chunks");

    auto checkedAdd = [](uint64_t a, uint64_t b, const char *description) {
        if (b > std::numeric_limits<uint64_t>::max() - a)
            throw std::runtime_error(std::string("Networkit binary graph has an overflowing ")
                                     + description);
        return a + b;
    };
    auto checkedMultiply = [](uint64_t a, uint64_t b, const char *description) {
        if (a != 0 && b > std::numeric_limits<uint64_t>::max() / a)
            throw std::runtime_error(std::string("Networkit binary graph has an overflowing ")
                                     + description);
        return a * b;
    };
    auto checkedSubtract = [](uint64_t a, uint64_t b, const char *description) {
        if (b > a)
            throw std::runtime_error(std::string("Networkit binary graph has an invalid ")
                                     + description);
        return a - b;
    };
    auto readUint64 = [&](uint64_t offset) {
        if (offset > bufferSize || bufferSize - offset < sizeof(uint64_t))
            throw std::runtime_error("Networkit binary graph is incomplete: truncated integer");
        uint64_t value;
        memcpy(&value, startIt + offset, sizeof(value));
        return value;
    };

    const uint64_t offsetTableBytes =
        checkedMultiply(chunks - 1, sizeof(uint64_t), "chunk offset table");
    const uint64_t twoOffsetTables = checkedMultiply(offsetTableBytes, 2, "inactive offset tables");
    const uint64_t baseDataBytes = checkedAdd(nodes, offsetTableBytes, "base-data section size");
    const uint64_t baseDataEnd =
        checkedAdd(header.offsetBaseData, baseDataBytes, "base-data section end");

    if (header.offsetBaseData < headerSize || baseDataEnd > bufferSize
        || baseDataEnd > header.offsetAdjLists)
        throw std::runtime_error("Networkit binary graph has an incomplete base-data section");

    if (weighted) {
        if (header.offsetWeightLists == 0 || header.offsetWeightTranspose == 0)
            throw std::runtime_error("Networkit binary graph is missing its weight sections");
    }

    if (indexed) {
        if (header.offsetAdjIdLists == 0 || header.offsetAdjIdTranspose == 0)
            throw std::runtime_error("Networkit binary graph is missing its edge-id sections");
    }

    uint64_t transposeEnd;
    if (weighted) {
        transposeEnd = header.offsetWeightLists;
    } else if (indexed) {
        transposeEnd = checkedSubtract(header.offsetAdjIdLists, twoOffsetTables,
                                       "padding before the edge-id sections");
    } else {
        const uint64_t inactiveTables = checkedAdd(
            twoOffsetTables, version > 2 ? twoOffsetTables : 0, "inactive offset-table padding");
        transposeEnd = checkedSubtract(bufferSize, inactiveTables, "trailing offset-table padding");
    }

    uint64_t weightTransposeEnd = 0;
    if (weighted) {
        weightTransposeEnd = indexed
                                 ? header.offsetAdjIdLists
                                 : checkedSubtract(bufferSize, version > 2 ? twoOffsetTables : 0,
                                                   "trailing edge-id offset-table padding");
    }

    struct Section {
        uint64_t start{};
        uint64_t end{};
        uint64_t payloadStart{};
        std::vector<uint64_t> chunkStarts;
    };

    auto makeSection = [&](uint64_t start, uint64_t end, uint64_t tableHeaderBytes,
                           const char *description) {
        if (start < headerSize || start > end || end > bufferSize || tableHeaderBytes > end - start)
            throw std::runtime_error(std::string("Networkit binary graph has an invalid ")
                                     + description + " section");

        Section section;
        section.start = start;
        section.end = end;
        section.payloadStart = start + tableHeaderBytes;
        section.chunkStarts.reserve(chunks + 1);
        section.chunkStarts.push_back(section.payloadStart);

        uint64_t previousOffset = 0;
        const uint64_t payloadSize = end - section.payloadStart;
        for (uint64_t c = 1; c < chunks; ++c) {
            const uint64_t offset = readUint64(start + (c - 1) * sizeof(uint64_t));
            if (offset < previousOffset || offset > payloadSize)
                throw std::runtime_error(std::string("Networkit binary graph has invalid ")
                                         + description + " chunk offsets");
            section.chunkStarts.push_back(section.payloadStart + offset);
            previousOffset = offset;
        }
        section.chunkStarts.push_back(end);
        if (section.chunkStarts[chunks - 1] > end)
            throw std::runtime_error(std::string("Networkit binary graph has an invalid last ")
                                     + description + " chunk");
        return section;
    };

    const uint64_t adjacencyTableBytes =
        checkedAdd(offsetTableBytes, sizeof(uint64_t), "adjacency table");
    Section adjacency = makeSection(header.offsetAdjLists, header.offsetAdjTranspose,
                                    adjacencyTableBytes, "adjacency");
    Section transpose =
        makeSection(header.offsetAdjTranspose, transposeEnd, adjacencyTableBytes, "transpose");
    Section adjacencyWeights;
    Section transposeWeights;
    Section adjacencyIds;
    Section transposeIds;
    if (weighted) {
        adjacencyWeights = makeSection(header.offsetWeightLists, header.offsetWeightTranspose,
                                       offsetTableBytes, "adjacency-weight");
        transposeWeights = makeSection(header.offsetWeightTranspose, weightTransposeEnd,
                                       offsetTableBytes, "transpose-weight");
    }
    if (indexed) {
        adjacencyIds = makeSection(header.offsetAdjIdLists, header.offsetAdjIdTranspose,
                                   offsetTableBytes, "adjacency-edge-id");
        transposeIds = makeSection(header.offsetAdjIdTranspose, bufferSize, offsetTableBytes,
                                   "transpose-edge-id");
    }

    const uint64_t adjListSize = readUint64(header.offsetAdjLists + offsetTableBytes);
    const uint64_t transposeListSize = readUint64(header.offsetAdjTranspose + offsetTableBytes);
    if (adjListSize != transposeListSize)
        throw std::runtime_error(
            "Networkit binary graph has different adjacency and transpose edge counts");

    std::vector<uint64_t> firstVert;
    firstVert.reserve(chunks + 1);
    firstVert.push_back(0);
    uint64_t previousVertex = 0;
    const uint64_t firstVertexOffset = header.offsetBaseData + nodes;
    for (uint64_t c = 1; c < chunks; ++c) {
        const uint64_t first = readUint64(firstVertexOffset + (c - 1) * sizeof(uint64_t));
        if (first < previousVertex || first > nodes)
            throw std::runtime_error("Networkit binary graph has invalid chunk vertex bounds");
        firstVert.push_back(first);
        previousVertex = first;
    }
    firstVert.push_back(nodes);

    Graph G(nodes, weighted, directed);
    if (indexed)
        G.indexEdges();

    for (uint64_t i = 0; i < nodes; ++i) {
        uint8_t flag;
        memcpy(&flag, startIt + header.offsetBaseData + i, sizeof(flag));
        const bool deleted = version < 4 ? !(flag & nkbg::DELETED_BIT) : flag & nkbg::DELETED_BIT;
        if (deleted)
            G.removeNode(i);
    }

    G.setEdgeCount(unsafe, adjListSize);

    std::atomic<count> selfLoops{0};
    edgeid omega = 0;
    std::vector<uint64_t> parsedAdjacency(chunks);
    std::vector<uint64_t> parsedTranspose(chunks);

    auto constructGraph = [&](uint64_t c) {
        const node vertex = firstVert[c];
        uint64_t off = adjacency.chunkStarts[c];
        const uint64_t adjEnd = adjacency.chunkStarts[c + 1];
        uint64_t transpOff = transpose.chunkStarts[c];
        const uint64_t transpEnd = transpose.chunkStarts[c + 1];
        uint64_t wghtOff = weighted ? adjacencyWeights.chunkStarts[c] : 0;
        const uint64_t wghtEnd = weighted ? adjacencyWeights.chunkStarts[c + 1] : 0;
        uint64_t transWghtOff = weighted ? transposeWeights.chunkStarts[c] : 0;
        const uint64_t transWghtEnd = weighted ? transposeWeights.chunkStarts[c + 1] : 0;
        uint64_t indexOff = indexed ? adjacencyIds.chunkStarts[c] : 0;
        const uint64_t indexEnd = indexed ? adjacencyIds.chunkStarts[c + 1] : 0;
        uint64_t transIndexOff = indexed ? transposeIds.chunkStarts[c] : 0;
        const uint64_t transIndexEnd = indexed ? transposeIds.chunkStarts[c + 1] : 0;
        const uint64_t n = firstVert[c + 1] - firstVert[c];
        uint64_t localAdjacency = 0;
        uint64_t localTranspose = 0;

        auto decode = [&](uint64_t &offset, uint64_t end, uint64_t &value) {
            if (offset > end)
                throw std::runtime_error("Networkit binary graph has an invalid chunk range");
            offset += nkbg::varIntDecode(reinterpret_cast<const uint8_t *>(startIt + offset),
                                         static_cast<size_t>(end - offset), value);
        };

        auto readWeight = [&](uint64_t &offset, uint64_t end) {
            double weight = defaultEdgeWeight;
            switch (weightFormat) {
            case nkbg::WeightFormat::VARINT: {
                uint64_t unsignedWeight;
                decode(offset, end, unsignedWeight);
                weight = unsignedWeight;
            } break;
            case nkbg::WeightFormat::SIGNED_VARINT: {
                uint64_t unsignedWeight;
                decode(offset, end, unsignedWeight);
                weight = nkbg::zigzagDecode(unsignedWeight);
            } break;
            case nkbg::WeightFormat::DOUBLE:
                if (offset > end || end - offset < sizeof(double))
                    throw std::runtime_error(
                        "Networkit binary graph is incomplete: truncated double weight");
                memcpy(&weight, startIt + offset, sizeof(double));
                offset += sizeof(double);
                break;
            case nkbg::WeightFormat::FLOAT: {
                if (offset > end || end - offset < sizeof(float))
                    throw std::runtime_error(
                        "Networkit binary graph is incomplete: truncated float weight");
                float floatWeight;
                memcpy(&floatWeight, startIt + offset, sizeof(float));
                offset += sizeof(float);
                weight = floatWeight;
            } break;
            case nkbg::WeightFormat::NONE:
                break;
            }
            return weight;
        };

        auto readId = [&](uint64_t &offset, uint64_t end) {
            edgeid id = 0;
            if (indexed)
                decode(offset, end, id);
            return id;
        };

        auto validateEntryCount = [&](uint64_t count, uint64_t neighborOffset, uint64_t neighborEnd,
                                      uint64_t weightOffset, uint64_t weightEnd, uint64_t idOffset,
                                      uint64_t idEnd) {
            if (neighborOffset > neighborEnd || count > neighborEnd - neighborOffset)
                throw std::runtime_error(
                    "Networkit binary graph has an impossible adjacency count");
            if (weighted) {
                if (weightOffset > weightEnd)
                    throw std::runtime_error("Networkit binary graph has an invalid weight range");
                const uint64_t remainingWeights = weightEnd - weightOffset;
                if ((weightFormat == nkbg::WeightFormat::DOUBLE
                     && count > remainingWeights / sizeof(double))
                    || (weightFormat == nkbg::WeightFormat::FLOAT
                        && count > remainingWeights / sizeof(float))
                    || ((weightFormat == nkbg::WeightFormat::VARINT
                         || weightFormat == nkbg::WeightFormat::SIGNED_VARINT)
                        && count > remainingWeights))
                    throw std::runtime_error(
                        "Networkit binary graph has an impossible weight count");
            }
            if (indexed && (idOffset > idEnd || count > idEnd - idOffset))
                throw std::runtime_error("Networkit binary graph has an impossible edge-id count");
        };

        for (uint64_t i = 0; i < n; ++i) {
            const uint64_t curr = vertex + i;
            uint64_t outNbrs;
            decode(off, adjEnd, outNbrs);
            uint64_t inNbrs;
            decode(transpOff, transpEnd, inNbrs);

            validateEntryCount(outNbrs, off, adjEnd, wghtOff, wghtEnd, indexOff, indexEnd);
            validateEntryCount(inNbrs, transpOff, transpEnd, transWghtOff, transWghtEnd,
                               transIndexOff, transIndexEnd);
            if (outNbrs > std::numeric_limits<uint64_t>::max() - localAdjacency
                || inNbrs > std::numeric_limits<uint64_t>::max() - localTranspose)
                throw std::runtime_error("Networkit binary graph has an overflowing edge count");
            localAdjacency += outNbrs;
            localTranspose += inNbrs;

            if (!G.hasNode(curr)) {
                for (uint64_t j = 0; j < outNbrs; ++j) {
                    uint64_t add;
                    decode(off, adjEnd, add);
                    if (add >= nodes || !G.hasNode(add))
                        throw std::runtime_error(
                            "Networkit binary graph contains a neighbor that is not a node");
                    readWeight(wghtOff, wghtEnd);
                    readId(indexOff, indexEnd);
                }
                for (uint64_t j = 0; j < inNbrs; ++j) {
                    uint64_t add;
                    decode(transpOff, transpEnd, add);
                    if (add >= nodes || !G.hasNode(add))
                        throw std::runtime_error(
                            "Networkit binary graph contains a neighbor that is not a node");
                    readWeight(transWghtOff, transWghtEnd);
                    readId(transIndexOff, transIndexEnd);
                }
                continue;
            }

            if (outNbrs > std::numeric_limits<uint64_t>::max() - inNbrs)
                throw std::runtime_error("Networkit binary graph has an overflowing node degree");
            if (!directed)
                G.preallocateUndirected(curr, outNbrs + inNbrs);
            else
                G.preallocateDirected(curr, outNbrs, inNbrs);

            for (uint64_t j = 0; j < outNbrs; ++j) {
                uint64_t add;
                decode(off, adjEnd, add);
                if (add >= nodes || !G.hasNode(add))
                    throw std::runtime_error(
                        "Networkit binary graph contains a neighbor that is not a node");
                const double weight = readWeight(wghtOff, wghtEnd);
                const edgeid id = readId(indexOff, indexEnd);
                if (indexed && id > omega)
                    omega = id;
                if (!directed) {
                    if (!G.addPartialEdge(unsafe, curr, add, weight, id, true))
                        WARN("Not adding edge ", curr, "-", add, " since it is already present.");
                } else if (!G.addPartialOutEdge(unsafe, curr, add, weight, id, true)) {
                    WARN("Not adding edge ", curr, "-", add, " since it is already present.");
                }
                if (curr == add)
                    selfLoops.fetch_add(1, std::memory_order_relaxed);
            }

            for (uint64_t j = 0; j < inNbrs; ++j) {
                uint64_t add;
                decode(transpOff, transpEnd, add);
                if (add >= nodes || !G.hasNode(add))
                    throw std::runtime_error(
                        "Networkit binary graph contains a neighbor that is not a node");
                const double weight = readWeight(transWghtOff, transWghtEnd);
                const edgeid id = readId(transIndexOff, transIndexEnd);
                if (indexed && id > omega)
                    omega = id;
                if (!directed) {
                    if (curr != add && G.addPartialEdge(unsafe, curr, add, weight, id, true))
                        WARN("Not adding edge ", curr, "-", add, " since it is already present.");
                } else if (!G.addPartialInEdge(unsafe, curr, add, weight, id, true)) {
                    WARN("Not adding edge ", curr, "-", add, " since it is already present.");
                }
            }
        }

        if (off != adjEnd || transpOff != transpEnd || (weighted && wghtOff != wghtEnd)
            || (weighted && transWghtOff != transWghtEnd) || (indexed && indexOff != indexEnd)
            || (indexed && transIndexOff != transIndexEnd))
            throw std::runtime_error(
                "Networkit binary graph chunk data does not match its declared range");

        parsedAdjacency[c] = localAdjacency;
        parsedTranspose[c] = localTranspose;
    };

    std::atomic<bool> parseFailed{false};
    std::exception_ptr parseError;
#pragma omp parallel for
    for (omp_index c = 0; c < static_cast<omp_index>(chunks); ++c) {
        if (parseFailed.load(std::memory_order_relaxed))
            continue;
        try {
            constructGraph(c);
        } catch (...) {
            bool expected = false;
            if (parseFailed.compare_exchange_strong(expected, true, std::memory_order_relaxed))
                parseError = std::current_exception();
        }
    }
    if (parseError)
        std::rethrow_exception(parseError);

    uint64_t decodedAdjacency = 0;
    uint64_t decodedTranspose = 0;
    for (uint64_t c = 0; c < chunks; ++c) {
        decodedAdjacency = checkedAdd(decodedAdjacency, parsedAdjacency[c], "decoded edge count");
        decodedTranspose = checkedAdd(decodedTranspose, parsedTranspose[c], "decoded edge count");
    }
    if (decodedAdjacency != adjListSize || decodedTranspose != transposeListSize)
        throw std::runtime_error(
            "Networkit binary graph edge counts do not match the decoded adjacency data");

    G.setNumberOfSelfLoops(unsafe, selfLoops);
    if (indexed)
        G.setUpperEdgeIdBound(unsafe, omega);
    return G;
}
} // namespace NetworKit
