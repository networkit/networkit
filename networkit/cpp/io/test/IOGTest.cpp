/*
 * IOGTest.cpp
 *
 *  Created on: 12.12.2012
 *      Author: Christian Staudt (christian.staudt@kit.edu)
 */

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

#include <networkit/algebraic/CSRMatrix.hpp>
#include <networkit/algebraic/MatrixTools.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/io/BinaryEdgeListPartitionReader.hpp>
#include <networkit/io/BinaryEdgeListPartitionWriter.hpp>
#include <networkit/io/BinaryPartitionReader.hpp>
#include <networkit/io/BinaryPartitionWriter.hpp>
#include <networkit/io/CoverReader.hpp>
#include <networkit/io/CoverWriter.hpp>
#include <networkit/io/DGSReader.hpp>
#include <networkit/io/DibapGraphReader.hpp>
#include <networkit/io/EdgeListCoverReader.hpp>
#include <networkit/io/EdgeListPartitionReader.hpp>
#include <networkit/io/EdgeListReader.hpp>
#include <networkit/io/EdgeListWriter.hpp>
#include <networkit/io/GMLGraphReader.hpp>
#include <networkit/io/GMLGraphWriter.hpp>
#include <networkit/io/GraphIO.hpp>
#include <networkit/io/GraphToolBinaryReader.hpp>
#include <networkit/io/GraphToolBinaryWriter.hpp>
#include <networkit/io/KONECTGraphReader.hpp>
#include <networkit/io/LineFileReader.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/io/METISGraphWriter.hpp>
#include <networkit/io/MTXGraphReader.hpp>
#include <networkit/io/MatrixMarketReader.hpp>
#include <networkit/io/NetworkitBinaryGraph.hpp>
#include <networkit/io/NetworkitBinaryReader.hpp>
#include <networkit/io/NetworkitBinaryWriter.hpp>
#include <networkit/io/PartitionReader.hpp>
#include <networkit/io/PartitionWriter.hpp>
#include <networkit/io/RBMatrixReader.hpp>
#include <networkit/io/SNAPGraphReader.hpp>
#include <networkit/io/SNAPGraphWriter.hpp>
#include <networkit/io/ThrillGraphBinaryReader.hpp>
#include <networkit/io/ThrillGraphBinaryWriter.hpp>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/community/ClusteringGenerator.hpp>
#include <networkit/community/GraphClusteringTools.hpp>
#include <networkit/community/Modularity.hpp>
#include <networkit/community/PLP.hpp>
#include <networkit/dynamics/GraphDifference.hpp>
#include <networkit/structures/Partition.hpp>

#include <tlx/unused.hpp>

#include "IOTestUtils.hpp"

namespace NetworKit {

using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::IsEmpty;
using ::testing::ThrowsMessage;
using TestUtils::TemporaryDirectory;

class IOGTest : public testing::Test {};

namespace {

std::string writeBinaryPartitionValues(const TemporaryDirectory &directory, const char *fileName,
                                       uint8_t width, std::initializer_list<index> values) {
    const auto path = directory.path(fileName);
    std::ofstream output(path, std::ios::binary);
    output.exceptions(std::ofstream::failbit | std::ofstream::badbit);
    for (auto value : values) {
        for (uint8_t byte = 0; byte < width; ++byte) {
            output.put(static_cast<char>(static_cast<uint8_t>(value)));
            value >>= 8;
        }
    }
    output.close();
    return path;
}

nkbg::Header readBinaryHeader(const std::vector<uint8_t> &data) {
    nkbg::Header header{};
    if (data.size() < sizeof(header)) {
        ADD_FAILURE() << "binary graph buffer is shorter than its header";
        return header;
    }
    memcpy(&header, data.data(), sizeof(header));
    return header;
}

void expectReadThrows(const std::vector<uint8_t> &data, const std::string &message) {
    EXPECT_THAT([&]() -> void { NetworkitBinaryReader{}.readFromBuffer(data); },
                ThrowsMessage<std::runtime_error>(HasSubstr(message)));
}

void expectSafeBinaryTruncations(const Graph &graph, NetworkitBinaryWriter &writer) {
    const std::vector<uint8_t> data = writer.writeToBuffer(graph);
    ASSERT_FALSE(data.empty());

    const nkbg::Header header = readBinaryHeader(data);
    const size_t offsetTableBytes = (header.chunks - 1) * sizeof(uint64_t);
    const bool weighted = (header.features & nkbg::WGHT_MASK) != 0;
    const bool indexed = (header.features & nkbg::INDEX_MASK) != 0;
    const size_t inactiveTrailingTables = indexed ? 0 : weighted ? 2 : 4;
    const size_t requiredSize = data.size() - inactiveTrailingTables * offsetTableBytes;

    for (size_t length = 0; length < requiredSize; ++length) {
        SCOPED_TRACE(testing::Message()
                     << "truncated length " << length << " of required " << requiredSize);
        const std::vector<uint8_t> truncated(data.begin(), data.begin() + length);
        expectReadThrows(truncated, "Networkit binary graph");
    }
}

void overwriteUint64(std::vector<uint8_t> &data, size_t offset, uint64_t value) {
    ASSERT_LE(offset + sizeof(value), data.size());
    memcpy(data.data() + offset, &value, sizeof(value));
}

// A path on 64 nodes, so that the default writer uses several chunks.
std::vector<uint8_t> writePathGraph() {
    Graph graph(64);
    for (node u = 0; u + 1 < graph.numberOfNodes(); ++u) {
        graph.addEdge(u, u + 1);
    }
    NetworkitBinaryWriter writer;
    return writer.writeToBuffer(graph);
}

std::vector<Graph> emptyGraphs() {
    return {Graph(0), Graph(0, true, true, true)};
}

} // namespace

TEST_F(IOGTest, testEdgeListWriter) {
    ErdosRenyiGenerator graphGen(100, 0.1, true);
    Graph G = graphGen.generate();

    std::string path = "output/edgelist2.txt";
    EdgeListWriter writer(' ', 1, true);
    EXPECT_NO_THROW(writer.write(G, path));

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    file.close();
    EXPECT_TRUE(exists) << "A file should have been created : " << path;

    EdgeListReader reader(' ', 1, "#", true, true);
    Graph G2 = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), G2.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G2.numberOfEdges());
    EXPECT_EQ(G.isDirected(), G2.isDirected());
    EXPECT_EQ(G.isWeighted(), G2.isWeighted());

    // If not continuous, firstNode should be set to 0 automatically
    reader = EdgeListReader(' ', 1, "#", false, true);
    Graph G3 = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), G3.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G3.numberOfEdges());
    EXPECT_EQ(G.isDirected(), G3.isDirected());
    EXPECT_EQ(G.isWeighted(), G3.isWeighted());
    std::vector<node> nodes(G.nodeRange().begin(), G.nodeRange().end());
    index i = 0;
    G3.forNodes([&](node u) { EXPECT_EQ(u, nodes[i++]); });
}

TEST_F(IOGTest, testGraphIOEdgeList) {
    ErdosRenyiGenerator graphGen(100, 0.1);
    Graph G = graphGen.generate();

    GraphIO graphio;
    std::string path = "output/edgelist.txt";
    graphio.writeEdgeList(G, path);

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testGraphIOAdjacencyList) {
    ErdosRenyiGenerator graphGen(100, 0.1);
    Graph G = graphGen.generate();
    GraphIO graphio;
    std::string path = "output/circular.adjlist";
    graphio.writeAdjacencyList(G, path);

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testGraphIOForIsolatedNodes) {
    Graph G(20);
    GraphIO graphio;
    std::string path = "output/isolated.adjlist";
    graphio.writeAdjacencyList(G, path);

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testMETISGraphReader) {
    std::string path = "input/jazz.graph";

    METISGraphReader reader;
    Graph G = reader.read(path);
    count n = 198;
    count m = 2742;
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }

    path = "input/jazz2double.graph";
    G = reader.read(path);
    n = 5;
    m = 6;
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }

    // graph polblogs (has singletons)
    path = "input/polblogs.graph";
    G = reader.read(path);
    n = 1490;
    m = 16715;
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }

    // graph PGPgiantcompo
    path = "input/PGPgiantcompo.graph";
    G = reader.read(path);
    n = 10680;
    m = 24316;
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }
}

TEST_F(IOGTest, testMETISGraphReaderWithTinyGraphs) {
    /* These graphs are from the METIS documentation and cover different settings
        of the fmt flag in the header of a METIS graph file */
    count n = 7;
    count m = 11;
    METISGraphReader reader;

    std::string path = "input/tiny_01.graph";
    Graph G = reader.read(path);
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }

    path = "input/tiny_02.graph";
    G = reader.read(path);
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }

    path = "input/tiny_03.graph";
    G = reader.read(path);
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }

    path = "input/tiny_04.graph";
    G = reader.read(path);
    EXPECT_FALSE(G.isEmpty());
    EXPECT_EQ(n, G.numberOfNodes()) << "There are " << n << " nodes in the graph";
    EXPECT_EQ(m, G.numberOfEdges()) << "There are " << m << " edges in the graph";

    for (index v = 0; v < n; ++v) {
        EXPECT_TRUE(G.hasNode(v)) << "Node " << v << " should be there";
    }
}

TEST_F(IOGTest, testMETISGraphWriter) {
    std::string path = "output/jazz1.graph";
    Graph G = Graph(3);
    G.addEdge(0, 2);
    G.addEdge(1, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 2);

    METISGraphWriter writer;
    writer.write(G, false, path);
    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testMETISGraphWriterWithWeights) {
    std::string path = "output/jazz2.graph";
    Graph G = Graph(5);
    G.addEdge(0, 2);
    G.addEdge(0, 1);
    G.addEdge(0, 0);
    G.addEdge(1, 1);

    METISGraphWriter writer;
    writer.write(G, true, path);
    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testPartitionWriterAndReader) {
    // write clustering first
    std::string path = "output/example.clust";

    count n = 100;
    count k = 3;
    ErdosRenyiGenerator graphGen(n, 0.1);
    Graph G = graphGen.generate();

    ClusteringGenerator clusteringGen;
    Partition zeta = clusteringGen.makeRandomClustering(G, k);

    PartitionWriter writer;
    writer.write(zeta, path);

    // check if file exists
    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "clustering file should have been written to: " << path;

    PartitionReader reader;
    Partition read = reader.read(path);

    EXPECT_EQ(n, read.numberOfElements()) << "read clustering should contain n nodes";
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, read))
        << "read clustering should be proper clustering of G";
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(read, zeta, G))
        << "read clustering should be identical to created clustering";
}

TEST_F(IOGTest, testPartitionReaderRejectsMalformedClusterIds) {
    const TemporaryDirectory directory;
    PartitionReader reader;

    for (const auto *text :
         {"garbage\n", "-2\n", "+-1\n", "2x\n", "18446744073709551616\n", "\n"}) {
        const std::string path = directory.writeFile("partition.txt", text);
        EXPECT_THAT([&] { reader.read(path); },
                    ThrowsMessage<std::runtime_error>(HasSubstr("invalid cluster id")));
    }
}

TEST_F(IOGTest, testPartitionReaderValidClusterIds) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile(
        "partition.txt", "# comment\n0\n 2 \n+1\n18446744073709551615\n2\t5\n-1\n");
    PartitionReader reader;

    const Partition P = reader.read(path);
    EXPECT_THAT(P.getVector(), ElementsAre(0u, 2u, 1u, none, 2u, none));
    EXPECT_EQ(P.upperBound(), 3u);
}

TEST_F(IOGTest, debugDGSReaderOnBigFile) {
    // read example graph
    DGSReader reader;
    Graph G;
    GraphEventProxy Gproxy(G);
    reader.read("/Users/forigem/KIT/NetworKit-CommunityDetection/input/AuthorsGraph.dgs", Gproxy);
}

TEST_F(IOGTest, debugDGSReader) {
    // read example graph
    DGSReader reader;
    Graph G;
    GraphEventProxy Gproxy(G);
    reader.read("input/example2.dgs", Gproxy);

    // get input parameters
    count nodeCount = G.numberOfNodes();
    DEBUG("Number of nodes ", nodeCount);
    EXPECT_EQ(3u, nodeCount);
    count edgeCount = G.numberOfEdges();
    DEBUG("Number of edges ", edgeCount);
    EXPECT_EQ(2u, edgeCount);

    G.forNodes([&](node n) {
        DEBUG("DEGREE OF NODE: ", G.degree(n), "\n");
        tlx::unused(n);
    });
}

TEST_F(IOGTest, testEdgeListReader) {
    EdgeListReader reader('\t', 1);

    std::string path = "input/network.dat";
    DEBUG("reading file: ", path);
    Graph G = reader.read(path);
    EXPECT_EQ(10u, G.numberOfNodes());
    EXPECT_EQ(10u, G.numberOfEdges());
    EXPECT_TRUE(G.hasEdge(0, 5));
    EXPECT_TRUE(G.hasEdge(2, 9));
    EXPECT_TRUE(G.hasEdge(1, 7));

    path = "input/example.edgelist";
    DEBUG("reading file: ", path);
    EdgeListReader reader2('\t', 1);
    Graph G2 = reader2.read(path);
    EXPECT_EQ(10u, G2.numberOfEdges());
    EXPECT_TRUE(G2.hasEdge(0, 4));

    path = "input/spaceseparated.edgelist";
    DEBUG("reading file: ", path);
    EdgeListReader reader3(' ', 1);
    Graph G3 = reader3.read(path);
    EXPECT_EQ(10u, G3.numberOfEdges());
    EXPECT_TRUE(G3.hasEdge(0, 4));

    path = "input/spaceseparated_weighted.edgelist";
    DEBUG("reading file: ", path);
    Graph G32 = reader3.read(path);
    EXPECT_TRUE(G32.isWeighted());
    EXPECT_EQ(2, G32.weight(0, 1));
    EXPECT_EQ(4, G32.weight(0, 2));
    EXPECT_EQ(3, G32.weight(1, 2));

    path = "input/comments.edgelist";
    DEBUG("reading file: ", path);
    EdgeListReader reader4('\t', 1);
    Graph G4 = reader4.read(path);
    EXPECT_EQ(10u, G4.numberOfEdges());
    EXPECT_TRUE(G4.hasEdge(0, 4));

    path = "input/alphabet.edgelist";
    DEBUG("reading file: ", path);
    EdgeListReader reader5('\t', 0, "#", false, false);
    Graph G5 = reader5.read(path);
    EXPECT_EQ(5u, G5.numberOfNodes());
    EXPECT_EQ(4u, G5.numberOfEdges());
    EXPECT_TRUE(G5.hasEdge(0, 1));
    EXPECT_TRUE(G5.hasEdge(0, 2));
    EXPECT_EQ(5, G5.weight(3, 4));
    EXPECT_EQ(1, G5.weight(2, 3));
}

TEST_F(IOGTest, testEdgeListPartitionReader) {
    EdgeListPartitionReader reader(1);

    Partition zeta = reader.read("input/community.dat");
    // EXPECT_EQ(10, zeta.size());
    EXPECT_EQ(1u, zeta[0]);
    EXPECT_EQ(3u, zeta[1]);
    EXPECT_EQ(2u, zeta[2]);
    EXPECT_EQ(10u, zeta.numberOfElements());
}

TEST_F(IOGTest, testEdgeListPartitionReaderMalformedInput) {
    const std::string path = "input/tmp_malformed_community.dat";

    // Blank lines: pre-fix, split[0] was indexed on an empty token vector (UB/crash).
    {
        std::ofstream file(path);
        file << "# comment\n\n1\t2\n2\t3\n";
        file.close();

        EdgeListPartitionReader reader(1);
        Partition zeta = reader.read(path);
        EXPECT_EQ(2u, zeta.numberOfElements());
        EXPECT_EQ(2u, zeta[0]);
        EXPECT_EQ(3u, zeta[1]);
        std::filesystem::remove(path);
    }

    // Line without the cluster column: pre-fix, split[1] was indexed out of bounds.
    {
        std::ofstream file(path);
        file << "1\t2\n1\n";
        file.close();

        EdgeListPartitionReader reader(1);
        EXPECT_THAT([&]() -> void { reader.read(path); },
                    ThrowsMessage<std::runtime_error>(HasSubstr("malformed line")));
        std::filesystem::remove(path);
    }

    // Node id below firstNode: pre-fix, the unsigned index wrapped around and the
    // zeta.extend() loop ran (essentially) forever.
    {
        std::ofstream file(path);
        file << "1\t2\n0\t3\n";
        file.close();

        EdgeListPartitionReader reader(1);
        EXPECT_THAT([&]() -> void { reader.read(path); },
                    ThrowsMessage<std::runtime_error>(HasSubstr("node id below firstNode")));
        std::filesystem::remove(path);
    }
}

TEST_F(IOGTest, testEdgeListCoverReader) {
    EdgeListCoverReader reader(1);
    EdgeListReader gReader('\t', 1);

    Graph G = gReader.read("input/network_overlapping.dat");
    Cover zeta = reader.read("input/community_overlapping.dat", G);
    EXPECT_EQ(9u, zeta.upperBound());
    EXPECT_EQ(10u, zeta.numberOfElements());
    EXPECT_EQ(1u, zeta[0].count(1));
    EXPECT_EQ(3u, zeta[0].size());
    EXPECT_EQ(1u, zeta[3].size());
}

TEST_F(IOGTest, testCoverReader) {
    CoverReader reader;
    EdgeListReader gReader('\t', 1);

    Graph G = gReader.read("input/network_overlapping.dat");
    Cover zeta = reader.read("input/community_overlapping.cover", G);
    EXPECT_EQ(9u, zeta.upperBound());
    EXPECT_EQ(10u, zeta.numberOfElements());
    EXPECT_EQ(1u, zeta[0].count(1));
    EXPECT_EQ(3u, zeta[0].size());
    EXPECT_EQ(1u, zeta[3].size());
}

TEST_F(IOGTest, testMTXGraphReaderThrowsOnNonNumericNodeId) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile(
        "graph.mtx", "%%MatrixMarket matrix coordinate real general\n2 2 1\nx 2 1.0\n");
    EXPECT_THAT([&]() -> void { MTXGraphReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("expected two node ids")));
}

TEST_F(IOGTest, testMTXGraphReaderThrowsOnNodeIdZero) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile(
        "graph.mtx", "%%MatrixMarket matrix coordinate real general\n2 2 1\n0 2 1.0\n");
    EXPECT_THAT([&]() -> void { MTXGraphReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("1-based")));
}

TEST_F(IOGTest, testMTXGraphReaderThrowsOnNodeIdAboveMatrixSize) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile(
        "graph.mtx", "%%MatrixMarket matrix coordinate real general\n2 2 1\n1 3 1.0\n");
    EXPECT_THAT([&]() -> void { MTXGraphReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("out of range")));
}

TEST_F(IOGTest, testMTXGraphReaderThrowsOnMissingWeight) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile(
        "graph.mtx", "%%MatrixMarket matrix coordinate real general\n2 2 1\n1 2\n");
    EXPECT_THAT([&]() -> void { MTXGraphReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("without weight")));
}

TEST_F(IOGTest, testCoverWriter) {
    std::string outpath = "output/coverWriter_test.cover";
    CoverWriter writer;
    CoverReader reader;
    EdgeListReader gReader('\t', 1);

    Graph G = gReader.read("input/network_overlapping.dat");
    Cover zeta = reader.read("input/community_overlapping.cover", G);

    writer.write(zeta, outpath);

    Cover read = reader.read(outpath, G);
    EXPECT_EQ(9u, read.upperBound());
    EXPECT_EQ(10u, read.numberOfElements());
    EXPECT_EQ(1u, read[0].count(1));
    EXPECT_EQ(3u, read[0].size());
    EXPECT_EQ(1u, read[3].size());
}

TEST_F(IOGTest, testMETISGraphReaderForNodeExistence2) {
    METISGraphReader reader;
    Graph G = reader.read("input/jazz.graph");
    EXPECT_TRUE(G.hasNode(0));
    EXPECT_EQ(198u, G.numberOfNodes());
    EXPECT_EQ(2742u, G.numberOfEdges());
}

TEST_F(IOGTest, testMETISGraphReaderWithIsolatedNode) {
    METISGraphReader reader;
    Graph G = reader.read("input/example.graph");
    EXPECT_EQ(4u, G.numberOfNodes());
    EXPECT_EQ(2u, G.numberOfEdges());
    EXPECT_TRUE(G.hasNode(0));
    EXPECT_TRUE(G.hasNode(1));
    EXPECT_TRUE(G.hasNode(2));
    EXPECT_TRUE(G.hasNode(3));
    EXPECT_TRUE(G.hasEdge(0, 1));
    EXPECT_TRUE(G.hasEdge(0, 3));
}

TEST_F(IOGTest, debugReadingLFR) {
    std::string graphPath;
    std::string clustPath;

    std::cout << "[INPUT] LFR graph file path >" << std::endl;
    std::getline(std::cin, graphPath);

    std::cout << "[INPUT] clustering file path >" << std::endl;
    std::getline(std::cin, clustPath);

    EdgeListReader graphReader('\t', 1);
    EdgeListPartitionReader clusteringReader;

    Graph G = graphReader.read(graphPath);
    Partition truth = clusteringReader.read(clustPath);

    PLP PLP(G);
    PLP.run();
    Partition zeta = PLP.getPartition();

    Modularity mod;
    INFO("static clustering quality: ", mod.getQuality(zeta, G));
    INFO("static clustering number of clusters: ", zeta.numberOfSubsets());
    INFO("ground truth quality: ", mod.getQuality(truth, G));
    INFO("ground truth number of clusters: ", truth.numberOfSubsets());
}

TEST_F(IOGTest, debugReadingSNAP) {
    std::string graphPath;

    std::cout << "[INPUT] SNAP graph file path >" << std::endl;
    std::getline(std::cin, graphPath);

    EdgeListReader graphReader(' ', 1);

    Graph G = graphReader.read(graphPath);

    INFO("n = ", G.numberOfNodes());
    INFO("m = ", G.numberOfEdges());
}

TEST_F(IOGTest, testSNAPGraphReader) {
    SNAPGraphReader reader(true);
    Graph G = reader.read("input/wiki-Vote.txt");

    EXPECT_TRUE(G.isDirected());
    EXPECT_EQ(G.numberOfNodes(), 7115);
    EXPECT_EQ(G.numberOfEdges(), 103689);
}

TEST_F(IOGTest, testSNAPGraphReaderRejectsMalformedNodeIds) {
    const TemporaryDirectory directory;
    SNAPGraphReader reader(false, false);

    std::string path = directory.writeFile("snap.txt", "-1 0\n");
    EXPECT_THAT([&] { reader.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("invalid node id")));

    path = directory.writeFile("snap.txt", "9223372036854775808 0\n");
    EXPECT_THAT([&] { reader.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("invalid node id")));

    path = directory.writeFile("snap.txt", "garbage 0\n");
    EXPECT_THAT([&] { reader.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("looking for nodeId failed")));

    path = directory.writeFile("snap.txt", "2 0\n");
    Graph G = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), 3);
    EXPECT_EQ(G.numberOfEdges(), 1);
    EXPECT_TRUE(G.hasEdge(2, 0));

    path = directory.writeFile("snap.txt", "+2 0\n");
    G = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), 3);
    EXPECT_EQ(G.numberOfEdges(), 1);
    EXPECT_TRUE(G.hasEdge(2, 0));
}

TEST_F(IOGTest, testSNAPGraphWriter) {
    METISGraphReader reader;
    Graph G = reader.read("input/jazz.graph");

    std::string path = ""
                       "output/SNAPGraphWriter.gr";
    SNAPGraphWriter writer;
    writer.write(G, path);

    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "graph file should have been written to: " << path;
}

TEST_F(IOGTest, debugReadingMETISFile) {
    std::string graphPath;
    std::cout << "[INPUT] graph file path >" << std::endl;
    std::getline(std::cin, graphPath);

    METISGraphReader reader;
    Graph G = reader.read(graphPath);

    EXPECT_TRUE(true);
}

TEST_F(IOGTest, testGMLGraphWriterUndirected) {
    std::string path = "output/jazz2_undirected.gml";
    Graph G = Graph(5);
    G.addEdge(0, 2);
    G.addEdge(0, 1);
    G.addEdge(0, 0);
    G.addEdge(1, 1);

    GMLGraphWriter writer;
    writer.write(G, path);
    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testGMLGraphWriterDirected) {
    std::string path = "output/jazz2_directed.gml";
    Graph G = Graph(5, false, true);
    G.addEdge(0, 2);
    G.addEdge(0, 1);
    G.addEdge(0, 0);
    G.addEdge(1, 1);

    GMLGraphWriter writer;
    writer.write(G, path);
    bool exists = false;
    std::ifstream file(path);
    if (file) {
        exists = true;
    }
    EXPECT_TRUE(exists) << "A file should have been created : " << path;
}

TEST_F(IOGTest, testGMLGraphReaderUndirected) {
    std::string path = "input/jazz2_undirected.gml";
    GMLGraphReader reader;
    Graph G = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), 5u) << "number of nodes is not correct";
    EXPECT_TRUE(G.hasEdge(0, 2));
    EXPECT_TRUE(G.hasEdge(0, 1));
    EXPECT_TRUE(G.hasEdge(0, 0));
    EXPECT_TRUE(G.hasEdge(1, 1));
    EXPECT_FALSE(G.isDirected());
    EXPECT_TRUE(G.hasEdge(2, 0));
    EXPECT_TRUE(G.hasEdge(1, 0));
}

TEST_F(IOGTest, testGMLGraphReaderDirected) {
    std::string path = "input/jazz2_directed.gml";
    GMLGraphReader reader;
    Graph G = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), 5u) << "number of nodes is not correct";
    EXPECT_TRUE(G.hasEdge(0, 2));
    EXPECT_TRUE(G.hasEdge(0, 1));
    EXPECT_TRUE(G.hasEdge(0, 0));
    EXPECT_TRUE(G.hasEdge(1, 1));
    EXPECT_TRUE(G.isDirected());
    EXPECT_FALSE(G.hasEdge(2, 0));
    EXPECT_FALSE(G.hasEdge(1, 0));
}

TEST_F(IOGTest, testGMLGraphWeightedRoundTripUndirected) {
    const TemporaryDirectory directory;
    const std::string path = directory.path("weighted_undirected.gml");
    Graph G(3, true, false);
    G.addEdge(0, 1, 2.5);
    G.addEdge(1, 2, 0.1234567890123);

    GMLGraphWriter writer;
    writer.write(G, path);
    GMLGraphReader reader;
    Graph H = reader.read(path);

    EXPECT_EQ(H.numberOfNodes(), 3u);
    EXPECT_EQ(H.numberOfEdges(), 2u);
    EXPECT_FALSE(H.isDirected());
    EXPECT_TRUE(H.isWeighted()) << "weights were dropped in the GML round trip";
    EXPECT_DOUBLE_EQ(H.weight(0, 1), 2.5);
    EXPECT_DOUBLE_EQ(H.weight(1, 2), 0.1234567890123);
}

TEST_F(IOGTest, testGMLGraphWeightedRoundTripDirected) {
    const TemporaryDirectory directory;
    const std::string path = directory.path("weighted_directed.gml");
    Graph D(3, true, true);
    D.addEdge(2, 0, 7.25);

    GMLGraphWriter writer;
    writer.write(D, path);
    GMLGraphReader reader;
    Graph H = reader.read(path);

    EXPECT_EQ(H.numberOfEdges(), 1u);
    EXPECT_TRUE(H.isDirected());
    EXPECT_TRUE(H.isWeighted()) << "weights were dropped in the GML round trip";
    EXPECT_DOUBLE_EQ(H.weight(2, 0), 7.25);
    EXPECT_FALSE(H.hasEdge(0, 2));
}

TEST_F(IOGTest, testGMLGraphUnweightedRoundTrip) {
    const TemporaryDirectory directory;
    const std::string path = directory.path("unweighted.gml");
    Graph G(3);
    G.addEdge(0, 1);

    GMLGraphWriter writer;
    writer.write(G, path);
    GMLGraphReader reader;
    Graph H = reader.read(path);

    EXPECT_FALSE(H.isWeighted());
    EXPECT_EQ(H.numberOfEdges(), 1u);
    EXPECT_TRUE(H.hasEdge(0, 1));
}

TEST_F(IOGTest, testGMLGraphReaderPartialWeights) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile(
        "partial_weights.gml",
        "graph [\n  node [\n    id 0\n  ]\n  node [\n    id 1\n  ]\n  node [\n    id 2\n  ]\n"
        "  edge [\n    source 0\n    target 1\n    weight 2.5\n  ]\n"
        "  edge [\n    source 1\n    target 2\n  ]\n]\n");

    GMLGraphReader reader;
    Graph G = reader.read(path);

    EXPECT_TRUE(G.isWeighted());
    EXPECT_EQ(G.numberOfEdges(), 2u);
    EXPECT_DOUBLE_EQ(G.weight(0, 1), 2.5);
    EXPECT_DOUBLE_EQ(G.weight(1, 2), defaultEdgeWeight);
}

TEST_F(IOGTest, testGMLGraphReaderRejectsUnparsableWeight) {
    const TemporaryDirectory directory;
    for (const char *weight : {"abc", "1e400", "1.5x"}) {
        const std::string path = directory.writeFile(
            "unparsable_weight.gml", "graph [\n  node [\n    id 0\n  ]\n  node [\n    id 1\n  ]\n"
                                     "  edge [\n    source 0\n    target 1\n    weight "
                                         + std::string(weight) + "\n  ]\n]\n");
        GMLGraphReader reader;
        EXPECT_THAT([&]() -> void { reader.read(path); },
                    ThrowsMessage<std::runtime_error>(
                        HasSubstr("GML edge weight is not a number or out of range")));
    }
}

TEST_F(IOGTest, testGMLGraphReaderRejectsNonFiniteWeight) {
    const TemporaryDirectory directory;
    for (const char *weight : {"nan", "inf"}) {
        const std::string path = directory.writeFile(
            "nonfinite_weight.gml", "graph [\n  node [\n    id 0\n  ]\n  node [\n    id 1\n  ]\n"
                                    "  edge [\n    source 0\n    target 1\n    weight "
                                        + std::string(weight) + "\n  ]\n]\n");
        GMLGraphReader reader;
        EXPECT_THAT([&]() -> void { reader.read(path); },
                    ThrowsMessage<std::runtime_error>(HasSubstr("GML edge weight must be finite")));
    }
}

#ifndef NETWORKIT_WINDOWS
TEST_F(IOGTest, testDibapGraphReader) {
    DibapGraphReader reader;
    const Graph G = reader.read("input/airfoil1.gi");

    EXPECT_EQ(G.numberOfNodes(), 4253u);
    EXPECT_EQ(G.numberOfEdges(), 12289u);
    EXPECT_FALSE(G.isDirected());
    EXPECT_FALSE(G.isWeighted());
}

TEST_F(IOGTest, testDibapGraphReaderRejectsNegativeVertexCount) {
    const TemporaryDirectory directory;
    const std::string payload = std::string("GI") + std::string(4, '\xff') + std::string(4, '\0');
    const std::string path = directory.writeFile("negative_vertex_count.gi", payload);

    DibapGraphReader reader;
    EXPECT_THAT(
        [&]() -> void { reader.read(path); },
        ThrowsMessage<std::runtime_error>(HasSubstr("DibapGraphReader: invalid vertex count")));
}
#endif

TEST_F(IOGTest, testGraphToolBinaryReader) {
    std::string path = "input/power.gt";
    GraphToolBinaryReader reader;
    Graph G = reader.read(path);
    EXPECT_EQ(4941u, G.numberOfNodes());
    EXPECT_EQ(6594u, G.numberOfEdges());
    EXPECT_FALSE(G.isDirected());
}

TEST_F(IOGTest, testGraphToolBinaryWriter) {
    Graph G(10, false, false);
    G.addEdge(0, 1);
    G.addEdge(2, 1);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(5, 4);
    G.addEdge(5, 6);
    G.addEdge(7, 6);
    G.addEdge(8, 6);
    G.addEdge(7, 8);
    G.addEdge(9, 8);
    G.addEdge(9, 0);
    GraphToolBinaryReader reader;
    GraphToolBinaryWriter writer;
    std::string path = "output/test.gt";
    writer.write(G, path);
    Graph Gread = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), Gread.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gread.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gread.isDirected());
    EXPECT_EQ(G.isWeighted(), Gread.isWeighted());
}

TEST_F(IOGTest, testGraphToolBinaryWriterDifferentGraphSizes) {
    GraphToolBinaryWriter writer;
    GraphToolBinaryReader reader;
    std::string path = "output/test.gt";
    // less than 8 nodes
    Graph G0(3, false, false);
    writer.write(G0, path);
    Graph G0read = reader.read(path);
    EXPECT_EQ(G0.numberOfNodes(), G0read.numberOfNodes());
    EXPECT_EQ(G0.numberOfEdges(), G0read.numberOfEdges());
    EXPECT_EQ(G0.isDirected(), G0read.isDirected());
    EXPECT_EQ(G0.isWeighted(), G0read.isWeighted());
    // less than 2^16 nodes
    Graph G1(30000, false, false);
    writer.write(G1, path);
    Graph G1read = reader.read(path);
    EXPECT_EQ(G1.numberOfNodes(), G1read.numberOfNodes());
    EXPECT_EQ(G1.numberOfEdges(), G1read.numberOfEdges());
    EXPECT_EQ(G1.isDirected(), G1read.isDirected());
    EXPECT_EQ(G1.isWeighted(), G1read.isWeighted());
    // less than 2^32 nodes
    Graph G2(100000, false, true);
    writer.write(G2, path);
    Graph G2read = reader.read(path);
    EXPECT_EQ(G2.numberOfNodes(), G2read.numberOfNodes());
    EXPECT_EQ(G2.numberOfEdges(), G2read.numberOfEdges());
    EXPECT_EQ(G2.isDirected(), G2read.isDirected());
    EXPECT_EQ(G2.isWeighted(), G2read.isWeighted());
}

TEST_F(IOGTest, testGraphToolBinaryWriterWithDeletedNodes) {
    Graph G(10, false, false);
    G.removeNode(0);
    G.addEdge(2, 1);
    G.addEdge(2, 3);
    G.removeNode(4);
    G.addEdge(5, 6);
    G.addEdge(7, 6);
    G.addEdge(8, 6);
    G.addEdge(7, 8);
    G.removeNode(9);
    GraphToolBinaryReader reader;
    GraphToolBinaryWriter writer;
    std::string path = "output/test.gt";
    writer.write(G, path);
    Graph Gread = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), Gread.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gread.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gread.isDirected());
    EXPECT_EQ(G.isWeighted(), Gread.isWeighted());
}

TEST_F(IOGTest, testGraphToolBinaryWriterDirected) {
    Graph G(10, false, true);
    G.addEdge(0, 1);
    G.addEdge(2, 1);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(5, 4);
    G.addEdge(5, 6);
    G.addEdge(7, 6);
    G.addEdge(8, 6);
    G.addEdge(7, 8);
    G.addEdge(9, 8);
    G.addEdge(9, 0);
    GraphToolBinaryReader reader;
    GraphToolBinaryWriter writer;
    std::string path = "output/test.gt";
    writer.write(G, path);
    Graph Gread = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), Gread.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gread.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gread.isDirected());
    EXPECT_EQ(G.isWeighted(), Gread.isWeighted());
}

TEST_F(IOGTest, testGraphToolBinaryWriterWithDeletedNodesDirected) {
    Graph G(10, false, true);
    G.removeNode(0);
    G.addEdge(2, 1);
    G.addEdge(2, 3);
    G.removeNode(4);
    G.addEdge(5, 6);
    G.addEdge(7, 6);
    G.addEdge(8, 6);
    G.addEdge(7, 8);
    G.removeNode(9);
    GraphToolBinaryReader reader;
    GraphToolBinaryWriter writer;
    std::string path = "output/test.gt";
    writer.write(G, path);
    Graph Gread = reader.read(path);
    EXPECT_EQ(G.numberOfNodes(), Gread.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), Gread.numberOfEdges());
    EXPECT_EQ(G.isDirected(), Gread.isDirected());
    EXPECT_EQ(G.isWeighted(), Gread.isWeighted());
}

TEST_F(IOGTest, testThrillGraphBinaryWriterAndReader) {
    // This test graph has a large maximum degree as degrees smaller than 128
    // do not test the binary writer and reader properly.
    // So we simply use a star.
    count n = 257;
    Graph G(n, false, false);
    node center = 129;

    for (node u = 0; u < n; ++u) {
        if (u != center) {
            G.addEdge(u, center);
        }
    }

    std::string path = "output/test.thrillbin";

    ThrillGraphBinaryReader reader;
    ThrillGraphBinaryWriter writer;

    writer.write(G, path);
    Graph H = reader.read(path);

    GraphDifference diff(G, H);
    diff.run();

    EXPECT_EQ(diff.getEdits().size(), 0);
}

TEST_F(IOGTest, testBinaryPartitionWriterAndReader) {
    Partition P(5);
    P.setUpperBound((1ull << 32));
    P[0] = 0;
    P[1] = 2007;
    P[2] = none;
    P[3] = (1ull << 31 | 1ull << 28);
    P[4] = 3925932491;

    std::string path = "output/partition.bin";

    BinaryPartitionWriter writer(8);
    BinaryPartitionReader reader(8);

    writer.write(P, path);
    Partition Q(reader.read(path));

    EXPECT_EQ(P[0], Q[0]);
    EXPECT_EQ(P[1], Q[1]);
    EXPECT_EQ(P[2], Q[2]);
    EXPECT_EQ(P[3], Q[3]);
    EXPECT_EQ(P[4], Q[4]);
    EXPECT_EQ(Q.upperBound(), P[4] + 1);
}

TEST_F(IOGTest, testBinaryPartitionWriterAndReaderWidth4WithHoles) {
    // Width 4 used to truncate index::none (2^64 - 1) to 0xFFFFFFFF, and the reader
    // turned that into a regular cluster id: the elements became members of cluster
    // 4294967295 and the upper bound grew to 2^32.
    Partition P(4);
    P.setUpperBound(10);
    P.addToSubset(7, 0);
    P.addToSubset(7, 2); // elements 1 and 3 stay unassigned

    std::string path = "output/partition_width4.bin";

    BinaryPartitionWriter writer(4);
    BinaryPartitionReader reader(4);

    writer.write(P, path);
    Partition Q(reader.read(path));

    EXPECT_EQ(Q.numberOfElements(), 4u);
    EXPECT_EQ(Q[0], 7u);
    EXPECT_EQ(Q[1], none);
    EXPECT_EQ(Q[2], 7u);
    EXPECT_EQ(Q[3], none);
    EXPECT_EQ(Q.upperBound(), 8u);

    std::filesystem::remove(path);
}

TEST_F(IOGTest, testBinaryEdgeListPartitionWidth4WithHoles) {
    // Same truncation of index::none as in BinaryPartitionWriter: the reader turned
    // 0xFFFFFFFF into a regular cluster id and inflated the upper bound to 2^32.
    Partition P(4);
    P.setUpperBound(10);
    P.addToSubset(7, 0);
    P.addToSubset(7, 2); // elements 1 and 3 stay unassigned

    std::string path = "output/partition_edgelist_width4.bin";

    BinaryEdgeListPartitionWriter writer(0, 4);
    BinaryEdgeListPartitionReader reader(0, 4);

    writer.write(P, path);
    Partition Q(reader.read(path));

    EXPECT_EQ(Q.numberOfElements(), 4u);
    EXPECT_EQ(Q[0], 7u);
    EXPECT_EQ(Q[1], none);
    EXPECT_EQ(Q[2], 7u);
    EXPECT_EQ(Q[3], none);
    EXPECT_EQ(Q.upperBound(), 8u);

    std::filesystem::remove(path);
}

TEST_F(IOGTest, testBinaryEdgeListPartitionWriterAndReader) {
    Partition P(5);
    P.setUpperBound((1ull << 32));
    P[0] = 0;
    P[1] = 2007;
    P[2] = none;
    P[3] = (1ull << 31 | 1ull << 28);
    P[4] = 3925932491;

    std::string path = "output/partition.bin";

    BinaryEdgeListPartitionWriter writer(1, 8);
    BinaryEdgeListPartitionReader reader(1, 8);

    writer.write(P, path);
    Partition Q(reader.read(path));

    EXPECT_EQ(P[0], Q[0]);
    EXPECT_EQ(P[1], Q[1]);
    EXPECT_EQ(P[2], Q[2]);
    EXPECT_EQ(P[3], Q[3]);
    EXPECT_EQ(P[4], Q[4]);
    EXPECT_EQ(Q.upperBound(), P[4] + 1);
}

TEST_F(IOGTest, testBinaryEdgeListPartitionReaderThrowsOnLargestNodeIdOfWidth4) {
    const TemporaryDirectory directory;
    const auto path = writeBinaryPartitionValues(directory, "partition.bin", 4, {0xFFFFFFFF, 7});
    EXPECT_THAT([&]() -> void { BinaryEdgeListPartitionReader(0, 4).read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("read less values")));
}

TEST_F(IOGTest, testBinaryEdgeListPartitionReaderThrowsOnLargestNodeIdOfWidth8) {
    const TemporaryDirectory directory;
    const auto path = writeBinaryPartitionValues(directory, "partition.bin", 8,
                                                 {std::numeric_limits<index>::max(), 7});
    EXPECT_THAT([&]() -> void { BinaryEdgeListPartitionReader(0, 8).read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("read less values")));
}

TEST_F(IOGTest, testBinaryEdgeListPartitionReaderThrowsOnMissingNode) {
    const TemporaryDirectory directory;
    const auto path = writeBinaryPartitionValues(directory, "partition.bin", 4, {1, 7});
    EXPECT_THAT([&]() -> void { BinaryEdgeListPartitionReader(0, 4).read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("read less values")));
}

TEST_F(IOGTest, testBinaryEdgeListPartitionReaderThrowsOnRepeatedNode) {
    const TemporaryDirectory directory;
    const auto path = writeBinaryPartitionValues(directory, "partition.bin", 4, {0, 7, 0, 7});
    EXPECT_THAT([&]() -> void { BinaryEdgeListPartitionReader(0, 4).read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("read more values")));
}

TEST_F(IOGTest, testBinaryEdgeListPartitionReadsReversedNodesAcrossFiles) {
    const TemporaryDirectory directory;
    for (const auto width : std::array<uint8_t, 2>{4, 8}) {
        SCOPED_TRACE(static_cast<unsigned>(width));
        const index cluster = width == 8 ? std::numeric_limits<index>::max() - 1 : 7;
        const auto first = writeBinaryPartitionValues(directory, "first.bin", width, {3, cluster});
        const auto second =
            writeBinaryPartitionValues(directory, "second.bin", width, {2, 4, 1, 2});
        BinaryEdgeListPartitionReader reader(1, width);
        const auto partition = reader.read(std::vector<std::string>{first, second});
        EXPECT_THAT(partition.getVector(), ElementsAre(2u, 4u, cluster));
        EXPECT_EQ(partition.upperBound(), cluster + 1);
    }
}

TEST_F(IOGTest, testKONECTGraphReaderThrowsOnEmptyFile) {
    const TemporaryDirectory directory;
    const std::string path = directory.writeFile("empty.konect", "");
    EXPECT_THAT([&]() -> void { KONECTGraphReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("No graph properties line found")));
}

TEST_F(IOGTest, testKONECTGraphReader) {
    KONECTGraphReader reader;
    Graph G = reader.read("input/foodweb-baydry.konect");

    ASSERT_TRUE(G.isDirected());
    ASSERT_EQ(G.numberOfEdges(), 2137);
    ASSERT_EQ(G.numberOfNodes(), 128);
    ASSERT_EQ(G.weight(0, 1), 1.261404);
    ASSERT_EQ(G.weight(127, 48), 0.03050447);
}
TEST_F(IOGTest, testNetworkitBinaryTiny01) {
    METISGraphReader reader2;
    Graph G = reader2.read("input/tiny_01.graph");
    NetworkitBinaryWriter writer;

    writer.write(G, "output/binary_tiny01");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_tiny01");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    G.forNodes([&](node u) { G.forEdgesOf(u, [&](node v) { ASSERT_TRUE(G2.hasEdge(u, v)); }); });
}

TEST_F(IOGTest, testNetworkitBinaryEdgeIdBoundRoundTrip) {
    // Reading an indexed graph must restore its edges, edge ids, and edge id bound
    // (one past the largest edge id), for both undirected and directed graphs.
    Graph G(6, true, false);
    G.addEdge(0, 1, 1.5);
    G.addEdge(1, 2, 2.0);
    G.addEdge(2, 2, 3.0); // self-loop
    G.addEdge(3, 4, 4.0);
    G.addEdge(4, 0, 0.5);
    G.indexEdges();

    NetworkitBinaryWriter writer;
    writer.write(G, "output/binary_undirected_roundtrip");

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_undirected_roundtrip");

    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_TRUE(G2.isWeighted());
    EXPECT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    EXPECT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    EXPECT_EQ(G2.numberOfSelfLoops(), G.numberOfSelfLoops());
    EXPECT_EQ(G2.upperEdgeIdBound(), G.upperEdgeIdBound());

    G.forEdges([&](node u, node v, edgeweight w) {
        ASSERT_TRUE(G2.hasEdge(u, v));
        EXPECT_DOUBLE_EQ(w, G2.weight(u, v));
    });
    G.forNodes([&](node u) { EXPECT_EQ(G.degree(u), G2.degree(u)); });

    std::filesystem::remove("output/binary_undirected_roundtrip");

    // Directed indexed graph: the edge id bound and the ids themselves must survive.
    Graph D(5, true, true);
    D.addEdge(0, 1, 1.0);
    D.addEdge(1, 2, -2.5);
    D.addEdge(1, 3, 3.0);
    D.addEdge(3, 4, 4.0);
    D.indexEdges();

    writer.write(D, "output/binary_directed_roundtrip");
    Graph D2 = reader.read("output/binary_directed_roundtrip");

    EXPECT_TRUE(D2.isDirected());
    EXPECT_EQ(D2.numberOfEdges(), D.numberOfEdges());
    EXPECT_EQ(D2.upperEdgeIdBound(), D.upperEdgeIdBound());
    D.forEdges([&](node u, node v, edgeweight w) {
        ASSERT_TRUE(D2.hasEdge(u, v));
        EXPECT_DOUBLE_EQ(w, D2.weight(u, v));
        EXPECT_EQ(D.edgeId(u, v), D2.edgeId(u, v));
    });

    std::filesystem::remove("output/binary_directed_roundtrip");
}

TEST_F(IOGTest, testNetworkitBinaryTiny01InMemory) {
    METISGraphReader reader2;
    Graph G = reader2.read("input/tiny_01.graph");
    NetworkitBinaryWriter writer;

    std::vector<uint8_t> data = writer.writeToBuffer(G);
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.readFromBuffer(data);
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    G.forNodes([&](node u) { G.forEdgesOf(u, [&](node v) { ASSERT_TRUE(G2.hasEdge(u, v)); }); });
}

TEST_F(IOGTest, testNetworkitBinaryTiny01Indexed) {
    METISGraphReader reader2;
    Graph G = reader2.read("input/tiny_01.graph");
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);

    G.indexEdges();
    writer.write(G, "output/binary_tiny01");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_tiny01");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());

    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G2.edgeId(u, v), G.edgeId(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryKonect) {
    KONECTGraphReader reader2;
    Graph G = reader2.read("input/foodweb-baydry.konect");
    NetworkitBinaryWriter writer;

    writer.write(G, "output/binary_konect");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_konect");
    EXPECT_EQ(G2.isDirected(), true);
    EXPECT_EQ(G2.isWeighted(), true);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryKonectInMemory) {
    KONECTGraphReader reader2;
    Graph G = reader2.read("input/foodweb-baydry.konect");
    NetworkitBinaryWriter writer;

    std::vector<uint8_t> data = writer.writeToBuffer(G);
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.readFromBuffer(data);
    EXPECT_EQ(G2.isDirected(), true);
    EXPECT_EQ(G2.isWeighted(), true);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryFormatVersions) {
    const Graph expected = KONECTGraphReader{}.read("input/foodweb-baydry.konect");

    for (std::string_view path : {"input/foodweb-baydry.nkbg002", "input/foodweb-baydry.nkbg003",
                                  "input/foodweb-baydry.nkbg004"}) {
        SCOPED_TRACE(path);
        const Graph G = NetworkitBinaryReader{}.read(path);

        EXPECT_TRUE(G.isDirected());
        EXPECT_TRUE(G.isWeighted());
        ASSERT_EQ(G.numberOfNodes(), expected.numberOfNodes());
        ASSERT_EQ(G.numberOfEdges(), expected.numberOfEdges());
        expected.forEdges([&](node u, node v, edgeweight weight) -> void {
            ASSERT_TRUE(G.hasEdge(u, v));
            EXPECT_EQ(G.weight(u, v), weight);
        });
    }
}

TEST_F(IOGTest, testNetworkitBinaryVersion3DeletedNode) {
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 3);
    G.removeNode(2);

    // Turn the file into version 3, where the node flag is set for the nodes that exist.
    std::vector<uint8_t> data = NetworkitBinaryWriter{}.writeToBuffer(G);
    nkbg::Header header;
    std::memcpy(&header, data.data(), sizeof(header));
    std::memcpy(data.data(), "nkbg003", sizeof(header.magic));
    for (node u = 0; u < G.upperNodeIdBound(); ++u) {
        data[header.offsetBaseData + u] ^= nkbg::DELETED_BIT;
    }

    const Graph read = NetworkitBinaryReader{}.readFromBuffer(data);
    EXPECT_EQ(read.upperNodeIdBound(), 4);
    EXPECT_EQ(read.numberOfNodes(), 3);
    EXPECT_FALSE(read.hasNode(2));
    EXPECT_EQ(read.numberOfEdges(), 2);
    EXPECT_TRUE(read.hasEdge(0, 1));
    EXPECT_TRUE(read.hasEdge(1, 3));
}

TEST_F(IOGTest, testNetworkitBinaryKonectIndexed) {
    KONECTGraphReader reader2;
    Graph G = reader2.read("input/foodweb-baydry.konect");
    G.indexEdges();
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);
    writer.write(G, "output/binary_konect");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_konect");
    EXPECT_EQ(G2.isDirected(), true);
    EXPECT_EQ(G2.isWeighted(), true);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
            ASSERT_EQ(G.edgeId(u, v), G2.edgeId(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryJazz) {
    METISGraphReader reader2;
    Graph G = reader2.read("input/jazz.graph");

    NetworkitBinaryWriter writer;
    writer.write(G, "output/binary_jazz");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_jazz");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) { G.forEdgesOf(u, [&](node v) { ASSERT_TRUE(G2.hasEdge(u, v)); }); });
}

TEST_F(IOGTest, testNetworkitBinaryJazzIndexed) {
    METISGraphReader reader2;
    Graph G = reader2.read("input/jazz.graph");
    G.indexEdges();

    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);
    writer.write(G, "output/binary_jazz");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_jazz");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) { G.forEdgesOf(u, [&](node v) { ASSERT_TRUE(G2.hasEdge(u, v)); }); });
}

TEST_F(IOGTest, testNetworkitBinaryWiki) {
    SNAPGraphReader reader2(true);
    Graph G = reader2.read("input/wiki-Vote.txt");
    NetworkitBinaryWriter writer;

    writer.write(G, "output/binary_wiki");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_wiki");
    EXPECT_EQ(G2.isDirected(), true);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) { G.forEdgesOf(u, [&](node v) { ASSERT_TRUE(G2.hasEdge(u, v)); }); });
}

TEST_F(IOGTest, testNetworkitBinaryWikiIndexed) {
    SNAPGraphReader reader2(true);
    Graph G = reader2.read("input/wiki-Vote.txt");
    G.indexEdges();
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);

    writer.write(G, "output/binary_wiki");
    ASSERT_TRUE(!G.isEmpty());

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binary_wiki");
    EXPECT_EQ(G2.isDirected(), true);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G2.numberOfEdges(), G.numberOfEdges());
    ASSERT_EQ(G2.numberOfNodes(), G.numberOfNodes());
    G.forNodes([&](node u) { G.forEdgesOf(u, [&](node v) { ASSERT_TRUE(G2.hasEdge(u, v)); }); });
}

TEST_F(IOGTest, testNetworkitBinarySignedWeights) {

    Graph G(10, true, false);
    int64_t weight = -1;
    for (count n = 0; n < G.numberOfNodes(); n++) {
        if (n != G.numberOfNodes() - 1)
            G.addEdge(n, n + 1, weight++);
    }
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);
    writer.write(G, "output/binarySigned");

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binarySigned");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), true);
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinarySignedWeightsIndexed) {

    Graph G(10, true, false);
    G.indexEdges();
    int64_t weight = -1;
    for (count n = 0; n < G.numberOfNodes(); n++) {
        if (n != G.numberOfNodes() - 1)
            G.addEdge(n, n + 1, weight++);
    }
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);
    writer.write(G, "output/binarySigned");

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binarySigned");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), true);
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
            ASSERT_EQ(G.edgeId(u, v), G2.edgeId(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryFloatWeights) {

    Graph G(10, true, false);
    float weight = 987.654f;
    for (count n = 0; n < G.numberOfNodes(); n++) {
        if (n != G.numberOfNodes() - 1)
            G.addEdge(n, n + 1, weight++);
    }
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);
    writer.write(G, "output/binaryFloats");

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binaryFloats");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), true);
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryFloatWeightsIndexed) {

    Graph G(10, true, false);
    G.indexEdges();
    float weight = 987.654f;
    for (count n = 0; n < G.numberOfNodes(); n++) {
        if (n != G.numberOfNodes() - 1)
            G.addEdge(n, n + 1, weight++);
    }
    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::AUTO_DETECT);
    writer.write(G, "output/binaryFloats");

    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/binaryFloats");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), true);
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            ASSERT_TRUE(G2.hasEdge(u, v));
            ASSERT_EQ(G.weight(u, v), G2.weight(u, v));
        });
    });
}

TEST_F(IOGTest, testNetworkitBinaryUndirectedSelfLoops) {

    Graph G(5, false, false);
    G.addEdge(0, 0);
    G.addEdge(1, 1);
    G.addEdge(2, 2);
    G.addEdge(3, 3);
    G.addEdge(4, 4);
    NetworkitBinaryWriter writer;
    writer.write(G, "output/loops");
    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/loops");
    EXPECT_EQ(G2.isDirected(), false);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G.numberOfSelfLoops(), G2.numberOfSelfLoops());
}

TEST_F(IOGTest, testNetworkitBinaryDirectedSelfLoops) {

    Graph G(5, false, true);
    G.addEdge(0, 0);
    G.addEdge(1, 1);
    G.addEdge(2, 2);
    G.addEdge(3, 3);
    G.addEdge(4, 4);
    NetworkitBinaryWriter writer;
    writer.write(G, "output/loops");
    NetworkitBinaryReader reader;
    Graph G2 = reader.read("output/loops");
    EXPECT_EQ(G2.isDirected(), true);
    EXPECT_EQ(G2.isWeighted(), false);
    ASSERT_EQ(G.numberOfSelfLoops(), G2.numberOfSelfLoops());
}

TEST_F(IOGTest, testNetworkitBinaryRejectsTruncatedUnweightedGraph) {
    Graph graph(64);
    for (node u = 0; u < graph.numberOfNodes(); ++u) {
        graph.addEdge(u, (u + 1) % graph.numberOfNodes());
        graph.addEdge(u, (u + 9) % graph.numberOfNodes());
    }

    NetworkitBinaryWriter writer;
    expectSafeBinaryTruncations(graph, writer);
}

TEST_F(IOGTest, testNetworkitBinaryRejectsTruncatedDirectedWeightedGraph) {
    Graph graph(40, true, true);
    for (node u = 0; u < graph.numberOfNodes(); ++u) {
        graph.addEdge(u, (u + 1) % graph.numberOfNodes(), 0.25 + u);
        graph.addEdge(u, (u + 7) % graph.numberOfNodes(), 0.125 + u / 3.0);
    }

    NetworkitBinaryWriter writer(32, NetworkitBinaryWeights::DOUBLE_FORMAT);
    expectSafeBinaryTruncations(graph, writer);
}

TEST_F(IOGTest, testNetworkitBinaryRejectsTruncatedGraphWithEdgeIds) {
    Graph graph(48, false, false);
    for (node u = 0; u < graph.numberOfNodes(); ++u) {
        graph.addEdge(u, (u + 1) % graph.numberOfNodes());
        graph.addEdge(u, (u + 11) % graph.numberOfNodes());
    }
    graph.indexEdges();

    NetworkitBinaryWriter writer;
    expectSafeBinaryTruncations(graph, writer);
}

TEST_F(IOGTest, testNetworkitBinaryRejectsTruncatedGraphWithDeletedNodes) {
    Graph graph(48, false, true);
    for (node u = 0; u + 1 < graph.upperNodeIdBound(); ++u) {
        graph.addEdge(u, u + 1);
        if (u + 5 < graph.upperNodeIdBound()) {
            graph.addEdge(u, u + 5);
        }
    }
    graph.removeNode(3);
    graph.removeNode(19);
    graph.removeNode(37);

    NetworkitBinaryWriter writer;
    expectSafeBinaryTruncations(graph, writer);
}

TEST_F(IOGTest, testNetworkitBinaryAcceptsTrailingBytes) {
    Graph graph(6, true, true);
    graph.addEdge(0, 1, 1.25);
    graph.addEdge(1, 4, -2.5);
    graph.addEdge(5, 2, 3.75);
    graph.indexEdges();

    NetworkitBinaryWriter writer;
    const std::vector<uint8_t> data = writer.writeToBuffer(graph);
    std::vector<uint8_t> extended = data;
    extended.insert(extended.end(), {0x00, 0x7f, 0xff, 0x42});

    const Graph expected = NetworkitBinaryReader{}.readFromBuffer(data);
    const Graph actual = NetworkitBinaryReader{}.readFromBuffer(extended);
    EXPECT_EQ(actual.numberOfNodes(), expected.numberOfNodes());
    EXPECT_EQ(actual.numberOfEdges(), expected.numberOfEdges());
    EXPECT_EQ(actual.upperNodeIdBound(), expected.upperNodeIdBound());
    EXPECT_EQ(actual.isDirected(), expected.isDirected());
    EXPECT_EQ(actual.isWeighted(), expected.isWeighted());
    EXPECT_EQ(actual.hasEdgeIds(), expected.hasEdgeIds());
    expected.forEdges([&](node u, node v, edgeweight weight) {
        ASSERT_TRUE(actual.hasEdge(u, v));
        EXPECT_DOUBLE_EQ(actual.weight(u, v), weight);
        EXPECT_EQ(actual.edgeId(u, v), expected.edgeId(u, v));
    });
}

TEST_F(IOGTest, testNetworkitBinaryRejectsNeighborOutsideNodeRange) {
    Graph graph(3, false, true);
    graph.addEdge(0, 1);
    NetworkitBinaryWriter writer;
    std::vector<uint8_t> data = writer.writeToBuffer(graph);
    const nkbg::Header header = readBinaryHeader(data);

    size_t offset = header.offsetAdjLists + header.chunks * sizeof(uint64_t);
    uint64_t outNeighbors;
    offset += nkbg::varIntDecode(data.data() + offset, outNeighbors);
    ASSERT_EQ(outNeighbors, 1);

    uint64_t originalNeighbor;
    const size_t encodedSize = nkbg::varIntDecode(data.data() + offset, originalNeighbor);
    ASSERT_EQ(encodedSize, 1);
    ASSERT_EQ(originalNeighbor, 1);
    uint8_t encodedNode[9];
    ASSERT_EQ(nkbg::varIntEncode(header.nodes, encodedNode), encodedSize);
    memcpy(data.data() + offset, encodedNode, encodedSize);

    expectReadThrows(data, "neighbor outside the node range");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsDeletedNeighbor) {
    Graph graph(48, false, true);
    graph.addEdge(20, 21);
    graph.removeNode(19);
    NetworkitBinaryWriter writer(1);
    const std::vector<uint8_t> validData = writer.writeToBuffer(graph);
    const nkbg::Header header = readBinaryHeader(validData);

    auto expectRejected = [&](uint64_t sectionOffset, node owner, node originalNeighbor) {
        std::vector<uint8_t> data = validData;
        size_t offset = sectionOffset + header.chunks * sizeof(uint64_t);
        for (node u = 0; u <= owner; ++u) {
            uint64_t neighbors;
            offset += nkbg::varIntDecode(data.data() + offset, neighbors);
            if (u < owner) {
                ASSERT_EQ(neighbors, 0) << "node " << u;
            } else {
                ASSERT_EQ(neighbors, 1);
            }
        }

        uint64_t decodedNeighbor;
        const size_t encodedSize = nkbg::varIntDecode(data.data() + offset, decodedNeighbor);
        ASSERT_EQ(decodedNeighbor, originalNeighbor);
        uint8_t encodedNode[9];
        ASSERT_EQ(nkbg::varIntEncode(19, encodedNode), encodedSize);
        memcpy(data.data() + offset, encodedNode, encodedSize);

        expectReadThrows(data, "neighbor that is not a node");
    };

    expectRejected(header.offsetAdjLists, 20, 21);
    expectRejected(header.offsetAdjTranspose, 21, 20);
}

TEST_F(IOGTest, testNetworkitBinaryRejectsDeletedNodeWithNeighbors) {
    Graph graph(3, false, true);
    graph.addEdge(1, 2);
    graph.removeNode(0);
    NetworkitBinaryWriter writer(1);
    const std::vector<uint8_t> validData = writer.writeToBuffer(graph);
    const nkbg::Header header = readBinaryHeader(validData);

    auto expectRejected = [&](uint64_t sectionOffset) {
        std::vector<uint8_t> data = validData;
        const size_t countOffset = sectionOffset + header.chunks * sizeof(uint64_t);
        uint64_t decodedCount;
        ASSERT_EQ(nkbg::varIntDecode(data.data() + countOffset, decodedCount), 1);
        ASSERT_EQ(decodedCount, 0);
        uint8_t encodedCount[9];
        ASSERT_EQ(nkbg::varIntEncode(1, encodedCount), 1);
        data[countOffset] = encodedCount[0];

        expectReadThrows(data, "deleted node with nonzero neighbors");
    };

    expectRejected(header.offsetAdjLists);
    expectRejected(header.offsetAdjTranspose);
}

TEST_F(IOGTest, testNetworkitBinaryRejectsMismatchedEdgeCounts) {
    Graph graph(4);
    graph.addEdge(0, 1);
    graph.addEdge(2, 3);
    NetworkitBinaryWriter writer;
    std::vector<uint8_t> data = writer.writeToBuffer(graph);
    const nkbg::Header header = readBinaryHeader(data);

    const size_t transposeCountOffset =
        header.offsetAdjTranspose + (header.chunks - 1) * sizeof(uint64_t);
    uint64_t transposeCount;
    memcpy(&transposeCount, data.data() + transposeCountOffset, sizeof(transposeCount));
    overwriteUint64(data, transposeCountOffset, transposeCount + 1);

    expectReadThrows(data, "different adjacency and transpose edge counts");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsIncorrectDecodedEdgeCounts) {
    Graph graph(4);
    graph.addEdge(0, 1);
    graph.addEdge(2, 3);
    NetworkitBinaryWriter writer;
    std::vector<uint8_t> data = writer.writeToBuffer(graph);
    const nkbg::Header header = readBinaryHeader(data);

    const size_t adjacencyCountOffset =
        header.offsetAdjLists + (header.chunks - 1) * sizeof(uint64_t);
    const size_t transposeCountOffset =
        header.offsetAdjTranspose + (header.chunks - 1) * sizeof(uint64_t);
    uint64_t adjacencyCount;
    uint64_t transposeCount;
    memcpy(&adjacencyCount, data.data() + adjacencyCountOffset, sizeof(adjacencyCount));
    memcpy(&transposeCount, data.data() + transposeCountOffset, sizeof(transposeCount));
    ASSERT_EQ(adjacencyCount, transposeCount);
    overwriteUint64(data, adjacencyCountOffset, adjacencyCount + 1);
    overwriteUint64(data, transposeCountOffset, transposeCount + 1);

    expectReadThrows(data, "edge counts do not match the decoded adjacency data");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsZeroChunks) {
    std::vector<uint8_t> data = writePathGraph();
    overwriteUint64(data, offsetof(nkbg::Header, chunks), 0);
    expectReadThrows(data, "invalid number of chunks");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsMoreChunksThanNodes) {
    std::vector<uint8_t> data = writePathGraph();
    overwriteUint64(data, offsetof(nkbg::Header, chunks), readBinaryHeader(data).nodes + 1);
    expectReadThrows(data, "invalid number of chunks");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsOverflowingBaseDataOffset) {
    std::vector<uint8_t> data = writePathGraph();
    overwriteUint64(data, offsetof(nkbg::Header, offsetBaseData),
                    std::numeric_limits<uint64_t>::max() - 1);
    expectReadThrows(data, "overflowing base-data section end");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsSectionEndingBeforeItStarts) {
    std::vector<uint8_t> data = writePathGraph();
    overwriteUint64(data, offsetof(nkbg::Header, offsetAdjTranspose),
                    readBinaryHeader(data).offsetAdjLists - 1);
    expectReadThrows(data, "invalid adjacency section");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsDecreasingChunkOffsets) {
    std::vector<uint8_t> data = writePathGraph();
    const nkbg::Header header = readBinaryHeader(data);
    ASSERT_GT(header.chunks, 2);
    overwriteUint64(data, header.offsetAdjLists, 1);
    overwriteUint64(data, header.offsetAdjLists + sizeof(uint64_t), 0);
    expectReadThrows(data, "invalid adjacency chunk offsets");
}

TEST_F(IOGTest, testNetworkitBinaryRejectsMissingTransposeData) {
    std::vector<uint8_t> data = writePathGraph();
    const nkbg::Header header = readBinaryHeader(data);
    data.resize(header.offsetAdjTranspose + header.chunks * sizeof(uint64_t));
    expectReadThrows(data, "invalid transpose chunk offsets");
}

TEST_F(IOGTest, testNetworkitBinaryVarInt) {
    std::array<uint8_t, 10> buffer;

    // write defined values into buffer
    {
        uint8_t i = 0;
        for (auto &x : buffer)
            x = i++;
    }

    std::mt19937_64 gen{1};

    uint64_t checked_bits = 0;

    for (int bits = 0; bits < 64; ++bits) {
        auto min = uint64_t(1) << bits;
        auto max = 2 * min - 1;

        // special cases
        if (bits == 0) {
            min = 0;
            max = 0;
        } else if (bits == 64) {
            max = std::numeric_limits<uint64_t>::max();
        }

        std::uniform_int_distribution<uint64_t> distr{min, max};

        const auto nSamples = std::min<size_t>(10 * max + 2, 1000);

        for (size_t i = 0; i < nSamples; ++i) {
            // first two iterations test min/max values, all other random values
            const auto orig = [&] {
                if (i == 0)
                    return min;
                if (i == 1)
                    return max;
                return distr(gen);
            }();

            uint64_t valueRead;
            const auto bytesWritten = nkbg::varIntEncode(orig, buffer.data());
            const auto bytesRead = nkbg::varIntDecode(buffer.data(), valueRead);

            ASSERT_EQ(bytesWritten, bytesRead) << "bits=" << bits << ", i=" << i;
            ASSERT_EQ(valueRead, orig) << "bits=" << bits << ", i=" << i;
            ASSERT_GT(buffer[bytesWritten - 1], 0) << "bits=" << bits << ", i=" << i;

            for (size_t j = bytesWritten; j < buffer.size(); ++j)
                ASSERT_EQ(buffer[j], j);

            checked_bits |= orig;
        }
    }

    // make sure we touched each bit at least once
    ASSERT_EQ(checked_bits, std::numeric_limits<uint64_t>::max());
}

TEST_F(IOGTest, testNetworkitBinaryZigzag) {
    std::mt19937_64 gen(1);
    std::uniform_int_distribution<uint64_t> distr(0,
                                                  (std::numeric_limits<uint64_t>::max() >> 1) - 1);

    for (int i = 0; i < 10000; ++i) {
        auto check = [](int64_t value) {
            const auto encoded = nkbg::zigzagEncode(value);
            const auto decoded = nkbg::zigzagDecode(encoded);

            ASSERT_EQ(value, decoded);
            ASSERT_LE(encoded, 2u * static_cast<uint64_t>(std::abs(value)));
        };

        const auto x = distr(gen);
        check(x);
        check(-1 * x);
    }
}

TEST_F(IOGTest, testNetworkitWriterNonContinuousNodesIds) {
    Graph G(20, true);
    G.removeNode(10);
    std::string path = "output/test.gt";
    NetworkitBinaryWriter{}.write(G, path);
    Graph GRead = NetworkitBinaryReader{}.read(path);
    EXPECT_EQ(G.numberOfNodes(), GRead.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), GRead.numberOfEdges());
    EXPECT_EQ(G.isDirected(), GRead.isDirected());
    EXPECT_EQ(G.isWeighted(), GRead.isWeighted());
    G.forNodes([&](node u) {
        G.forEdgesOf(u, [&](node v) {
            EXPECT_TRUE(GRead.hasEdge(u, v));
            EXPECT_DOUBLE_EQ(G.weight(u, v), GRead.weight(u, v));
        });
    });
}

TEST_F(IOGTest, testLineFileReaderEof) {
    const TemporaryDirectory directory;
    EXPECT_THAT(LineFileReader{}.read(directory.path("missing.txt")), IsEmpty());
    EXPECT_THAT(LineFileReader{}.read(directory.writeFile("empty.txt", "")), IsEmpty());

    const auto lines = LineFileReader{}.read(directory.writeFile("lines.txt", "first\n\nthird\n"));
    EXPECT_THAT(lines, ElementsAre("first", "", "third"));
}

TEST_F(IOGTest, testRBMatrixReader) {
    RBMatrixReader reader;
    auto csrRB = reader.read("input/tiny_05.rb");
    auto csrMM = MatrixMarketReader{}.read("input/tiny_05.matrixmarket");
    EXPECT_EQ(csrRB, csrMM);
}

TEST_F(IOGTest, testRBMatrixReaderRejectsShortFormatToken) {
    const TemporaryDirectory directory;
    const std::string path = directory.path("matrix.rb");
    {
        std::ofstream file(path);
        file << "metadata\n"
             << "5 1 1 3 0\n"
             << "r 5 5 11\n"
             << "(3I6) (11I3) (5E15.8)\n"
             << "1 4 6 8 10 12\n"
             << "1 3 5 1 4 2 5 1 4 2 5\n"
             << "1.0 2.0 3.0 -4.0 5.0\n"
             << "-6.0 -7.0 -8.0 -9.0 10.0\n"
             << "11.0\n";
    }
    EXPECT_THAT([&] { RBMatrixReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("three characters")));
}

TEST_F(IOGTest, testRBMatrixReaderRejectsMissingHeaderCounts) {
    const TemporaryDirectory directory;
    const std::string path = directory.path("matrix.rb");
    {
        std::ofstream file(path);
        file << "metadata\n"
             << "5 1 1 3 0\n"
             << "RUA\n"
             << "(3I6) (11I3) (5E15.8)\n"
             << "1 4 6 8 10 12\n"
             << "1 3 5 1 4 2 5 1 4 2 5\n"
             << "1.0 2.0 3.0 -4.0 5.0\n"
             << "-6.0 -7.0 -8.0 -9.0 10.0\n"
             << "11.0\n";
    }
    EXPECT_THAT([&] { RBMatrixReader{}.read(path); },
                ThrowsMessage<std::runtime_error>(HasSubstr("matrix dimensions")));
}

TEST_F(IOGTest, testRBGraphReader) {
    RBGraphReader reader;
    auto graphRB = reader.read("input/tiny_05.rb");
    auto graphMM = MTXGraphReader{}.read("input/tiny_05.matrixmarket");

    EXPECT_EQ(graphRB.numberOfNodes(), graphMM.numberOfNodes());
    EXPECT_EQ(graphRB.numberOfEdges(), graphMM.numberOfEdges());
    EXPECT_EQ(graphRB.numberOfSelfLoops(), graphMM.numberOfSelfLoops());
    EXPECT_EQ(graphRB.isWeighted(), graphMM.isWeighted());
    EXPECT_EQ(graphRB.isDirected(), graphMM.isDirected());

    graphRB.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(graphMM.hasEdge(u, v));
        EXPECT_EQ(graphMM.weight(u, v), w);
    });

    graphMM.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(graphRB.hasEdge(u, v));
        EXPECT_EQ(graphRB.weight(u, v), w);
    });
}

TEST_F(IOGTest, testMatrixMarketReaderUnweightedUndirected) {
    CSRMatrix csr = MatrixMarketReader{}.read("input/chesapeake.mtx");
    EXPECT_EQ(csr.numberOfRows(), 39);
    EXPECT_EQ(csr.nnz(), 170 * 2); // double due to being undirected
    EXPECT_EQ(csr(7, 0), 1.0);
    EXPECT_EQ(csr(21, 1), 1.0);
    EXPECT_EQ(csr(5, 4), 1.0);
    EXPECT_EQ(csr(10, 6), 1.0);
    EXPECT_EQ(csr(35, 10), 1.0);
    EXPECT_EQ(csr(26, 13), 1.0);
    csr.forNonZeroElementsInRowOrder(
        [&](index i, index j, double) { EXPECT_EQ(csr(i, j), csr(j, i)); });

    // check that the MTXGraphReader is equivalent
    Graph G = MTXGraphReader{}.read("input/chesapeake.mtx");
    Graph G_from_csr = MatrixTools::matrixToGraph(csr);
    EXPECT_EQ(G.numberOfNodes(), G_from_csr.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G_from_csr.numberOfEdges());
    G.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(G_from_csr.hasEdge(u, v));
        EXPECT_EQ(G_from_csr.weight(u, v), w);
    });
}

TEST_F(IOGTest, testMatrixMarketReaderUnweightedDirected) {
    CSRMatrix csr = MatrixMarketReader{}.read("input/GD01_b.mtx");
    EXPECT_EQ(csr.numberOfRows(), 18);
    EXPECT_EQ(csr.nnz(), 37);
    EXPECT_EQ(csr(7, 1), 1.0);
    EXPECT_EQ(csr(2, 3), 1.0);
    EXPECT_EQ(csr(15, 3), 1.0);
    EXPECT_EQ(csr(3, 9), 1.0);
    EXPECT_EQ(csr(11, 12), 1.0);
    EXPECT_EQ(csr(17, 13), 1.0);

    // check that the MTXGraphReader is equivalent
    Graph G = MTXGraphReader{}.read("input/GD01_b.mtx");
    Graph G_from_csr = MatrixTools::matrixToGraph(csr);
    EXPECT_EQ(G.numberOfNodes(), G_from_csr.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G_from_csr.numberOfEdges());
    G.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(G_from_csr.hasEdge(u, v));
        EXPECT_EQ(G_from_csr.weight(u, v), w);
    });
}

TEST_F(IOGTest, testMatrixMarketReaderWeightedUndirected) {
    CSRMatrix csr = MatrixMarketReader{}.read("input/LFAT5.mtx");
    EXPECT_EQ(csr.numberOfRows(), 14);
    // double due to being undirected but we don't double count self loops
    EXPECT_EQ(csr.nnz(), 30 * 2 - 14);
    EXPECT_EQ(csr(5, 1), -6.2832e6);
    EXPECT_EQ(csr(3, 3), 15080.447999999997);
    EXPECT_EQ(csr(8, 3), 94.2528);
    EXPECT_EQ(csr(5, 5), 1.25664e7);
    EXPECT_EQ(csr(11, 8), -94.2528);
    EXPECT_EQ(csr(13, 11), 94.2528);
    csr.forNonZeroElementsInRowOrder(
        [&](index i, index j, double) { EXPECT_EQ(csr(i, j), csr(j, i)); });

    // check that the MTXGraphReader is equivalent
    Graph G = MTXGraphReader{}.read("input/LFAT5.mtx");
    Graph G_from_csr = MatrixTools::matrixToGraph(csr);
    EXPECT_EQ(G.numberOfNodes(), G_from_csr.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G_from_csr.numberOfEdges());
    G.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(G_from_csr.hasEdge(u, v));
        EXPECT_EQ(G_from_csr.weight(u, v), w);
    });
}

TEST_F(IOGTest, testMatrixMarketReaderWeightedDirected) {
    CSRMatrix csr = MatrixMarketReader{}.read("input/Hamrle1.mtx");
    EXPECT_EQ(csr.numberOfRows(), 32);
    EXPECT_EQ(csr.nnz(), 98);
    EXPECT_EQ(csr(0, 0), 0.8499999999999999);
    EXPECT_EQ(csr(2, 2), 1.0);
    EXPECT_EQ(csr(3, 4), 0.2213493690543944);
    EXPECT_EQ(csr(5, 9), -0.2039265503510711);
    EXPECT_EQ(csr(9, 16), 0.2213493690543944);
    EXPECT_EQ(csr(11, 23), 0.04492168652740657);

    // check that the MTXGraphReader is equivalent
    Graph G = MTXGraphReader{}.read("input/Hamrle1.mtx");
    Graph G_from_csr = MatrixTools::matrixToGraph(csr);
    EXPECT_EQ(G.numberOfNodes(), G_from_csr.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G_from_csr.numberOfEdges());
    G.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(G_from_csr.hasEdge(u, v));
        EXPECT_EQ(G_from_csr.weight(u, v), w);
    });
}

TEST_F(IOGTest, testMatrixMarketReaderIntegerWeights) {
    CSRMatrix csr = MatrixMarketReader{}.read("input/Ragusa16.mtx");
    EXPECT_EQ(csr.numberOfRows(), 24);
    EXPECT_EQ(csr.nnz(), 81);
    EXPECT_EQ(csr(0, 4), 1.0);
    EXPECT_EQ(csr(23, 4), 3.0);
    EXPECT_EQ(csr(10, 6), 1.0);
    EXPECT_EQ(csr(23, 9), 2.0);
    EXPECT_EQ(csr(4, 10), 4.0);
    EXPECT_EQ(csr(21, 21), 6.0);

    // check that the MTXGraphReader is equivalent
    Graph G = MTXGraphReader{}.read("input/Ragusa16.mtx");
    Graph G_from_csr = MatrixTools::matrixToGraph(csr);
    EXPECT_EQ(G.numberOfNodes(), G_from_csr.numberOfNodes());
    EXPECT_EQ(G.numberOfEdges(), G_from_csr.numberOfEdges());
    G.forEdges([&](node u, node v, edgeweight w) {
        EXPECT_TRUE(G_from_csr.hasEdge(u, v));
        EXPECT_EQ(G_from_csr.weight(u, v), w);
    });
}

MATCHER_P(GraphFeaturesEqual, expected, "Graph matches expected features") {
    return arg.numberOfNodes() == expected.numberOfNodes()
           && arg.numberOfEdges() == expected.numberOfEdges()
           && arg.isWeighted() == expected.isWeighted() && arg.isDirected() == expected.isDirected()
           && arg.hasEdgeIds() == expected.hasEdgeIds();
}

TEST_F(IOGTest, testNetworkitBinaryRejectsTruncatedEmptyGraph) {
    for (const Graph &graph : emptyGraphs()) {
        NetworkitBinaryWriter writer;
        const std::vector<uint8_t> data = writer.writeToBuffer(graph);
        ASSERT_EQ(data.size(), sizeof(nkbg::Header) + sizeof(uint64_t));
        for (size_t length = 0; length < data.size(); ++length) {
            SCOPED_TRACE(testing::Message()
                         << "truncated length " << length << " of " << data.size());
            const std::vector<uint8_t> truncated(data.begin(), data.begin() + length);
            expectReadThrows(truncated, "Networkit binary graph");
        }
        EXPECT_THAT(NetworkitBinaryReader{}.readFromBuffer(data), GraphFeaturesEqual(graph));
    }
}

TEST_F(IOGTest, testNetworkitBinaryRejectsCorruptedEmptyGraph) {
    for (const Graph &graph : emptyGraphs()) {
        NetworkitBinaryWriter writer;
        std::vector<uint8_t> data = writer.writeToBuffer(graph);
        data.back() = 1;
        expectReadThrows(data, "invalid empty-graph representation");
    }
}

TEST_F(IOGTest, testNetworkitBinaryAcceptsEmptyGraphWithTrailingBytes) {
    for (const Graph &graph : emptyGraphs()) {
        NetworkitBinaryWriter writer;
        std::vector<uint8_t> data = writer.writeToBuffer(graph);
        data.push_back(0);
        EXPECT_THAT(NetworkitBinaryReader{}.readFromBuffer(data), GraphFeaturesEqual(graph));
    }
}

TEST_F(IOGTest, testNetworkitBinaryWriteReadEmptyGraph) {
    Graph graph(0, false, true);
    const std::filesystem::path path = "output/empty_graph.nkb";
    NetworkitBinaryWriter{}.write(graph, path.string());

    const Graph graph_read = NetworkitBinaryReader{}.read(path.string());
    EXPECT_THAT(graph_read, GraphFeaturesEqual(graph));
}

TEST_F(IOGTest, testNetworkitBinaryWriteReadEmptyGraphWithIndexes) {
    Graph graph(0, true, false, true);
    const std::filesystem::path path = "output/empty_graph.nkb";
    NetworkitBinaryWriter{}.write(graph, path.string());

    const Graph graph_read = NetworkitBinaryReader{}.read(path.string());
    EXPECT_THAT(graph_read, GraphFeaturesEqual(graph));
}

TEST_F(IOGTest, testWriteReadNonContinuousUndirectedWeighted) {
    Graph graph(8, true, false);

    graph.removeNode(1);
    graph.removeNode(4);
    graph.removeNode(6);

    graph.addEdge(0, 2, 2.0);
    graph.addEdge(0, 3, 1.5);
    graph.addEdge(2, 3, 3.25);
    graph.addEdge(2, 5, 0.75);
    graph.addEdge(3, 7, 4.0);
    graph.addEdge(5, 7, 2.5);

    // Edge that skips removed IDs
    graph.addEdge(0, 7, 9.0);

    std::string path = "output/writereadnoncont_weighted_undirected.nkb";

    NetworkitBinaryWriter writer;
    writer.write(graph, path);

    NetworkitBinaryReader reader;
    Graph readGraph = reader.read(path);

    EXPECT_EQ(readGraph.numberOfNodes(), graph.numberOfNodes());
    EXPECT_EQ(readGraph.upperNodeIdBound(), graph.upperNodeIdBound());
    EXPECT_EQ(readGraph.isDirected(), graph.isDirected());
    EXPECT_EQ(readGraph.isWeighted(), graph.isWeighted());
    EXPECT_EQ(readGraph.numberOfEdges(), graph.numberOfEdges());

    for (node u = 0; u < graph.upperNodeIdBound(); ++u) {
        EXPECT_EQ(readGraph.hasNode(u), graph.hasNode(u)) << "u=" << u;
    }

    for (node u = 0; u < graph.upperNodeIdBound(); ++u) {
        if (!graph.hasNode(u))
            continue;

        EXPECT_EQ(readGraph.degree(u), graph.degree(u)) << "deg u=" << u;

        std::vector<node> nbrG, nbrR;
        graph.forNeighborsOf(u, [&](node v) { nbrG.push_back(v); });
        readGraph.forNeighborsOf(u, [&](node v) { nbrR.push_back(v); });

        std::ranges::sort(nbrG);
        std::ranges::sort(nbrR);
        EXPECT_EQ(nbrR, nbrG) << "neighbors u=" << u;
    }

    // Adjacency equality per node
    for (node u = 0; u < graph.upperNodeIdBound(); ++u) {
        std::vector<node> nbrG, nbrR;

        graph.forNeighborsOf(u, [&](node v) { nbrG.push_back(v); });
        readGraph.forNeighborsOf(u, [&](node v) { nbrR.push_back(v); });

        std::ranges::sort(nbrG);
        std::ranges::sort(nbrR);

        EXPECT_EQ(nbrR, nbrG) << "neighbors u=" << u;
    }

    const std::vector<WeightedEdge> edges = {
        {0, 2, 2.0}, {0, 3, 1.5}, {2, 3, 3.25}, {2, 5, 0.75}, {3, 7, 4.0}, {5, 7, 2.5}, {0, 7, 9.0},
    };

    for (const auto &e : edges) {
        EXPECT_TRUE(readGraph.hasEdge(e.u, e.v)) << "edge " << e.u << "-" << e.v;
        EXPECT_TRUE(readGraph.hasEdge(e.v, e.u)) << "edge " << e.v << "-" << e.u;

        EXPECT_DOUBLE_EQ(readGraph.weight(e.u, e.v), e.weight) << "w(" << e.u << "," << e.v << ")";
        EXPECT_DOUBLE_EQ(readGraph.weight(e.v, e.u), e.weight) << "w(" << e.v << "," << e.u << ")";
    }

    // Sanity check: removed nodes have no incident edges
    for (node u : {1u, 4u, 6u}) {
        EXPECT_FALSE(readGraph.hasNode(u));
    }
}

TEST_F(IOGTest, testWriteReadNonContinuousDirectedEdgesIndexed) {
    Graph graph(10, false, true);

    graph.removeNode(1);
    graph.removeNode(4);
    graph.removeNode(8);

    graph.addEdge(0, 2);
    graph.addEdge(2, 0);
    graph.addEdge(0, 3);
    graph.addEdge(3, 5);
    graph.addEdge(5, 7);
    graph.addEdge(7, 9);
    graph.addEdge(9, 2);
    graph.addEdge(6, 7);
    graph.addEdge(6, 9);
    graph.addEdge(2, 7);
    graph.addEdge(9, 0);

    graph.indexEdges();

    std::string path = "output/writereadnoncont_directed_edgeids.nkb";

    NetworkitBinaryWriter writer;
    writer.write(graph, path);

    NetworkitBinaryReader reader;
    Graph readGraph = reader.read(path);

    EXPECT_EQ(readGraph.numberOfNodes(), graph.numberOfNodes());
    EXPECT_EQ(readGraph.upperNodeIdBound(), graph.upperNodeIdBound());
    EXPECT_EQ(readGraph.isDirected(), graph.isDirected());
    EXPECT_EQ(readGraph.isWeighted(), graph.isWeighted());
    EXPECT_EQ(readGraph.numberOfEdges(), graph.numberOfEdges());

    for (node u = 0; u < graph.upperNodeIdBound(); ++u) {
        EXPECT_EQ(readGraph.hasNode(u), graph.hasNode(u)) << "u=" << u;
    }

    // Adjacency equality (strong)
    for (node u = 0; u < graph.upperNodeIdBound(); ++u) {
        std::vector<node> nbrG, nbrR;
        graph.forNeighborsOf(u, [&](node v) { nbrG.push_back(v); });
        readGraph.forNeighborsOf(u, [&](node v) { nbrR.push_back(v); });

        std::ranges::sort(nbrG);
        std::ranges::sort(nbrR);
        EXPECT_EQ(nbrR, nbrG) << "neighbors u=" << u;
    }

    // Edge ID checks
    EXPECT_TRUE(graph.hasEdgeIds());
    EXPECT_TRUE(readGraph.hasEdgeIds());

    graph.forEdges([&](node u, node v) {
        const auto idG = graph.edgeId(u, v);
        const auto idR = readGraph.edgeId(u, v);
        EXPECT_EQ(idR, idG) << "edgeId(" << u << "->" << v << ")";
    });

    for (edgeid id = 0; id < graph.numberOfEdges(); ++id) {
        auto [u, v] = readGraph.edgeById(id);

        EXPECT_TRUE(readGraph.hasEdge(u, v)) << "edgeById(" << id << ") gives non-edge";
        EXPECT_EQ(readGraph.edgeId(u, v), id) << "edgeId(edgeById(" << id << "))";
    }
}

TEST_F(IOGTest, testSNAPGraphWriterCompactsNodeIds) {
    Graph G(4);
    G.addEdge(1, 3);
    G.removeNode(0);
    G.removeNode(2);
    const TestUtils::TemporaryDirectory directory;
    const std::string path = directory.path("deleted_nodes.snap");
    SNAPGraphWriter{}.write(G, path);
    std::ifstream file(path);
    const std::string contents{std::istreambuf_iterator<char>(file), {}};
    EXPECT_EQ(contents, "p 2 1 u u 0\n1 0\n");
}

} /* namespace NetworKit */
