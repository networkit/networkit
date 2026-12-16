/*
 * ThrillGraphBinaryReaderGTest.cpp
 *
 * @author Rohit Singh
 */

#include <fstream>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include <networkit/graph/Graph.hpp>
#include <networkit/io/ThrillGraphBinaryReader.hpp>
#include <networkit/io/ThrillGraphBinaryWriter.hpp>

namespace NetworKit {

class ThrillGraphBinaryReaderGTest : public testing::Test {};

TEST_F(ThrillGraphBinaryReaderGTest, testEmptyGraph) {
    // Writing an empty graph produces an empty file, which has to be read back as an
    // empty graph instead of failing on the missing first byte.
    Graph G(0, false, false);
    std::string path = "output/test_empty.thrillbin";

    ThrillGraphBinaryWriter writer;
    writer.write(G, path);

    ThrillGraphBinaryReader reader;
    Graph H;
    EXPECT_NO_THROW(H = reader.read(path));
    EXPECT_EQ(H.numberOfNodes(), 0);
    EXPECT_EQ(H.numberOfEdges(), 0);

    // The same holds when the number of nodes is known in advance.
    ThrillGraphBinaryReader readerWithN(4);
    Graph I;
    EXPECT_NO_THROW(I = readerWithN.read(path));
    EXPECT_EQ(I.numberOfNodes(), 4);
    EXPECT_EQ(I.numberOfEdges(), 0);
}

TEST_F(ThrillGraphBinaryReaderGTest, testTruncatedInput) {
    // A file that ends in the middle of a row does not encode a graph and has to be
    // reported as such instead of surfacing an iostream failure.
    std::string path = "output/test_truncated.thrillbin";
    {
        std::ofstream out(path, std::ios::binary);
        out.put(static_cast<char>(0x80)); // continuation bit without a following byte
    }

    ThrillGraphBinaryReader reader;
    try {
        reader.read(path);
        FAIL() << "reading a truncated input should throw";
    } catch (const std::runtime_error &e) {
        // std::ios_base::failure is also a runtime_error, so check the message.
        EXPECT_STREQ("Unexpected end of Thrill binary input.", e.what());
    }
}

} // namespace NetworKit
