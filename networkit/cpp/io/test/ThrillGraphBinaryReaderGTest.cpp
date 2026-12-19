/*
 * ThrillGraphBinaryReaderGTest.cpp
 *
 * @author Rohit Singh
 */

#include <stdexcept>
#include <string>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/graph/Graph.hpp>
#include <networkit/io/ThrillGraphBinaryReader.hpp>
#include <networkit/io/ThrillGraphBinaryWriter.hpp>

#include "IOTestUtils.hpp"

namespace NetworKit {

using ::testing::StrEq;
using ::testing::ThrowsMessage;
using TestUtils::TemporaryDirectory;

class ThrillGraphBinaryReaderGTest : public testing::Test {};

TEST_F(ThrillGraphBinaryReaderGTest, testEmptyGraph) {
    // Writing an empty graph produces an empty file, which has to be read back as an
    // empty graph instead of failing on the missing first byte.
    const Graph G(0, false, false);
    const TemporaryDirectory directory;
    const std::string path = directory.path("empty.thrillbin");

    ThrillGraphBinaryWriter writer;
    writer.write(G, path);

    ThrillGraphBinaryReader reader;
    const Graph H = reader.read(path);
    EXPECT_EQ(H.numberOfNodes(), 0);
    EXPECT_EQ(H.numberOfEdges(), 0);

    // The same holds when the number of nodes is known in advance.
    ThrillGraphBinaryReader readerWithN(4);
    const Graph I = readerWithN.read(path);
    EXPECT_EQ(I.numberOfNodes(), 4);
    EXPECT_EQ(I.numberOfEdges(), 0);
}

TEST_F(ThrillGraphBinaryReaderGTest, testTruncatedInput) {
    const TemporaryDirectory directory;
    // Continuation bit without a following byte.
    const std::string path = directory.writeFile("truncated.thrillbin", "\x80");

    ThrillGraphBinaryReader reader;
    EXPECT_THAT([&]() -> void { reader.read(path); },
                ThrowsMessage<std::runtime_error>(StrEq("Unexpected end of Thrill binary input.")));
}

} // namespace NetworKit
