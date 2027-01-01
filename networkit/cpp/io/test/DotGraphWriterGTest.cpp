#include <cstdint>
#include <fstream>
#include <iterator>
#include <string>

#include <gtest/gtest.h>

#include <networkit/graph/AdjListGraph.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/io/DotGraphWriter.hpp>

#include "IOTestUtils.hpp"

namespace NetworKit {
namespace {

template <class GraphT>
class DotGraphWriterGTest : public ::testing::Test {
protected:
    static std::string writeAndRead(const GraphT &G) {
        const TestUtils::TemporaryDirectory directory;
        const auto path = directory.path("graph.dot");
        GenericDotGraphWriter<GraphT> writer;
        writer.write(G, path);
        std::ifstream file(path);
        return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
    }
};

using DotGraphTypes =
    ::testing::Types<Graph, AdjListGraph<uint32_t, float>, AdjListGraph<uint8_t, double>>;
TYPED_TEST_SUITE(DotGraphWriterGTest, DotGraphTypes, /*Comma needed for variadic macro.*/);

TYPED_TEST(DotGraphWriterGTest, testUndirectedGraph) {
    using GraphT = TypeParam;
    GraphT G(3);
    G.removeNode(1);
    G.addEdge(0, 2);
    EXPECT_EQ(this->writeAndRead(G), "graph {\n2 -- 0;\n}\n");
}

TYPED_TEST(DotGraphWriterGTest, testDirectedWeightedGraph) {
    using GraphT = TypeParam;
    GraphT G(2, true, true);
    G.addEdge(0, 1, 3);
    G.addEdge(1, 1, 4);
    EXPECT_EQ(this->writeAndRead(G), "graph {\n0 -- 1;\n1 -- 1;\n}\n");
}

TYPED_TEST(DotGraphWriterGTest, testEmptyGraph) {
    using GraphT = TypeParam;
    EXPECT_EQ(this->writeAndRead(GraphT{}), "graph {\n}\n");
}

} // namespace
} // namespace NetworKit
