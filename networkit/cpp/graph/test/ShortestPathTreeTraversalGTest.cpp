#include <stdexcept>
#include <tuple>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/graph/ShortestPathTree.hpp>

#include "TraversalTestHelper.hpp"

namespace NetworKit {
namespace {

using ::testing::ElementsAre;
using ::testing::FieldsAre;
using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

template <class TestT>
using GenericShortestPathTreeTraversalGTest = GenericTraversalGTest<TestT>;

TYPED_TEST_SUITE(GenericShortestPathTreeTraversalGTest, TraversalTestTypes,
                 /*Comma needed for variadic macro.*/);

TYPED_TEST(GenericShortestPathTreeTraversalGTest, testShortestPathTreeFromFollowsWeights) {
    using GraphT = typename TestFixture::GraphT;
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;

    // The lightest path from node 0 to node 3 has the most edges.
    for (const bool weighted : {true, false}) {
        GraphT G(4, weighted);
        G.addEdge(NodeT{0}, NodeT{1}, EdgeWeightT{10});
        G.addEdge(NodeT{0}, NodeT{2}, EdgeWeightT{1});
        G.addEdge(NodeT{2}, NodeT{1}, EdgeWeightT{1});
        G.addEdge(NodeT{1}, NodeT{3}, EdgeWeightT{1});
        G.addEdge(NodeT{2}, NodeT{3}, EdgeWeightT{20});

        std::vector<std::tuple<NodeT, NodeT, EdgeWeightT>> edgeSequence;
        Traversal::ShortestPathTreeFrom(G, NodeT{0}, [&](NodeT u, NodeT v, EdgeWeightT w, edgeid) {
            edgeSequence.emplace_back(u, v, w);
        });

        if (weighted) {
            EXPECT_THAT(edgeSequence, ElementsAre(FieldsAre(NodeT{0}, NodeT{2}, EdgeWeightT{1}),
                                                  FieldsAre(NodeT{2}, NodeT{1}, EdgeWeightT{1}),
                                                  FieldsAre(NodeT{1}, NodeT{3}, EdgeWeightT{1})));
        } else {
            EXPECT_THAT(edgeSequence, ElementsAre(FieldsAre(NodeT{0}, NodeT{1}, EdgeWeightT{1}),
                                                  FieldsAre(NodeT{0}, NodeT{2}, EdgeWeightT{1}),
                                                  FieldsAre(NodeT{1}, NodeT{3}, EdgeWeightT{1})));
        }
    }
}

TYPED_TEST(GenericShortestPathTreeTraversalGTest, testShortestPathTreeFromInvalidSource) {
    using NodeT = typename TestFixture::NodeT;
    using EdgeWeightT = typename TestFixture::EdgeWeightT;

    const auto handle = [](NodeT, NodeT, EdgeWeightT, edgeid) {};
    for (const auto &G : {this->weightedGraph(), this->unweightedGraph()}) {
        EXPECT_THAT(
            [&]() -> void {
                Traversal::ShortestPathTreeFrom(G, static_cast<NodeT>(G.upperNodeIdBound()),
                                                handle);
            },
            ThrowsMessage<std::runtime_error>(HasSubstr("source node not in the graph")));
    }
}

} // namespace
} // namespace NetworKit
