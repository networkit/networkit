/*
 * GenericSpanningForestGTest.cpp
 */

#include <initializer_list>

#include <gtest/gtest.h>

#include <networkit/graph/SpanningForest.hpp>

#include "SpanningTestHelper.hpp"

namespace NetworKit {
namespace {

TYPED_TEST_SUITE(GenericSpanningForestGTest, TraversalTestTypes,
                 /*Comma needed for variadic macro.*/);

TYPED_TEST(GenericSpanningForestGTest, testSpanningForest) {
    for (const auto &g : {this->unweightedGraph(), this->weightedGraph()}) {
        GenericSpanningForest<typename TestFixture::GraphT> spanningForest(g);
        spanningForest.run();
        expectSpanningForest(g, spanningForest.getForest(), 1);
    }
}

TYPED_TEST(GenericSpanningForestGTest, testSpanningForestWithRemovedNodes) {
    for (bool weighted : {false, true}) {
        const auto g = this->graphWithRemovedNodes(weighted);
        GenericSpanningForest<typename TestFixture::GraphT> spanningForest(g);
        spanningForest.run();
        expectSpanningForest(g, spanningForest.getForest(), 3);
    }
}

TYPED_TEST(GenericSpanningForestGTest, testDisconnectedSpanningForest) {
    for (bool weighted : {false, true}) {
        const auto g = this->disconnectedGraph(weighted);
        GenericSpanningForest<typename TestFixture::GraphT> spanningForest(g);
        spanningForest.run();
        expectSpanningForest(g, spanningForest.getForest(), 4);
    }
}

TYPED_TEST(GenericSpanningForestGTest, testSpanningForestWithOnlyIsolatedNodes) {
    for (bool weighted : {false, true}) {
        const auto g = this->isolatedNodesGraph(weighted);
        GenericSpanningForest<typename TestFixture::GraphT> spanningForest(g);
        spanningForest.run();
        expectSpanningForest(g, spanningForest.getForest(), 4);
    }
}

} // namespace
} // namespace NetworKit
