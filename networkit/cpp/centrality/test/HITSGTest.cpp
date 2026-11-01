#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/centrality/HITS.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace NetworKit {
namespace {

using ::testing::DoubleNear;
using ::testing::Each;
using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::IsEmpty;
using ::testing::Pointwise;
using ::testing::ThrowsMessage;

template <class GraphT>
class HITSGTest : public testing::Test {};

using GraphTypes = testing::Types<AdjListGraph<node, edgeweight>, AdjListGraph<int, float>>;
TYPED_TEST_SUITE(HITSGTest, GraphTypes, );

TYPED_TEST(HITSGTest, testDirectedToyGraph) {
    using GraphT = TypeParam;
    // Authorities are the principal eigenvector of [[2, 1], [1, 1]], hubs the one of
    // [[1, 1], [1, 2]]: both are (phi, 1) normalized, with phi being the golden ratio.
    GraphT G(4, false, true);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(1, 3);

    HITS<GraphT> hits(G);
    hits.run();

    const double large = (1. + std::sqrt(5.)) / std::sqrt(10. + 2. * std::sqrt(5.));
    const double small = 2. / std::sqrt(10. + 2. * std::sqrt(5.));

    EXPECT_THAT(hits.authorityScores(), Pointwise(DoubleNear(1e-6), {0., 0., large, small}));
    EXPECT_THAT(hits.hubScores(), Pointwise(DoubleNear(1e-6), {small, large, 0., 0.}));

    EXPECT_EQ(hits.scores(), hits.authorityScores());
    EXPECT_GT(hits.numberOfIterations(), count{1});
}

TYPED_TEST(HITSGTest, testWeightsScaleHubScores) {
    using GraphT = TypeParam;
    using EdgeWeightT = typename GraphT::EdgeWeightT;
    GraphT G(3, true, true);
    G.addEdge(0, 1, EdgeWeightT{2});
    G.addEdge(2, 1, EdgeWeightT{1});

    HITS<GraphT> hits(G);
    hits.run();

    EXPECT_THAT(hits.scores(), Pointwise(DoubleNear(1e-6), {0., 1., 0.}));
    EXPECT_THAT(hits.hubScores(),
                Pointwise(DoubleNear(1e-6), {2. / std::sqrt(5.), 0., 1. / std::sqrt(5.)}));
}

TYPED_TEST(HITSGTest, testUndirectedNonBipartiteScoresCoincide) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    // Triangle with a pendant node.
    GraphT G(4);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 0);
    G.addEdge(2, 3);

    HITS<GraphT> hits(G);
    hits.run();

    const std::vector<double> &scores = hits.scores();
    EXPECT_THAT(scores, Pointwise(DoubleNear(1e-6), hits.hubScores()));

    // The scores are an eigenvector of the adjacency matrix.
    const double eigenvalue = scores[0] + scores[1] + scores[3];
    G.forNodes([&](NodeT u) -> void {
        double neighborSum = 0.;
        G.forNeighborsOf(u, [&](NodeT v) -> void { neighborSum += scores[v]; });
        EXPECT_NEAR(neighborSum, eigenvalue * scores[u] / scores[2], 1e-5);
    });
}

TYPED_TEST(HITSGTest, testUndirectedBipartiteScoresDiffer) {
    using GraphT = TypeParam;
    // The largest eigenvalue of the squared adjacency matrix of a path is not simple, hence the
    // limit depends on the initial uniform scores and hubs differ from authorities.
    GraphT G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);

    HITS<GraphT> hits(G);
    hits.run();

    EXPECT_THAT(hits.scores(), Pointwise(DoubleNear(1e-6), {1. / std::sqrt(6.), 2. / std::sqrt(6.),
                                                            1. / std::sqrt(6.)}));
    EXPECT_THAT(hits.hubScores(), Each(DoubleNear(1. / std::sqrt(3.), 1e-6)));
}

TYPED_TEST(HITSGTest, testScoresHaveUnitNorm) {
    using GraphT = TypeParam;
    using NodeT = typename GraphT::NodeT;
    GraphT G(5, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 0);
    G.addEdge(4, 2);

    HITS<GraphT> hits(G);
    hits.run();

    double authorityNorm = 0., hubNorm = 0.;
    G.forNodes([&](NodeT u) -> void {
        authorityNorm += hits.scores()[u] * hits.scores()[u];
        hubNorm += hits.hubScores()[u] * hits.hubScores()[u];
    });
    EXPECT_NEAR(authorityNorm, 1., 1e-9);
    EXPECT_NEAR(hubNorm, 1., 1e-9);
}

TYPED_TEST(HITSGTest, testDeletedNodes) {
    using GraphT = TypeParam;
    GraphT G(4, false, true);
    G.addEdge(0, 3);
    G.addEdge(1, 3);
    G.removeNode(1);

    HITS<GraphT> hits(G);
    hits.run();

    EXPECT_THAT(hits.scores(), ElementsAre(0., 0., 0., DoubleNear(1., 1e-6)));
    EXPECT_THAT(hits.hubScores(), ElementsAre(DoubleNear(1., 1e-6), 0., 0., 0.));
}

TYPED_TEST(HITSGTest, testEmptyGraph) {
    using GraphT = TypeParam;
    GraphT G;
    HITS<GraphT> hits(G);
    hits.run();
    EXPECT_THAT(hits.scores(), IsEmpty());
    EXPECT_THAT(hits.hubScores(), IsEmpty());
    EXPECT_EQ(hits.numberOfIterations(), count{0});
}

TYPED_TEST(HITSGTest, testGraphWithoutEdges) {
    using GraphT = TypeParam;
    GraphT G(3, false, true);
    HITS<GraphT> hits(G);
    hits.run();
    EXPECT_THAT(hits.scores(), ElementsAre(0., 0., 0.));
    EXPECT_THAT(hits.hubScores(), ElementsAre(0., 0., 0.));
}

TYPED_TEST(HITSGTest, testMaxIterations) {
    using GraphT = TypeParam;
    GraphT G(4, false, true);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(1, 3);

    HITS<GraphT> hits(G, 1e-12, 2);
    hits.run();
    EXPECT_EQ(hits.numberOfIterations(), count{2});
}

TYPED_TEST(HITSGTest, testRunTwiceGivesSameScores) {
    using GraphT = TypeParam;
    GraphT G(3, false, true);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(0, 2);

    HITS<GraphT> hits(G);
    hits.run();
    const std::vector<double> authorities = hits.scores();
    const std::vector<double> hubs = hits.hubScores();
    hits.run();
    EXPECT_EQ(hits.scores(), authorities);
    EXPECT_EQ(hits.hubScores(), hubs);
}

TYPED_TEST(HITSGTest, testInvalidParameters) {
    using GraphT = TypeParam;
    GraphT G(2);
    EXPECT_THAT([&]() -> void { HITS<GraphT>(G, 0.); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("tol must be positive")));
    EXPECT_THAT([&]() -> void { HITS<GraphT>(G, std::numeric_limits<double>::quiet_NaN()); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("tol must be positive")));
    EXPECT_THAT([&]() -> void { HITS<GraphT>(G, 1e-8, 0); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("maxIterations must be positive")));
}

TYPED_TEST(HITSGTest, testScoresBeforeRunThrow) {
    using GraphT = TypeParam;
    GraphT G(2);
    HITS<GraphT> hits(G);
    EXPECT_THAT([&]() -> void { hits.hubScores(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
    EXPECT_THAT([&]() -> void { hits.numberOfIterations(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("run must be called first")));
}

} // namespace
} // namespace NetworKit
