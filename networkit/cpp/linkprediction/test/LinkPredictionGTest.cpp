/*
 * LinkPredictionGTest.cpp
 *
 *  Created on: 07.12.2014
 *      Author: Kolja Esders (kolja.esders@student.kit.edu)
 */

#include <stdexcept>
#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <utility>
#include <vector>

#include <networkit/graph/Graph.hpp>

#include <networkit/io/METISGraphReader.hpp>
#include <networkit/linkprediction/AdamicAdarIndex.hpp>
#include <networkit/linkprediction/AdjustedRandIndex.hpp>
#include <networkit/linkprediction/CommonNeighborsIndex.hpp>
#include <networkit/linkprediction/JaccardIndex.hpp>
#include <networkit/linkprediction/KatzIndex.hpp>
#include <networkit/linkprediction/LinkPredictor.hpp>
#include <networkit/linkprediction/LinkThresholder.hpp>
#include <networkit/linkprediction/MissingLinksFinder.hpp>
#include <networkit/linkprediction/NeighborsMeasureIndex.hpp>
#include <networkit/linkprediction/PrecisionRecallMetric.hpp>
#include <networkit/linkprediction/PredictionsSorter.hpp>
#include <networkit/linkprediction/ROCMetric.hpp>
#include <networkit/linkprediction/RandomLinkSampler.hpp>
#include <networkit/linkprediction/ResourceAllocationIndex.hpp>
#include <networkit/linkprediction/SameCommunityIndex.hpp>
#include <networkit/linkprediction/TotalNeighborsIndex.hpp>
#include <networkit/linkprediction/UDegreeIndex.hpp>
#include <networkit/linkprediction/VDegreeIndex.hpp>

namespace NetworKit {

using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class LinkPredictionGTest : public testing::Test {
public:
    void SetUp() override;

protected:
    Graph G{7};
    Graph trainingGraph;

    std::vector<std::pair<node, node>> missingLinks;
    std::vector<LinkPredictor::prediction> predictions;
};

void LinkPredictionGTest::SetUp() {
    G.addEdge(0, 1);
    G.addEdge(0, 3);
    G.addEdge(1, 2);
    G.addEdge(1, 4);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(2, 5);
    G.addEdge(3, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);
    trainingGraph = G;
    trainingGraph.removeEdge(0, 1);
    trainingGraph.removeEdge(2, 4);
    trainingGraph.removeEdge(3, 5);
    missingLinks = MissingLinksFinder(trainingGraph).findAtDistance(2);
    CommonNeighborsIndex cn(trainingGraph);
    predictions = cn.runOn(missingLinks);
    PredictionsSorter::sortByScore(predictions);
}

TEST_F(LinkPredictionGTest, testCommonNeighborsIndexRunOn) {
    EXPECT_EQ(6, predictions.size());
    EXPECT_EQ(2, predictions[0].first.first);
    EXPECT_EQ(4, predictions[0].first.second);
    EXPECT_EQ(3, predictions[0].second);
    EXPECT_EQ(1, predictions[1].first.first);
    EXPECT_EQ(3, predictions[1].first.second);
    EXPECT_EQ(2, predictions[1].second);
    EXPECT_EQ(1, predictions[2].first.first);
    EXPECT_EQ(5, predictions[2].first.second);
    EXPECT_EQ(2, predictions[2].second);
    EXPECT_EQ(3, predictions[3].first.first);
    EXPECT_EQ(5, predictions[3].first.second);
    EXPECT_EQ(2, predictions[3].second);
    EXPECT_EQ(0, predictions[4].first.first);
    EXPECT_EQ(2, predictions[4].first.second);
    EXPECT_EQ(1, predictions[4].second);
    EXPECT_EQ(0, predictions[5].first.first);
    EXPECT_EQ(4, predictions[5].first.second);
    EXPECT_EQ(1, predictions[5].second);
}

TEST_F(LinkPredictionGTest, testMissingLinksFinderDistanceTwo) {
    EXPECT_EQ(6, missingLinks.size());
    EXPECT_EQ(0, missingLinks[0].first);
    EXPECT_EQ(2, missingLinks[0].second);
    EXPECT_EQ(0, missingLinks[1].first);
    EXPECT_EQ(4, missingLinks[1].second);
    EXPECT_EQ(1, missingLinks[2].first);
    EXPECT_EQ(3, missingLinks[2].second);
    EXPECT_EQ(1, missingLinks[3].first);
    EXPECT_EQ(5, missingLinks[3].second);
    EXPECT_EQ(2, missingLinks[4].first);
    EXPECT_EQ(4, missingLinks[4].second);
    EXPECT_EQ(3, missingLinks[5].first);
    EXPECT_EQ(5, missingLinks[5].second);
}

TEST_F(LinkPredictionGTest, testMissingLinksFinderDistanceThree) {
    std::vector<std::pair<node, node>> hopThreeMissingLinks =
        MissingLinksFinder(trainingGraph).findAtDistance(3);
    EXPECT_EQ(2, hopThreeMissingLinks.size());
    EXPECT_EQ(0, hopThreeMissingLinks[0].first);
    EXPECT_EQ(1, hopThreeMissingLinks[0].second);
    EXPECT_EQ(0, hopThreeMissingLinks[1].first);
    EXPECT_EQ(5, hopThreeMissingLinks[1].second);
}

TEST_F(LinkPredictionGTest, testLinkThresholderByScore) {
    std::vector<std::pair<node, node>> selectedLinks;
    selectedLinks = LinkThresholder::byScore(predictions, 2);
    EXPECT_EQ(4, selectedLinks.size());
    EXPECT_EQ(1, selectedLinks[0].first);
    EXPECT_EQ(3, selectedLinks[0].second);
    EXPECT_EQ(1, selectedLinks[1].first);
    EXPECT_EQ(5, selectedLinks[1].second);
    EXPECT_EQ(2, selectedLinks[2].first);
    EXPECT_EQ(4, selectedLinks[2].second);
    EXPECT_EQ(3, selectedLinks[3].first);
    EXPECT_EQ(5, selectedLinks[3].second);
}

TEST_F(LinkPredictionGTest, testLinkThresholderByCount) {
    std::vector<std::pair<node, node>> selectedLinks;
    selectedLinks = LinkThresholder::byCount(predictions, 5);
    EXPECT_EQ(5, selectedLinks.size());
    EXPECT_EQ(0, selectedLinks[0].first);
    EXPECT_EQ(2, selectedLinks[0].second);
    EXPECT_EQ(1, selectedLinks[1].first);
    EXPECT_EQ(3, selectedLinks[1].second);
    EXPECT_EQ(1, selectedLinks[2].first);
    EXPECT_EQ(5, selectedLinks[2].second);
    EXPECT_EQ(2, selectedLinks[3].first);
    EXPECT_EQ(4, selectedLinks[3].second);
    EXPECT_EQ(3, selectedLinks[4].first);
    EXPECT_EQ(5, selectedLinks[4].second);
}

TEST_F(LinkPredictionGTest, testLinkThresholderByPercentage) {
    std::vector<std::pair<node, node>> selectedLinks;
    selectedLinks = LinkThresholder::byPercentage(predictions, 0.5);
    EXPECT_EQ(3, selectedLinks.size());
    EXPECT_EQ(1, selectedLinks[0].first);
    EXPECT_EQ(3, selectedLinks[0].second);
    EXPECT_EQ(1, selectedLinks[1].first);
    EXPECT_EQ(5, selectedLinks[1].second);
    EXPECT_EQ(2, selectedLinks[2].first);
    EXPECT_EQ(4, selectedLinks[2].second);
}

TEST_F(LinkPredictionGTest, testTrainingGraphGenerator) {
    Graph trainingGraph = RandomLinkSampler::byPercentage(G, 0.7);
    EXPECT_EQ(7, trainingGraph.numberOfEdges());
}

TEST_F(LinkPredictionGTest, testUDegreeIndexRun) {
    UDegreeIndex uDegreeIndex(G);
    EXPECT_EQ(2, uDegreeIndex.run(0, 3));
    EXPECT_EQ(3, uDegreeIndex.run(1, 0));
    EXPECT_EQ(4, uDegreeIndex.run(2, 3));
    EXPECT_EQ(4, uDegreeIndex.run(3, 4));
    EXPECT_EQ(4, uDegreeIndex.run(4, 5));
    EXPECT_EQ(3, uDegreeIndex.run(5, 4));
}

TEST_F(LinkPredictionGTest, testVDegreeIndexRun) {
    VDegreeIndex vDegreeIndex(G);
    EXPECT_EQ(2, vDegreeIndex.run(3, 0));
    EXPECT_EQ(3, vDegreeIndex.run(0, 1));
    EXPECT_EQ(4, vDegreeIndex.run(3, 2));
    EXPECT_EQ(4, vDegreeIndex.run(4, 3));
    EXPECT_EQ(4, vDegreeIndex.run(5, 4));
    EXPECT_EQ(3, vDegreeIndex.run(4, 5));
}

TEST_F(LinkPredictionGTest, testTotalNeighborsIndexRun) {
    TotalNeighborsIndex totalNeighborsIndex(trainingGraph);
    EXPECT_EQ(3, totalNeighborsIndex.run(0, 2));
    EXPECT_EQ(3, totalNeighborsIndex.run(0, 4));
    EXPECT_EQ(3, totalNeighborsIndex.run(1, 3));
    EXPECT_EQ(2, totalNeighborsIndex.run(1, 5));
    EXPECT_EQ(3, totalNeighborsIndex.run(2, 4));
    EXPECT_EQ(3, totalNeighborsIndex.run(3, 5));
}

TEST_F(LinkPredictionGTest, testNeighborsMeasureIndexRun) {
    NeighborsMeasureIndex neighborsMeasureIndex(trainingGraph);
    EXPECT_EQ(1, neighborsMeasureIndex.run(0, 2));
    EXPECT_EQ(1, neighborsMeasureIndex.run(0, 4));
    EXPECT_EQ(2, neighborsMeasureIndex.run(1, 3));
    EXPECT_EQ(2, neighborsMeasureIndex.run(1, 5));
    EXPECT_EQ(3, neighborsMeasureIndex.run(2, 4));
    EXPECT_EQ(2, neighborsMeasureIndex.run(3, 5));
}

TEST_F(LinkPredictionGTest, testROCMetric) {
    ROCMetric roc(G);
    std::pair<std::vector<double>, std::vector<double>> curve = roc.getCurve(predictions);
    double auc = roc.getAreaUnderCurve();
    // Predictions (score, in G): (3, yes), (2, no), (2, no), (2, yes), (1, no), (1, no).
    // Mann-Whitney AUC with half credit for ties: (4 + 1 + 0.5 + 0.5 + 1 + 1) / 8.
    EXPECT_EQ(auc, 0.875);
    EXPECT_THAT(curve.first, ElementsAre(0.0, 0.0, 0.5, 1.0));
    EXPECT_THAT(curve.second, ElementsAre(0.0, 0.5, 1.0, 1.0));
}

TEST_F(LinkPredictionGTest, testROCMetricTiedScoresDoNotDependOnNodeIds) {
    // Positives (0, 1) and (2, 3); negatives (4, 5) and (6, 7). The positive (0, 1) ties with
    // the negative (4, 5). The Mann-Whitney AUC with half credit for ties is
    // (0.5 + 1 + 0 + 1) / 4 = 0.625.
    Graph testGraph(8);
    testGraph.addEdge(0, 1);
    testGraph.addEdge(2, 3);
    std::vector<LinkPredictor::prediction> preds = {
        {{0, 1}, 1.0}, {{4, 5}, 1.0}, {{2, 3}, 0.5}, {{6, 7}, 0.2}};
    ROCMetric roc(testGraph);
    roc.getCurve(preds);
    EXPECT_DOUBLE_EQ(0.625, roc.getAreaUnderCurve());

    // Same scores, but the tied positive now has the larger node pair.
    Graph relabeledTestGraph(8);
    relabeledTestGraph.addEdge(4, 5);
    relabeledTestGraph.addEdge(2, 3);
    std::vector<LinkPredictor::prediction> relabeledPreds = {
        {{4, 5}, 1.0}, {{0, 1}, 1.0}, {{2, 3}, 0.5}, {{6, 7}, 0.2}};
    ROCMetric relabeledRoc(relabeledTestGraph);
    relabeledRoc.getCurve(relabeledPreds);
    EXPECT_DOUBLE_EQ(0.625, relabeledRoc.getAreaUnderCurve());
}

TEST_F(LinkPredictionGTest, testROCMetricWithoutTiesMatchesMannWhitney) {
    // Ranking: P N P N N, i.e. 1 + 1 + 1 + 0 + 1 + 1 = 5 of 6 (P, N) pairs ordered correctly.
    Graph testGraph(10);
    testGraph.addEdge(0, 1);
    testGraph.addEdge(4, 5);
    std::vector<LinkPredictor::prediction> preds = {
        {{0, 1}, 0.9}, {{2, 3}, 0.8}, {{4, 5}, 0.7}, {{6, 7}, 0.6}, {{8, 9}, 0.5}};
    ROCMetric roc(testGraph);
    roc.getCurve(preds);
    EXPECT_DOUBLE_EQ(5.0 / 6, roc.getAreaUnderCurve());
}

TEST_F(LinkPredictionGTest, testExactThresholdBetweenTiedBlocks) {
    // The only positive is at rank 7 of 25, above 18 of the 24 negatives.
    Graph testGraph(8);
    testGraph.addEdge(0, 7);
    std::vector<LinkPredictor::prediction> preds = {{{0, 7}, 1.0}};
    for (node v = 1; v < 7; ++v)
        preds.push_back({{0, v}, 2.0});
    for (node u = 1; u <= 4; ++u) {
        for (node v = u + 1; v < 8; ++v)
            preds.push_back({{u, v}, 0.0});
    }

    ROCMetric roc(testGraph);
    const auto curve = roc.getCurve(preds);
    EXPECT_THAT(curve.first, ElementsAre(0.0, 0.25, 0.25, 1.0));
    EXPECT_THAT(curve.second, ElementsAre(0.0, 0.0, 1.0, 1.0));
    EXPECT_DOUBLE_EQ(0.75, roc.getAreaUnderCurve());

    PrecisionRecallMetric pr(testGraph);
    const auto prCurve = pr.getCurve(preds);
    EXPECT_THAT(prCurve.first, ElementsAre(0.0, 0.0, 1.0, 1.0));
    EXPECT_THAT(prCurve.second, ElementsAre(1.0, 0.0, 1.0 / 7, 1.0 / 25));

    // Four intervals sample ranks 0, 7, 13, 19, 25. The last three share a score.
    const auto sampled = roc.getCurve(preds, 5);
    EXPECT_THAT(sampled.first, ElementsAre(0.0, 0.25, 1.0));
    EXPECT_THAT(sampled.second, ElementsAre(0.0, 1.0, 1.0));
}

TEST_F(LinkPredictionGTest, testPRMetric) {
    PrecisionRecallMetric pr(G);
    std::pair<std::vector<double>, std::vector<double>> curve = pr.getCurve(predictions);
    double auc = pr.getAreaUnderCurve();
    EXPECT_EQ(auc, 0.875);
    EXPECT_THAT(curve.first, ElementsAre(0.0, 0.5, 1.0, 1.0));
    EXPECT_THAT(curve.second, ElementsAre(1.0, 1.0, 0.5, 1.0 / 3));
}

TEST_F(LinkPredictionGTest, testKatzRunOnOrdering) {
    METISGraphReader graphReader;
    Graph newG = graphReader.read("input/jazz.graph");
    KatzIndex katz(newG);
    Graph trainingGraph = RandomLinkSampler::byPercentage(newG, 0.7);
    std::vector<std::pair<node, node>> nodePairs =
        MissingLinksFinder(trainingGraph).findAtDistance(2);
    std::vector<std::pair<std::pair<node, node>, double>> preds = katz.runOn(missingLinks);
    for (index i = 0; i < preds.size() - 1; ++i) {
        EXPECT_TRUE(preds[i].first.first < preds[i + 1].first.first
                    || preds[i].first.second < preds[i + 1].first.second);
    }
}

TEST_F(LinkPredictionGTest, testAdamicAdarIndex) {
    METISGraphReader graphReader;
    Graph G = graphReader.read("input/jazz.graph");

    AdamicAdarIndex AAI(G);
    std::vector<NetworKit::LinkPredictor::prediction> preds = AAI.runAll();
    for (auto const &pred : preds) {
        // check for each pair of nodes that no edge exists
        EXPECT_FALSE(G.hasEdge(pred.first.first, pred.first.second));
        // expect each value to be smaller than the number of common neighbors
        auto commonNeighbors =
            NeighborhoodUtility::getCommonNeighbors(G, pred.first.first, pred.first.second);
        EXPECT_LE(pred.second, commonNeighbors.size());
    }
}

TEST_F(LinkPredictionGTest, testAdjustedRandIndex) {
    METISGraphReader graphReader;
    Graph G = graphReader.read("input/tiny_01.graph");

    AdjustedRandIndex ARI(G);
    std::vector<NetworKit::LinkPredictor::prediction> preds = ARI.runAll();
    std::vector<double> expectedRes = {0,     -0.42, -0.54, -0.71, 0,     -0.23, -0.54,
                                       -0.37, 0,     -0.42, -0.54, -0.42, 0,     -0.42,
                                       -0.23, -0.42, 0,     -0.37, -0.54, -0.54, -0.42,
                                       0,     -0.71, -0.37, -0.54, -0.37, 0};
    index i = 0;
    for (auto const &pred : preds) {
        // check for each pair of nodes that no edge exists
        EXPECT_FALSE(G.hasEdge(pred.first.first, pred.first.second));
        // expect correct result for tiny example
        EXPECT_NEAR(pred.second, expectedRes[i++], 0.01);
    }
}

TEST_F(LinkPredictionGTest, testResourceAllocationIndex) {
    METISGraphReader graphReader;
    Graph G = graphReader.read("input/jazz.graph");

    ResourceAllocationIndex RAI(G);
    std::vector<NetworKit::LinkPredictor::prediction> preds = RAI.runAll();
    for (auto const &pred : preds) {
        // check for each pair of nodes that no edge exists
        EXPECT_FALSE(G.hasEdge(pred.first.first, pred.first.second));
        // expect each value to be smaller than the number of common neighbors
        auto commonNeighbors =
            NeighborhoodUtility::getCommonNeighbors(G, pred.first.first, pred.first.second);
        EXPECT_LE(pred.second, commonNeighbors.size());
    }
}

TEST_F(LinkPredictionGTest, testSameCommunityIndex) {
    METISGraphReader graphReader;
    Graph G = graphReader.read("input/jazz.graph");

    SameCommunityIndex SCI(G);
    std::vector<NetworKit::LinkPredictor::prediction> preds = SCI.runAll();
    for (auto const &pred : preds) {
        // check for each pair of nodes that no edge exists
        EXPECT_FALSE(G.hasEdge(pred.first.first, pred.first.second));
        // expect each pair of nodes to either share a community (1) or not(0)
        EXPECT_TRUE(pred.second == 1 || pred.second == 0);
    }
}

TEST_F(LinkPredictionGTest, testRunOnThrowsOnNodeAboveUpperBound) {
    CommonNeighborsIndex index(G);
    EXPECT_THAT([&]() -> void { index.runOn({{0, G.upperNodeIdBound()}}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("Invalid node provided.")));
}

TEST_F(LinkPredictionGTest, testRunAllThrowsOnDirectedGraph) {
    Graph directed(2, false, true);
    directed.addEdge(0, 1);
    CommonNeighborsIndex index(directed);
    EXPECT_THAT([&]() -> void { index.runAll(); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("Only undirected graphs")));
}

TEST_F(LinkPredictionGTest, testRunAllThrowsWithoutGraph) {
    CommonNeighborsIndex index;
    EXPECT_THAT([&]() -> void { index.runAll(); },
                ThrowsMessage<std::logic_error>(HasSubstr("Set a graph first.")));
}

TEST_F(LinkPredictionGTest, testKatzIndexRunOnThrowsWithoutGraph) {
    KatzIndex index;
    EXPECT_THAT([&]() -> void { index.runOn({{0, 1}}); },
                ThrowsMessage<std::logic_error>(HasSubstr("Set a graph first.")));
}

TEST_F(LinkPredictionGTest, testKatzIndexRunOnThrowsOnNodeAboveUpperBound) {
    KatzIndex index(G);
    EXPECT_THAT([&]() -> void { index.runOn({{0, G.upperNodeIdBound()}}); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("Invalid node provided.")));
}

TEST_F(LinkPredictionGTest, testMissingLinksFinderThrowsOnDeletedNode) {
    Graph H(2);
    H.addEdge(0, 1);
    H.removeNode(0);
    MissingLinksFinder finder(H);
    EXPECT_THAT([&]() -> void { finder.findFromNode(0, 2); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("not in the graph")));
}

TEST_F(LinkPredictionGTest, testMissingLinksFinderThrowsOnNodeAboveUpperBound) {
    Graph H(2);
    H.addEdge(0, 1);
    MissingLinksFinder finder(H);
    EXPECT_THAT([&]() -> void { finder.findFromNode(2, 2); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("not in the graph")));
}

} // namespace NetworKit
