/*
 * CommunityGTest.cpp
 *
 *  Created on: 27.02.2014
 *      Author: cls
 */

#include <limits>
#include <set>
#include <vector>
#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/NumericTools.hpp>
#include <networkit/auxiliary/Parallelism.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/community/AdjustedRandMeasure.hpp>
#include <networkit/community/ClusteringGenerator.hpp>
#include <networkit/community/Conductance.hpp>
#include <networkit/community/CoverF1Similarity.hpp>
#include <networkit/community/CoverHubDominance.hpp>
#include <networkit/community/Coverage.hpp>
#include <networkit/community/CutClustering.hpp>
#include <networkit/community/EdgeCut.hpp>
#include <networkit/community/GraphClusteringTools.hpp>
#include <networkit/community/GraphStructuralRandMeasure.hpp>
#include <networkit/community/HubDominance.hpp>
#include <networkit/community/IntrapartitionDensity.hpp>
#include <networkit/community/IsolatedInterpartitionConductance.hpp>
#include <networkit/community/IsolatedInterpartitionExpansion.hpp>
#include <networkit/community/JaccardMeasure.hpp>
#include <networkit/community/LFM.hpp>
#include <networkit/community/LPDegreeOrdered.hpp>
#include <networkit/community/Modularity.hpp>
#include <networkit/community/NMIDistance.hpp>
#include <networkit/community/NodeStructuralRandMeasure.hpp>
#include <networkit/community/OverlappingNMIDistance.hpp>
#include <networkit/community/PLM.hpp>
#include <networkit/community/PLP.hpp>
#include <networkit/community/ParallelAgglomerativeClusterer.hpp>
#include <networkit/community/ParallelLeiden.hpp>
#include <networkit/community/PartitionFragmentation.hpp>
#include <networkit/community/PartitionIntersection.hpp>
#include <networkit/community/SampledGraphStructuralRandMeasure.hpp>
#include <networkit/community/SampledNodeStructuralRandMeasure.hpp>
#include <networkit/community/StablePartitionNodes.hpp>
#include <networkit/generators/ClusteredRandomGraphGenerator.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/generators/LFRGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/overlap/HashingOverlapper.hpp>
#include <networkit/scd/LocalTightnessExpansion.hpp>
#include <networkit/structures/Partition.hpp>

#include <tlx/unused.hpp>

namespace NetworKit {

class ScopedThreadCount {
public:
    explicit ScopedThreadCount(int threads) : previous(Aux::getMaxNumberOfThreads()) {
        Aux::setNumberOfThreads(threads);
    }
    ~ScopedThreadCount() { Aux::setNumberOfThreads(previous); }

private:
    int previous;
};

class CommunityGTest : public testing::Test {
protected:
    static bool move(ParallelLeiden &algorithm, const Graph &graph, const Partition &initial,
                     int threadCount = 1) {
        ScopedThreadCount threads(threadCount);
        algorithm.result = initial;
        algorithm.changed = false;
        algorithm.calculateVolumes(graph);
        algorithm.parallelMove(graph);
        return algorithm.changed;
    }

    static const Partition &partitionOf(const ParallelLeiden &algorithm) {
        return algorithm.result;
    }

    static Partition refine(ParallelLeiden &algorithm, const Graph &graph,
                            const Partition &parent) {
        ScopedThreadCount threads(1);
        algorithm.result = parent;
        algorithm.calculateVolumes(graph);
        return algorithm.parallelRefine(graph);
    }
};

namespace {

using ::testing::Bool;
using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::IsEmpty;
using ::testing::ThrowsMessage;
using ::testing::UnorderedElementsAre;
using ::testing::Values;

double directedQualityReference(const Graph &graph, const Partition &partition, double gamma) {
    const count n = graph.upperNodeIdBound();
    std::vector<std::vector<long double>> weights(n, std::vector<long double>(n));
    graph.forEdges([&](node u, node v, edgeweight w) { weights[u][v] = w; });
    std::vector<long double> outgoing(n), incoming(n);
    long double total = 0.0L;
    graph.forNodes([&](node u) {
        graph.forNodes([&](node v) {
            outgoing[u] += weights[u][v];
            incoming[v] += weights[u][v];
            total += weights[u][v];
        });
    });
    // Normalize before multiplication: long double may have the same range as double.
    long double quality = 0.0L;
    graph.forNodes([&](node u) {
        graph.forNodes([&](node v) {
            if (partition[u] == partition[v])
                quality +=
                    weights[u][v] / total - gamma * (outgoing[u] / total) * (incoming[v] / total);
        });
    });
    return static_cast<double>(quality);
}

std::vector<std::set<index>> activeSubsets(const Partition &partition) {
    std::vector<std::set<index>> subsets;
    for (const index id : partition.getSubsetIds())
        subsets.push_back(partition.getMembers(id));
    return subsets;
}

} // namespace

class DirectedLeidenBoolGTest : public CommunityGTest, public testing::WithParamInterface<bool> {};

INSTANTIATE_TEST_SUITE_P(DirectedLeidenBool, DirectedLeidenBoolGTest, Bool());

class DirectedLeidenInvalidValueGTest : public testing::TestWithParam<double> {};

INSTANTIATE_TEST_SUITE_P(DirectedLeidenInvalidValue, DirectedLeidenInvalidValueGTest,
                         Values(-1.0, std::numeric_limits<double>::infinity(),
                                std::numeric_limits<double>::quiet_NaN()));

TEST_P(DirectedLeidenBoolGTest, testDirectedLeidenIncomingMove) {
    Graph G(4, true, true);
    G.addEdge(1, 2, 4.0);
    G.addEdge(2, 1, 4.0);
    if (GetParam())
        G.addEdge(0, 1, 1.0);
    else
        G.addEdge(1, 0, 1.0);
    G.addEdge(3, 3, 4.0);
    const Partition initial(std::vector<index>{0, 1, 1, 2});
    ASSERT_NEAR(directedQualityReference(G, initial, 1.0), 68.0 / 169.0, 1e-14);
    ParallelLeiden algorithm(G, 1, false);
    EXPECT_TRUE(move(algorithm, G, initial));
    const Partition &result = partitionOf(algorithm);
    EXPECT_THAT(activeSubsets(result), UnorderedElementsAre(ElementsAre(0, 1, 2), ElementsAre(3)));
    EXPECT_NEAR(directedQualityReference(G, result, 1.0), 72.0 / 169.0, 1e-14);
}

TEST_F(CommunityGTest, testDirectedLeidenRefinementDirectionality) {
    Graph G(4, true, true);
    G.addEdge(0, 1, 1.0);
    G.addEdge(0, 2, 2.0);
    G.addEdge(1, 3, 5.0);
    const Partition parent(std::vector<index>{0, 0, 1, 2});
    ParallelLeiden positive(G, 1, false, 1.0);
    Partition refined = refine(positive, G, parent);
    EXPECT_THAT(activeSubsets(refined),
                UnorderedElementsAre(ElementsAre(0, 1), ElementsAre(2), ElementsAre(3)));
    EXPECT_NEAR(directedQualityReference(G, refined, 1.0), 0.0, 1e-14);
    ParallelLeiden negative(G, 1, false, 3.0);
    refined = refine(negative, G, parent);
    EXPECT_THAT(activeSubsets(refined), UnorderedElementsAre(ElementsAre(0), ElementsAre(1),
                                                             ElementsAre(2), ElementsAre(3)));
    EXPECT_NEAR(directedQualityReference(G, refined, 3.0), -15.0 / 64.0, 1e-14);
}

TEST_F(CommunityGTest, testDirectedLeidenRefinementTargetCondition) {
    Graph G(4, true, true);
    G.addEdge(0, 1, 5.0);
    G.addEdge(1, 0, 5.0);
    G.addEdge(1, 2, 2.0);
    G.addEdge(2, 1, 2.0);
    G.addEdge(2, 3, 1.0);
    G.addEdge(3, 2, 1.0);
    G.addEdge(3, 3, 20.0);
    Partition parent(4);
    parent.allToOnePartition();
    ParallelLeiden algorithm(G, 1, false);
    const Partition refined = refine(algorithm, G, parent);
    EXPECT_THAT(activeSubsets(refined),
                UnorderedElementsAre(ElementsAre(0, 1), ElementsAre(2), ElementsAre(3)));
    EXPECT_NEAR(directedQualityReference(G, refined, 1.0), 3.0 / 8.0, 1e-14);
}

TEST_F(CommunityGTest, testDirectedLeidenResolution) {
    Graph G(4, true, true);
    G.addEdge(0, 1, 3.0);
    G.addEdge(2, 3, 1.0);

    ParallelLeiden lowGamma(G, 3, false, 0.5);
    lowGamma.run();
    const Partition &lowResult = lowGamma.getPartition();
    EXPECT_THAT(activeSubsets(lowResult),
                UnorderedElementsAre(ElementsAre(0, 1), ElementsAre(2, 3)));
    EXPECT_NEAR(directedQualityReference(G, lowResult, 0.5), 11.0 / 16.0, 1e-14);

    ParallelLeiden unitGamma(G, 3, false, 1.0);
    unitGamma.run();
    const Partition &unitResult = unitGamma.getPartition();
    EXPECT_THAT(activeSubsets(unitResult),
                UnorderedElementsAre(ElementsAre(0, 1), ElementsAre(2, 3)));
    EXPECT_NEAR(directedQualityReference(G, unitResult, 1.0), 3.0 / 8.0, 1e-14);

    ParallelLeiden highGamma(G, 3, false, 2.0);
    highGamma.run();
    const Partition &highResult = highGamma.getPartition();
    EXPECT_THAT(activeSubsets(highResult),
                UnorderedElementsAre(ElementsAre(0), ElementsAre(1), ElementsAre(2, 3)));
    EXPECT_NEAR(directedQualityReference(G, highResult, 2.0), 1.0 / 8.0, 1e-14);
}

TEST_P(DirectedLeidenBoolGTest, testDirectedLeidenFlowClusters) {
    Graph G(6, true, true);
    G.addEdge(0, 1, 3.0);
    G.addEdge(1, 0, 1.0);
    G.addEdge(1, 2, 2.0);
    G.addEdge(2, 0, 2.0);
    G.addEdge(2, 3, 0.5);
    G.addEdge(3, 4, 4.0);
    G.addEdge(4, 3, 2.0);
    G.addEdge(4, 5, 1.0);
    G.addEdge(5, 3, 3.0);
    G.addEdge(0, 0, 0.25);
    G.addEdge(5, 5, 0.5);
    Aux::Random::setSeed(42, false);
    ParallelLeiden algorithm(G, 3, GetParam());
    algorithm.run();
    const Partition &result = algorithm.getPartition();
    EXPECT_THAT(activeSubsets(result),
                UnorderedElementsAre(ElementsAre(0, 1, 2), ElementsAre(3, 4, 5)));
    EXPECT_NEAR(directedQualityReference(G, result, 1.0), 36.0 / 77.0, 1e-14);
    Modularity quality;
    EXPECT_NEAR(quality.getQuality(result, G), 36.0 / 77.0, 1e-14);
}

TEST_F(CommunityGTest, testDirectedLeidenCoarseMoveComposition) {
    Graph G(8, true, true);
    for (const node group : {0, 4}) {
        for (node u = group; u < group + 4; ++u) {
            for (node v = u + 1; v < group + 4; ++v) {
                const edgeweight weight = u / 2 == v / 2 ? 4.0 : 2.0;
                G.addEdge(u, v, weight);
                G.addEdge(v, u, weight);
            }
        }
    }

    Partition singletons(8);
    singletons.allToSingletons();
    ParallelLeiden local(G, 1, false);
    EXPECT_TRUE(move(local, G, singletons));
    const Partition &pairs = partitionOf(local);
    EXPECT_THAT(activeSubsets(pairs), UnorderedElementsAre(ElementsAre(0, 1), ElementsAre(2, 3),
                                                           ElementsAre(4, 5), ElementsAre(6, 7)));
    EXPECT_NEAR(directedQualityReference(G, pairs, 1.0), 1.0 / 4.0, 1e-14);
    EXPECT_FALSE(move(local, G, pairs));

    ParallelLeiden algorithm(G, 1, false);
    algorithm.run();
    const Partition &result = algorithm.getPartition();
    EXPECT_THAT(activeSubsets(result),
                UnorderedElementsAre(ElementsAre(0, 1, 2, 3), ElementsAre(4, 5, 6, 7)));
    EXPECT_NEAR(directedQualityReference(G, result, 1.0), 1.0 / 2.0, 1e-14);
}

TEST_F(CommunityGTest, testDirectedLeidenGappedNodes) {
    Graph G(21, true, true);
    for (node u = 0; u < 21; ++u) {
        if (u != 0 && u != 2 && u != 7 && u != 11 && u != 20)
            G.removeNode(u);
    }
    G.addEdge(0, 2, 2.0);
    G.addEdge(2, 0, 1.0);
    G.addEdge(2, 7, 1.0);
    G.addEdge(7, 11, 3.0);
    G.addEdge(11, 7, 2.0);
    G.addEdge(11, 11, 0.5);
    G.addEdge(0, 11, 0.0);
    ParallelLeiden algorithm(G, 3, false);
    algorithm.run();
    const Partition &result = algorithm.getPartition();
    ASSERT_EQ(result.numberOfElements(), G.upperNodeIdBound());
    EXPECT_THAT(activeSubsets(result),
                UnorderedElementsAre(ElementsAre(0, 2), ElementsAre(7, 11), ElementsAre(20)));
    EXPECT_NEAR(directedQualityReference(G, result, 1.0), 132.0 / 361.0, 1e-14);
}

TEST_F(CommunityGTest, testDirectedLeidenEmptyAndInvalidInputs) {
    Graph empty(0, true, true);
    ParallelLeiden emptyAlgorithm(empty, 1, false);
    emptyAlgorithm.run();
    const Partition &emptyPartition = emptyAlgorithm.getPartition();
    EXPECT_EQ(emptyPartition.numberOfElements(), 0);
    EXPECT_THAT(activeSubsets(emptyPartition), IsEmpty());

    Graph zero(4, true, true);
    zero.removeNode(1);
    zero.addEdge(0, 2, 0.0);
    ParallelLeiden zeroAlgorithm(zero, 1, false);
    zeroAlgorithm.run();
    const Partition &zeroPartition = zeroAlgorithm.getPartition();
    ASSERT_EQ(zeroPartition.numberOfElements(), zero.upperNodeIdBound());
    EXPECT_EQ(zeroPartition[1], none);
    EXPECT_THAT(activeSubsets(zeroPartition),
                UnorderedElementsAre(ElementsAre(0), ElementsAre(2), ElementsAre(3)));

    Graph overflow(3, true, true);
    overflow.addEdge(0, 1, std::numeric_limits<double>::max());
    overflow.addEdge(1, 2, std::numeric_limits<double>::max());
    EXPECT_THAT([&] { ParallelLeiden invalid(overflow, 1, false); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("finite total edge weight")));
}

TEST_F(CommunityGTest, testDirectedLeidenWeightScale) {
    for (const int threadCount : {1, 4}) {
        ScopedThreadCount threads(threadCount);
        for (const double scale : {1e-250, 1.0, 1e250}) {
            SCOPED_TRACE(::testing::Message() << "threads=" << threadCount << ", scale=" << scale);
            Graph G(4, true, true);
            G.addEdge(0, 1, 3.0 * scale);
            G.addEdge(2, 3, scale);
            ParallelLeiden algorithm(G, 3, false);
            algorithm.run();
            const Partition &result = algorithm.getPartition();
            EXPECT_THAT(activeSubsets(result),
                        UnorderedElementsAre(ElementsAre(0, 1), ElementsAre(2, 3)));
            EXPECT_NEAR(directedQualityReference(G, result, 1.0), 3.0 / 8.0, 1e-14);
        }
    }
}

TEST_F(CommunityGTest, testDirectedLeidenUnweighted) {
    for (const int threadCount : {1, 4}) {
        ScopedThreadCount threads(threadCount);
        Graph G(7, false, true);
        for (const node base : {0, 3}) {
            G.addEdge(base, base + 1);
            G.addEdge(base + 1, base + 2);
            G.addEdge(base + 2, base);
        }
        ParallelLeiden algorithm(G, 3, false);
        algorithm.run();
        const Partition &result = algorithm.getPartition();
        EXPECT_THAT(
            activeSubsets(result),
            UnorderedElementsAre(ElementsAre(0, 1, 2), ElementsAre(3, 4, 5), ElementsAre(6)));
        EXPECT_NEAR(directedQualityReference(G, result, 1.0), 0.5, 1e-14);
    }
}

TEST_F(CommunityGTest, testParallelLeidenConcurrentSingletonGrowth) {
    for (const bool directed : {false, true}) {
        Graph G(32, true, directed);
        G.forNodes([&](node u) { G.addEdge(u, u, 1.0); });
        Partition initial(32);
        initial.allToOnePartition();
        for (int repeat = 0; repeat < 5; ++repeat) {
            ParallelLeiden algorithm(G, 1, false);
            algorithm.VECTOR_OVERSIZE = 1;
            EXPECT_TRUE(move(algorithm, G, initial, 4));
            const Partition &result = partitionOf(algorithm);
            EXPECT_EQ(result.numberOfSubsets(), 32);
            for (const count size : result.subsetSizes())
                EXPECT_EQ(size, 1);
        }
    }
}

TEST_P(DirectedLeidenInvalidValueGTest, testDirectedLeidenInvalidGamma) {
    for (const bool directed : {false, true}) {
        Graph valid(2, true, directed);
        valid.addEdge(0, 1, 1.0);
        EXPECT_THAT([&] { ParallelLeiden invalid(valid, 1, false, GetParam()); },
                    ThrowsMessage<std::invalid_argument>(HasSubstr("gamma")));
    }
}

TEST_P(DirectedLeidenInvalidValueGTest, testDirectedLeidenInvalidEdgeWeight) {
    for (const bool directed : {false, true}) {
        Graph invalidGraph(2, true, directed);
        invalidGraph.addEdge(0, 1, GetParam());
        EXPECT_THAT([&] { ParallelLeiden invalid(invalidGraph, 1, false); },
                    ThrowsMessage<std::invalid_argument>(HasSubstr("nonnegative weights")));
    }
}

TEST_F(CommunityGTest, testLabelPropagationOnUniformGraph) {
    ErdosRenyiGenerator graphGen(100, 0.2);
    Graph G = graphGen.generate();

    PLP lp(G);
    lp.run();
    Partition zeta = lp.getPartition();

    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta))
        << "the resulting partition should be a proper clustering";

    Modularity modularity;
    double mod = modularity.getQuality(zeta, G);
    DEBUG("modularity produced by LabelPropagation: ", mod);
    EXPECT_GE(1.0, mod) << "valid modularity values are in [-0.5, 1]";
    EXPECT_LE(-0.5, mod) << "valid modularity values are in [-0.5, 1]";
}

TEST_F(CommunityGTest, testAdjustedRandMeasure) {
    int64_t n = 1000;
    int k = 100; // number of clusters
    double pin = 1.0;
    double pout = 0.0;

    ClusteredRandomGraphGenerator graphGen(n, k, pin, pout);
    Aux::Random::setSeed(42, false);
    Graph G = graphGen.generate();

    ClusteringGenerator clusteringGenerator;
    Partition twelve = clusteringGenerator.makeContinuousBalancedClustering(G, 12);
    Partition eight = clusteringGenerator.makeContinuousBalancedClustering(G, 8);

    AdjustedRandMeasure rand;
    double r = rand.getDissimilarity(G, eight, twelve);
    EXPECT_NEAR(r, 0.38, 0.01);
}

TEST_F(CommunityGTest, testCutClustering) {
    METISGraphReader reader;
    Graph G = reader.read("input/jazz.graph");

    ClusteringGenerator clusteringGenerator;
    Partition halves = clusteringGenerator.makeContinuousBalancedClustering(G, 2);

    CutClustering cc(G, 0.5);
    cc.run();
    Partition res = cc.getPartition();
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, res))
        << "the resulting partition should be a proper clustering";
    EXPECT_EQ(res.numberOfElements(), G.numberOfNodes());

    auto chMap = cc.getClusterHierarchy(G);
    for (const auto &it : chMap) {
        it.second.forEntries([&](index e, index s) {
            EXPECT_TRUE(res.contains(e));
            EXPECT_TRUE(G.hasNode(s));
        });
    }
}

TEST_F(CommunityGTest, testCommunicationGraph) {
    Graph G(4, true);
    G.addEdge(0, 1, 0.5);
    G.addEdge(0, 3, 2.5);
    G.addEdge(1, 2, 3.0);
    G.addEdge(2, 3, 1.5);

    int parts = 2; // partitons: {0,1} , {2,3}
    ClusteringGenerator clusteringGenerator;
    Partition halves = clusteringGenerator.makeContinuousBalancedClustering(G, parts);

    Graph cg = GraphClusteringTools::communicationGraph(G, halves);
    // only intra partition edges are (0,3, 2.5) and (1,2, 3.0) -> commGraph edgeweight=5.5
    EXPECT_EQ(cg.numberOfNodes(), parts);
    EXPECT_EQ(cg.totalEdgeWeight(), 5.5);
}

TEST_F(CommunityGTest, testWeightedDegreeWithCluster) {
    Graph G(4, true);
    G.addEdge(0, 1, 0.5);
    G.addEdge(0, 3, 2.5);
    G.addEdge(1, 2, 3.0);
    G.addEdge(2, 3, 1.5);

    ClusteringGenerator clusteringGenerator;
    Partition halves = clusteringGenerator.makeContinuousBalancedClustering(G, 2);
    // partitons: {0,1} , {2,3}
    auto weightedDeg = GraphClusteringTools::weightedDegreeWithCluster(G, halves, 3, 0);
    EXPECT_EQ(weightedDeg, 2.5);
}

TEST_F(CommunityGTest, testConductanceSparseSubsetIds) {
    // vol[2] was indexed by the subset id: ids {0, 5} wrote out of bounds (and the
    // volume of a subset with id >= 2 was silently dropped, corrupting the assert and
    // the denominator).
    Graph G(6);
    G.addEdge(0, 1);
    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 4);
    G.addEdge(4, 5);
    G.addEdge(3, 5);

    Partition zeta(6);
    zeta.setUpperBound(6); // allow sparse subset id 5
    zeta.addToSubset(0, 0);
    zeta.addToSubset(0, 1);
    zeta.addToSubset(0, 2);
    zeta.addToSubset(5, 3);
    zeta.addToSubset(5, 4);
    zeta.addToSubset(5, 5);

    Conductance cond;
    // cut = {2,3}; vol({0,1,2}) = 2+2+3 = 7, vol({3,4,5}) = 3+2+2 = 7 -> 1/7
    EXPECT_DOUBLE_EQ(1.0 / 7.0, cond.getQuality(zeta, G));

    Partition incomplete(6);
    incomplete.setUpperBound(2);
    incomplete.addToSubset(0, 0);
    incomplete.addToSubset(1, 1);
    EXPECT_THAT([&]() -> void { cond.getQuality(incomplete, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("all nodes to be assigned")));
}

TEST_F(CommunityGTest, testIsolatedInterpartitionConductance) {
    Graph G(4, true);
    G.addEdge(0, 1, 0.5);
    G.addEdge(0, 3, 2.5);
    G.addEdge(1, 2, 3.0);
    G.addEdge(2, 3, 1.5);

    ClusteringGenerator clusteringGenerator;
    Partition quarters = clusteringGenerator.makeContinuousBalancedClustering(G, 4);
    IsolatedInterpartitionConductance iic(G, quarters);
    iic.run();
    // each partition corresponds to one node, therefore, its totally seperated from the rest
    EXPECT_EQ(iic.getMaximumValue(), 1);
    EXPECT_EQ(iic.getMinimumValue(), 1);
}

TEST_F(CommunityGTest, testIsolatedInterpartitionExpansion) {
    Graph G(4, true);
    G.addEdge(0, 1, 0.5);
    G.addEdge(0, 3, 2.5);
    G.addEdge(1, 2, 3.0);
    G.addEdge(2, 3, 1.5);

    ClusteringGenerator clusteringGenerator;
    Partition halves = clusteringGenerator.makeContinuousBalancedClustering(G, 2);
    IsolatedInterpartitionExpansion iie(G, halves);
    iie.run();
    // partitions {0,1} and {2,3} are connected by the edges (0,3, 2.5) and (1,2, 3.0) -> avg = 2.75
    EXPECT_EQ(iie.getWeightedAverage(), 2.75);
}

TEST_F(CommunityGTest, testStablePartitionNodes) {
    METISGraphReader reader;
    Graph G = reader.read("input/PGPgiantcompo.graph");

    ClusteringGenerator clusteringGenerator;
    Partition halves = clusteringGenerator.makeContinuousBalancedClustering(G, 2);
    StablePartitionNodes SPN(G, halves);
    SPN.run();
    EXPECT_NEAR(SPN.getMaximumValue(), 0.36, 0.01);
    EXPECT_NEAR(SPN.getWeightedAverage(), 0.31, 0.01);
}

TEST_F(CommunityGTest, testLPdegreeOrdered) {
    METISGraphReader reader;
    Graph G = reader.read("input/PGPgiantcompo.graph");

    LPDegreeOrdered LP(G);
    LP.run();
    Partition res = LP.getPartition();
    EXPECT_EQ(res.numberOfElements(), G.numberOfNodes());
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, res));
}

TEST_F(CommunityGTest, testLabelPropagationOnClusteredGraph_ForNumberOfClusters) {
    count n = 100;
    count k = 3; // number of clusters

    ClusteredRandomGraphGenerator graphGen(n, k, 1.0, 0.00);
    Graph G = graphGen.generate();

    PLP lp(G);
    lp.run();
    Partition zeta = lp.getPartition();

    Modularity modularity;
    DEBUG("modularity produced by LabelPropagation: ", modularity.getQuality(zeta, G));

    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta))
        << "the resulting partition should be a proper clustering";
    EXPECT_EQ(k, zeta.numberOfSubsets()) << " " << k << " clusters are easy to detect";
}

TEST_F(CommunityGTest, testLabelPropagationOnDisconnectedGraph) {
    count n = 100;
    count k = 2; // number of clusters
    ClusteredRandomGraphGenerator graphGen(n, k, 1.0, 0.00);
    Graph G = graphGen.generate();

    PLP lp(G);
    lp.run();
    Partition zeta = lp.getPartition();

    Modularity modularity;
    DEBUG("modularity produced by LabelPropagation: ", modularity.getQuality(zeta, G));

    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta))
        << "the resulting partition should be a proper clustering";
    EXPECT_EQ(k, zeta.numberOfSubsets()) << " " << k << " clusters are easy to detect"; // FIXME
}

TEST_F(CommunityGTest, testLabelPropagationOnSingleNodeWithSelfLoop) {
    Graph G(1, true);
    node v = 0;
    G.setWeight(v, v, 42.0);

    PLP lp(G);
    lp.run();
    Partition zeta = lp.getPartition();

    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta));
    EXPECT_TRUE(GraphClusteringTools::isSingletonClustering(G, zeta));
    // FIXME does this make sense? singleton and one partition at the same time.
    EXPECT_TRUE(GraphClusteringTools::isOneClustering(G, zeta));

    Modularity modularity;
    DEBUG("modularity produced by LabelPropagation: ", modularity.getQuality(zeta, G));
}

TEST_F(CommunityGTest, testLabelPropagationOnManySmallClusters) {
    int64_t n = 1000;
    int k = 100; // number of clusters
    double pin = 1.0;
    double pout = 0.0;

    ClusteredRandomGraphGenerator graphGen(n, k, pin, pout);
    Aux::Random::setSeed(42, false);
    Graph G = graphGen.generate();
    Partition reference = graphGen.getCommunities();

    PLP lp(G);
    lp.run();
    Partition zeta = lp.getPartition();

    Modularity modularity;
    DEBUG("modularity produced by LabelPropagation: ", modularity.getQuality(zeta, G));
    DEBUG("number of clusters produced by LabelPropagation: k=", zeta.numberOfSubsets());

    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta))
        << "the resulting partition should be a proper clustering";
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(zeta, reference, G))
        << "Can LabelPropagation detect the reference clustering?";
}

TEST_F(CommunityGTest, testPLM) {
    METISGraphReader reader;
    Modularity modularity;
    Graph G = reader.read("input/PGPgiantcompo.graph");

    PLM plm(G, false, 1.0);
    plm.run();
    Partition zeta = plm.getPartition();

    DEBUG("number of clusters: ", zeta.numberOfSubsets());
    DEBUG("modularity: ", modularity.getQuality(zeta, G));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta));

    PLM plmr(G, true, 1.0);
    plmr.run();
    Partition zeta2 = plmr.getPartition();

    DEBUG("number of clusters: ", zeta2.numberOfSubsets());
    DEBUG("modularity: ", modularity.getQuality(zeta2, G));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta2));
}

TEST_F(CommunityGTest, testParallelLeiden) {
    METISGraphReader reader;
    Modularity modularity;
    Graph G = reader.read("input/caidaRouterLevel.graph");

    ParallelLeiden pl(G);
    pl.VECTOR_OVERSIZE = 1;
    pl.run();
    Partition zeta = pl.getPartition();

    DEBUG("number of clusters: ", zeta.numberOfSubsets());
    DEBUG("modularity: ", modularity.getQuality(zeta, G));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta));

    ParallelLeiden plnr(G, 3, false);
    plnr.run();
    Partition zeta2 = plnr.getPartition();

    DEBUG("number of clusters: ", zeta2.numberOfSubsets());
    DEBUG("modularity: ", modularity.getQuality(zeta2, G));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta2));
}

TEST_F(CommunityGTest, testDeletedNodesPLM) {
    METISGraphReader reader;
    Modularity modularity;
    Graph G = reader.read("input/PGPgiantcompo.graph");

    G.forNeighborsOf(10, [&](node v) { G.removeEdge(10, v); });

    G.removeNode(10);

    PLM plm(G, false, 1.0);
    plm.run();
    Partition zeta = plm.getPartition();

    DEBUG("number of clusters: ", zeta.numberOfSubsets());
    DEBUG("modularity: ", modularity.getQuality(zeta, G));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta));

    PLM plmr(G, true, 1.0);
    plmr.run();
    Partition zeta2 = plmr.getPartition();

    DEBUG("number of clusters: ", zeta2.numberOfSubsets());
    DEBUG("modularity: ", modularity.getQuality(zeta2, G));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, zeta2));
}

TEST_F(CommunityGTest, testModularity) {

    count n = 100;

    DEBUG("testing modularity on clustering of complete graph with ", n, " nodes");

    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });
    DEBUG("total edge weight: ", G.totalEdgeWeight());

    ClusteringGenerator clusteringGenerator;

    Partition singleton = clusteringGenerator.makeSingletonClustering(G);
    Partition one = clusteringGenerator.makeOneClustering(G);

    Modularity modularity;

    DEBUG("calculating modularity for singleton clustering");
    double modSingleton = modularity.getQuality(singleton, G);

    DEBUG("calculating modularity for 1-clustering");
    double modOne = modularity.getQuality(one, G);

    DEBUG("mod(singleton-clustering) = ", modSingleton);
    DEBUG("mod(1-clustering) = ", modOne);

    EXPECT_EQ(0.0, modOne) << "1-clustering should have modularity of 0.0";
    EXPECT_GE(0.0, modSingleton) << "singleton clustering should have modularity less than 0.0";
}

TEST_F(CommunityGTest, testDirectedModularity) {
    Graph G(4, true, true);
    G.addEdge(0, 0, 1);
    G.addEdge(0, 1, 2);
    G.addEdge(1, 2, 3);
    G.addEdge(2, 1, 1);
    Partition zeta(4);
    zeta.allToSingletons();
    zeta.moveToSubset(0, 1);

    // Communities {0, 1} and {2} have (out, in) volumes (6, 4) and (1, 3); m = 7.
    Modularity modularity;
    EXPECT_NEAR(modularity.getQuality(zeta, G), 3.0 / 7 - 27.0 / 49, 1e-14);
    zeta.moveToSubset(0, 2);
    EXPECT_NEAR(modularity.getQuality(zeta, G), 0.0, 1e-14);
}

TEST_F(CommunityGTest, testCoverage) {

    count n = 100;

    DEBUG("testing coverage on clustering of complete graph with ", n, " nodes");

    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    ClusteringGenerator clusteringGenerator;

    Partition singleton = clusteringGenerator.makeSingletonClustering(G);
    Partition one = clusteringGenerator.makeOneClustering(G);

    Coverage coverage;

    DEBUG("calculating coverage for singleton clustering");
    double covSingleton = coverage.getQuality(singleton, G);

    DEBUG("calculating coverage for 1-clustering");
    double covOne = coverage.getQuality(one, G);

    DEBUG("mod(singleton-clustering) = ", covSingleton);
    DEBUG("mod(1-clustering) = ", covOne);

    EXPECT_EQ(1.0, covOne) << "1-clustering should have coverage of 1.0";
    EXPECT_GE(0.0, covSingleton) << "singleton clustering should have coverage of 0.0";
}

// TODO necessary testcase? move equals to some class ?
TEST_F(CommunityGTest, testClusteringEquality) {
    count n = 100;

    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    ClusteringGenerator clusteringGen;
    Partition one1 = clusteringGen.makeOneClustering(G);
    Partition one2 = clusteringGen.makeOneClustering(G);

    EXPECT_TRUE(GraphClusteringTools::equalClusterings(one1, one2, G))
        << "two 1-clusterings of G should be equal";

    Partition singleton1 = clusteringGen.makeSingletonClustering(G);
    Partition singleton2 = clusteringGen.makeSingletonClustering(G);

    EXPECT_TRUE(GraphClusteringTools::equalClusterings(singleton1, singleton2, G))
        << "two singleton clusterings of G should be equal";
}

TEST_F(CommunityGTest, testEdgeCutMeasure) {
    /* Graph:
        0    3
         \  / \
          2    5
         /  \ /
        1    4
     */
    count n = 6;
    Graph G(n);

    G.addEdge(0, 2);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(2, 4);
    G.addEdge(3, 5);
    G.addEdge(4, 5);

    Partition part(n);
    part[0] = 0;
    part[1] = 0;
    part[2] = 0;
    part[3] = 1;
    part[4] = 2;
    part[5] = 1;

    EdgeCut ec;
    edgeweight cut = ec.getQuality(part, G);
    EXPECT_EQ(cut, 3);
}

TEST_F(CommunityGTest, testJaccardMeasure) {
    count n = 100;
    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    ClusteringGenerator clusteringGen;
    Partition singleton = clusteringGen.makeSingletonClustering(G);
    Partition random = clusteringGen.makeRandomClustering(G, 10);

    JaccardMeasure jaccard;
    double j = jaccard.getDissimilarity(G, singleton, random);

    EXPECT_EQ(1.0, j)
        << "The singleton clustering and any other clustering compare with a dissimilarity of 1.0";
}

TEST_F(CommunityGTest, testNodeStructuralRandMeasure) {
    count n = 100;
    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    ClusteringGenerator clusteringGen;
    Partition one1 = clusteringGen.makeOneClustering(G);
    Partition one2 = clusteringGen.makeOneClustering(G);

    NodeStructuralRandMeasure rand;
    double r = rand.getDissimilarity(G, one1, one2);

    EXPECT_EQ(0.0, r) << "Identical clusterings should compare with a dissimilarity of 0.0";
}

TEST_F(CommunityGTest, testNodeStructuralRandMeasureSingleNode) {
    // For n <= 1 the divisor n * (n - 1) is 0: master produced NaN (and fired an
    // assertion in debug builds).
    Graph G(1);
    ClusteringGenerator clusteringGen;
    Partition one = clusteringGen.makeOneClustering(G);

    NodeStructuralRandMeasure rand;
    EXPECT_EQ(0.0, rand.getDissimilarity(G, one, one));
}

TEST_F(CommunityGTest, testGraphStructuralRandMeasure) {
    count n = 100;
    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    ClusteringGenerator clusteringGen;
    Partition one1 = clusteringGen.makeOneClustering(G);
    Partition one2 = clusteringGen.makeOneClustering(G);

    GraphStructuralRandMeasure rand;
    double r = rand.getDissimilarity(G, one1, one2);

    EXPECT_NEAR(0.0, r, 1e-15)
        << "Identical clusterings should compare with a dissimilarity of 0.0";
}

TEST_F(CommunityGTest, testNMIDistance) {
    // two 1-clusterings should have NMID = 0 because H is 0
    Graph G(1000);

    ClusteringGenerator clustGen;
    Partition one1 = clustGen.makeOneClustering(G);
    Partition one2 = clustGen.makeOneClustering(G);

    NMIDistance NMID;
    double distOne = NMID.getDissimilarity(G, one1, one2);

    DEBUG("NMID for two 1-clusterings: ", distOne);
    EXPECT_TRUE(Aux::NumericTools::equal(0.0, distOne))
        << "NMID of two 1-clusterings should be 0.0";

    Partition singleton1 = clustGen.makeSingletonClustering(G);
    Partition singleton2 = clustGen.makeSingletonClustering(G);

    double distSingleton = NMID.getDissimilarity(G, singleton1, singleton2);
    DEBUG("NMID for two singleton clusterings: ", distSingleton);

    EXPECT_TRUE(Aux::NumericTools::equal(0.0, distSingleton))
        << "NMID of two identical singleton clusterings should be 0.0";

    Partition continuous1 = clustGen.makeContinuousBalancedClustering(G, 40);
    Partition continuous2 = clustGen.makeContinuousBalancedClustering(G, 70);

    double distContinuous = NMID.getDissimilarity(G, continuous1, continuous2);
    DEBUG("NMID for two continuous clusterings: ", distContinuous);
    tlx::unused(distContinuous);

    Partition smallClusters = clustGen.makeContinuousBalancedClustering(G, 300);
    double distSingleIntersection = NMID.getDissimilarity(G, singleton1, smallClusters);
    EXPECT_LE(0.0, distSingleIntersection) << "NMID always needs to be 0 or positive";
}

TEST_F(CommunityGTest, testSampledRandMeasures) {
    count n = 42;
    // make complete graph
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });
    ClusteringGenerator clusteringGenerator;
    Partition one = clusteringGenerator.makeOneClustering(G);
    Partition singleton = clusteringGenerator.makeSingletonClustering(G);
    SampledNodeStructuralRandMeasure nRand(20);
    SampledGraphStructuralRandMeasure gRand(20);
    ASSERT_EQ(nRand.getDissimilarity(G, one, singleton), gRand.getDissimilarity(G, one, singleton));
}

TEST_F(CommunityGTest, debugParallelAgglomerativeAndPLM) {
    METISGraphReader reader;
    Graph jazz = reader.read("input/jazz.graph");
    Graph blog = reader.read("input/polblogs.graph");
    // FIXME: implementation of ParallelAgglomerativeClusterer needs overhaul
    Modularity modularity;
    ParallelAgglomerativeClusterer aggl(jazz);
    PLM louvain(jazz);
    // *** jazz graph
    // parallel agglomerative
    aggl.run();
    Partition clustering = aggl.getPartition();
    INFO("Match-AGGL number of jazz clusters: ", clustering.numberOfSubsets());
    INFO("Match-AGGL modularity jazz graph:   ", modularity.getQuality(clustering, jazz));

    // Louvain
    louvain.run();
    clustering = louvain.getPartition();
    INFO("Louvain number of jazz clusters: ", clustering.numberOfSubsets());
    INFO("Louvain modularity jazz graph:   ", modularity.getQuality(clustering, jazz));

    // *** blog graph
    ParallelAgglomerativeClusterer aggl2(jazz);
    PLM louvain2(jazz);
    // parallel agglomerative
    aggl2.run();
    clustering = aggl2.getPartition();
    INFO("Match-AGGL number of blog clusters: ", clustering.numberOfSubsets());
    INFO("Match-AGGL modularity blog graph:   ", modularity.getQuality(clustering, blog));

    // Louvain
    louvain2.run();
    clustering = louvain2.getPartition();
    INFO("Louvain number of blog clusters: ", clustering.numberOfSubsets());
    INFO("Louvain modularity blog graph:   ", modularity.getQuality(clustering, blog));
}

TEST_F(CommunityGTest, testClusteringIntersection) {
    PartitionIntersection intersection;
    // make complete graph
    count n = 1200;
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    ClusteringGenerator clusteringGenerator;
    Partition twelve = clusteringGenerator.makeContinuousBalancedClustering(G, 12);
    Partition singleton = clusteringGenerator.makeSingletonClustering(G);
    Partition eight = clusteringGenerator.makeContinuousBalancedClustering(G, 8);
    EXPECT_TRUE(
        GraphClusteringTools::equalClusterings(twelve, intersection.calculate(twelve, twelve), G))
        << "Intersection of itself does not modify the clustering";
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(
        singleton, intersection.calculate(twelve, singleton), G))
        << "Intersection of singleton with any clustering is the singleton clustering";
    Partition sixteen = intersection.calculate(twelve, eight);
    EXPECT_EQ(16u, sixteen.numberOfSubsets());
    auto clusterSizes = sixteen.subsetSizeMap();
    size_t i = 0;
    for (auto size : clusterSizes) {
        if (i % 4 == 0 || i % 4 == 3) {
            EXPECT_EQ(100u, size.second) << "cluster size pattern is not 100 | 50 | 50 | 100 | 100 "
                                            "| 50 | 50 | 100 | 100 | ... | 50 | 50 | 100";
        } else {
            EXPECT_EQ(50u, size.second) << "cluster size pattern is not 100 | 50 | 50 | 100 | 100 "
                                           "| 50 | 50 | 100 | 100 | ... | 50 | 50 | 100";
        }
        ++i;
    }
}

TEST_F(CommunityGTest, testMakeNoncontinuousClustering) {
    ClusteringGenerator generator;
    // make complete graph
    count n = 100;
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });

    Partition con = generator.makeContinuousBalancedClustering(G, 10);
    Partition nonCon = generator.makeNoncontinuousBalancedClustering(G, 10);
    PartitionIntersection intersection;

    JaccardMeasure jaccard;

    EXPECT_EQ(1, jaccard.getDissimilarity(G, con, nonCon))
        << "The Jaccard distance of a clustering with its complementary clustering should be 1";
    EXPECT_TRUE(GraphClusteringTools::isSingletonClustering(G, intersection.calculate(con, nonCon)))
        << "The intersection of a clustering with its complementary clustering should be the "
           "singleton clustering";
}

TEST_F(CommunityGTest, testHubDominance) {
    ClusteringGenerator generator;

    // make complete graph
    count n = 100;
    Graph G = Graph(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });
    Partition con = generator.makeContinuousBalancedClustering(G, 10);

    HubDominance hub;

    EXPECT_EQ(1u, hub.getQuality(con, G)) << "In complete graphs, the hub dominance is always 1";

    G = Graph(100);
    EXPECT_EQ(0u, hub.getQuality(con, G))
        << "In graphs without nodes, the hub dominance is always 0";

    for (node v = 1; v < 4; ++v) {
        G.addEdge(0, v);
    }

    EXPECT_LT(0, hub.getQuality(con, G))
        << "In graphs with internal edges, the hub dominance must be > 0";

    EXPECT_DOUBLE_EQ(3.0 / 9.0 * 1.0 / 10.0, hub.getQuality(con, G))
        << "In this case, in one of ten equally-sized clusters a node has 3 of 9 possible "
           "neighbors.";

    Cover cov(con);

    EXPECT_DOUBLE_EQ(3.0 / 9.0 * 1.0 / 10.0, hub.getQuality(cov, G))
        << "The Cover should have the same hub dominance as the equivalent partition";

    index newS = cov.upperBound();
    cov.setUpperBound(newS + 1);

    for (node u = 0; u < 10; ++u) {
        cov.addToSubset(newS, u);
    }

    EXPECT_DOUBLE_EQ(3.0 / 9.0 * 2.0 / 11.0, hub.getQuality(cov, G))
        << "Duplicated subsets in covers count twice for the hub dominance";

    con = generator.makeSingletonClustering(G);

    EXPECT_EQ(1u, hub.getQuality(con, G))
        << "The singleton partition has hub dominance 1 by definition.";

    cov = Cover(con);

    EXPECT_EQ(1u, hub.getQuality(con, G))
        << "The singleton cover has hub dominance 1 by definition.";
}

TEST_F(CommunityGTest, testIntrapartitionDensity) {
    Aux::Random::setSeed(42, false);
    ClusteringGenerator generator;
    count n = 100;
    Graph G(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });
    Partition con(generator.makeContinuousBalancedClustering(G, 10));

    IntrapartitionDensity den(G, con);
    den.run();

    EXPECT_DOUBLE_EQ(1.0, den.getUnweightedAverage());
    EXPECT_DOUBLE_EQ(1.0, den.getMinimumValue());
    EXPECT_DOUBLE_EQ(1.0, den.getGlobal());

    G = Graph(100);

    den.run();

    EXPECT_DOUBLE_EQ(0.0, den.getUnweightedAverage());
    EXPECT_DOUBLE_EQ(0.0, den.getMinimumValue());
    EXPECT_DOUBLE_EQ(0.0, den.getGlobal());

    ClusteredRandomGraphGenerator gen(100, 2, 0.1, 0.02);
    G = gen.generate();
    auto P = gen.getCommunities();

    IntrapartitionDensity den2(G, P);
    den2.run();

    EXPECT_GT(1.0, den2.getUnweightedAverage());
    EXPECT_LT(0.0, den2.getUnweightedAverage());
    EXPECT_GT(1.0, den2.getMinimumValue());
    EXPECT_LT(0.0, den2.getMinimumValue());
    EXPECT_GT(1.0, den2.getGlobal());
    EXPECT_LT(0.0, den2.getGlobal());

    EXPECT_PRED_FORMAT2(::testing::DoubleLE, den.getMinimumValue(), den.getUnweightedAverage());
}

TEST_F(CommunityGTest, testPartitionFragmentation) {
    ClusteringGenerator generator;
    count n = 100;
    Graph G(n);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });
    Partition con(generator.makeContinuousBalancedClustering(G, 10));

    PartitionFragmentation frag1(G, con);
    frag1.run();
    EXPECT_EQ(0, frag1.getMaximumValue());
    EXPECT_EQ(0, frag1.getUnweightedAverage());
    EXPECT_EQ(0, frag1.getWeightedAverage());

    G = Graph(100);
    PartitionFragmentation frag2(G, con);
    frag2.run();
    EXPECT_DOUBLE_EQ(0.9, frag2.getMaximumValue());
    EXPECT_DOUBLE_EQ(0.9, frag2.getUnweightedAverage());
    EXPECT_DOUBLE_EQ(0.9, frag2.getWeightedAverage());

    con.setUpperBound(con.upperBound() + 1);
    G.forNodes([&](node u) { con[u] += 1; });

    frag2.run();

    EXPECT_DOUBLE_EQ(0.9, frag2.getMaximumValue());
    EXPECT_DOUBLE_EQ(0.9, frag2.getUnweightedAverage());
    EXPECT_DOUBLE_EQ(0.9, frag2.getWeightedAverage());

    PartitionFragmentation frag3(G, con);
    frag3.run();
    EXPECT_DOUBLE_EQ(0.9, frag3.getMaximumValue());
    EXPECT_DOUBLE_EQ(0.9, frag3.getUnweightedAverage());
    EXPECT_DOUBLE_EQ(0.9, frag3.getWeightedAverage());
}

TEST_F(CommunityGTest, testCoverHubDominanceConstructor) {
    // constructors and run() are being tested in testHubDominance
    Graph G(100);
    G.forNodePairs([&](node u, node v) { G.addEdge(u, v); });
    Partition con = ClusteringGenerator{}.makeContinuousBalancedClustering(G, 10);
    Cover cov(con);
    CoverHubDominance chd(G, cov);
    EXPECT_FALSE(chd.isSmallBetter());
}

TEST_F(CommunityGTest, testCoverF1Similarity) {
    count n = 20;
    Graph G(n);

    Cover C(n);
    C.setUpperBound(3);
    Cover ref(n);
    ref.setUpperBound(3);

    // 0: perfect overlap
    for (node u = 0; u < 10; ++u) {
        C.addToSubset(0, u);
        ref.addToSubset(1, u);
    }

    for (node u = 0; u < 11; ++u) {
        ref.addToSubset(0, u);
    }

    // 1: two node overlap with 0, one node overlap with 1
    for (node u = 9; u < 19; ++u) {
        C.addToSubset(1, u);
    }

    // 2: no overlap
    for (node u = 11; u < 20; ++u) {
        C.addToSubset(2, u);
    }
    CoverF1Similarity sim(G, C, ref);
    sim.run();
    EXPECT_DOUBLE_EQ(1.0, sim.getMaximumValue());
    EXPECT_DOUBLE_EQ(0.0, sim.getMinimumValue());
    EXPECT_DOUBLE_EQ(1.0, sim.getValue(0));
    const double pre = 2.0 / 11.0;
    const double re = 2.0 / 10.0;
    const double f1 = 2.0 * (pre * re) / (pre + re);
    EXPECT_THAT(sim.getValues(), ::testing::ElementsAre(1.0, f1, 0.0));
    EXPECT_DOUBLE_EQ(f1, sim.getValue(1));
    EXPECT_DOUBLE_EQ(0.0, sim.getValue(2));
    EXPECT_DOUBLE_EQ((1.0 + f1) / 3.0, sim.getUnweightedAverage());
    EXPECT_DOUBLE_EQ((1.0 * 10.0 + f1 * 10.0) / 29.0, sim.getWeightedAverage());
    EXPECT_FALSE(sim.isSmallBetter());
}

TEST_F(CommunityGTest, testOverlappingNMIDistance) {
    auto toCover = [](std::vector<std::vector<node>> X, count n) -> Cover {
        Cover cover(n);
        cover.setUpperBound(X.size());
        for (index i = 0; i < X.size(); ++i)
            for (auto u : X[i])
                cover.addToSubset(i, u);
        return cover;
    };

    {
        auto distance = OverlappingNMIDistance();
        count n = 2;
        auto A = toCover({{0, 1}, {0}}, n);
        auto B = toCover({{0}}, n);

        auto value1 = distance.getDissimilarity(Graph(n), A, B);
        auto value2 = distance.getDissimilarity(Graph(n), B, A);
        EXPECT_DOUBLE_EQ(value1, 0.0);
        EXPECT_DOUBLE_EQ(value2, 0.0);
    }

    {
        auto distance = OverlappingNMIDistance();
        count n = 2;
        auto A = toCover({{0, 1}, {0}}, n);
        auto B = toCover({{0}, {1}}, n);

        auto value1 = distance.getDissimilarity(Graph(n), A, B);
        auto value2 = distance.getDissimilarity(Graph(n), B, A);
        EXPECT_DOUBLE_EQ(value1, 0.5);
        EXPECT_DOUBLE_EQ(value2, 0.5);
    }

    {
        auto distance = OverlappingNMIDistance();
        count n = 2;
        auto A = toCover({{0, 1}}, n);
        auto B = toCover({{0}, {1}}, n);

        auto value1 = distance.getDissimilarity(Graph(n), A, B);
        auto value2 = distance.getDissimilarity(Graph(n), B, A);
        EXPECT_DOUBLE_EQ(value1, 1.0);
        EXPECT_DOUBLE_EQ(value2, 1.0);
    }

    {
        auto distance = OverlappingNMIDistance();
        count n = 2;
        auto A = toCover({{0, 1}, {0}, {0}, {0}}, n);
        auto B = toCover({{0}}, n);

        auto value1 = distance.getDissimilarity(Graph(n), A, B);
        auto value2 = distance.getDissimilarity(Graph(n), B, A);
        EXPECT_DOUBLE_EQ(value1, 1.0 / 3.0);
        EXPECT_DOUBLE_EQ(value2, 1.0 / 3.0);
    }

    {
        using N = OverlappingNMIDistance::Normalization;
        auto distanceMin = OverlappingNMIDistance(N::MIN);
        auto distanceGeometric = OverlappingNMIDistance(N::GEOMETRIC_MEAN);
        auto distanceArithmetic = OverlappingNMIDistance(N::ARITHMETIC_MEAN);
        auto distanceMax = OverlappingNMIDistance(N::MAX);
        auto distanceJointEntropy = OverlappingNMIDistance(N::JOINT_ENTROPY);
        count n = 100;
        std::vector<std::vector<node>> full;
        for (index i = 0; i < 10; ++i) {
            std::vector<node> cluster;
            for (node u = i * 10; u < (i + 1) * 10; ++u) {
                cluster.push_back(u);
            }
            full.push_back(cluster);
        }

        auto fullCover = toCover(full, n);
        for (index i = 0; i <= 10; ++i) {
            auto partialCover =
                toCover(std::vector<std::vector<node>>(full.begin(), full.begin() + i), n);

            auto valueMin = distanceMin.getDissimilarity(Graph(n), partialCover, fullCover);
            auto valueGeometric =
                distanceGeometric.getDissimilarity(Graph(n), partialCover, fullCover);
            auto valueArithmetic =
                distanceArithmetic.getDissimilarity(Graph(n), partialCover, fullCover);
            auto valueMax = distanceMax.getDissimilarity(Graph(n), partialCover, fullCover);
            auto valueJointEntropy =
                distanceJointEntropy.getDissimilarity(Graph(n), partialCover, fullCover);

            EXPECT_NEAR(valueMin, i == 0 ? 1.0 : 0.0, 1e-10);
            EXPECT_NEAR(valueMax, 1.0 - i / 10.0, 1e-10);

            EXPECT_LE(valueMin, valueGeometric);
            EXPECT_LE(valueGeometric, valueArithmetic);
            EXPECT_LE(valueArithmetic, valueMax);
            EXPECT_LE(valueMax, valueJointEntropy);
        }
    }

    {
        auto distance = OverlappingNMIDistance();
        count n1 = 10;
        count n2 = 20;
        auto G1 = Graph(n1);
        auto cover1 = toCover({}, n1);
        auto cover2 = toCover({}, n2);
        EXPECT_NO_THROW(distance.getDissimilarity(G1, cover1, cover1));
        EXPECT_THROW(distance.getDissimilarity(G1, cover1, cover2), std::invalid_argument);
        EXPECT_THROW(distance.getDissimilarity(G1, cover2, cover1), std::invalid_argument);
        EXPECT_THROW(distance.getDissimilarity(G1, cover2, cover2), std::invalid_argument);
    }
}

TEST_F(CommunityGTest, testLFM) {
    // Disable and later restore parallelism as LFR is not deterministic otherwise
    int numThreads = Aux::getMaxNumberOfThreads();
    Aux::setNumberOfThreads(1);
    Aux::Random::setSeed(42, false);

    LFRGenerator lfr(1000);
    lfr.generatePowerlawDegreeSequence(20, 50, -2);
    lfr.generatePowerlawCommunitySizeSequence(20, 100, -1);
    lfr.setMu(0.2);
    lfr.run();

    Graph G = lfr.getGraph();
    Cover C(lfr.getPartition());

    LocalTightnessExpansion scd(G);
    LFM lfm(G, scd);
    lfm.run();
    Cover lfm_cover = lfm.getCover();

    CoverF1Similarity sim(G, C, lfm_cover);
    sim.run();

    EXPECT_GE(sim.getWeightedAverage(), 0.9);

    CoverF1Similarity sim_rev(G, lfm_cover, C);
    sim_rev.run();

    EXPECT_GE(sim_rev.getWeightedAverage(), 0.9);

    for (node u = 0; u < 1000; ++u) {
        EXPECT_TRUE(lfm_cover.contains(u));
    }

    Aux::setNumberOfThreads(numThreads);
}

} /* namespace NetworKit */
