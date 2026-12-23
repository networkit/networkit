/*
 * CommunityGTest.cpp
 *
 *  Created on: 27.02.2014
 *      Author: cls
 */

#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/NumericTools.hpp>
#include <networkit/auxiliary/Parallelism.hpp>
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
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/overlap/HashingOverlapper.hpp>
#include <networkit/scd/LocalTightnessExpansion.hpp>
#include <networkit/structures/Partition.hpp>

#include <tlx/unused.hpp>

namespace NetworKit {

using ::testing::HasSubstr;
using ::testing::ThrowsMessage;

class CommunityGTest : public testing::Test {};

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

TEST_F(CommunityGTest, testGetImbalanceEmptyPartition) {
    // A partition without subsets made getImbalance dereference std::max_element's
    // end() iterator on an empty vector and crash.
    const Partition zeta(4);
    const Graph G(4);
    const auto throwsNoSubsets =
        testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("Partition has no subsets"));
    EXPECT_THAT([&]() -> void { GraphClusteringTools::getImbalance(zeta); }, throwsNoSubsets);
    EXPECT_THAT([&]() -> void { GraphClusteringTools::getImbalance(zeta, G); }, throwsNoSubsets);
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

TEST_F(CommunityGTest, testParallelLeidenUntilStable) {
    // One Leiden iteration is not enough on this graph; -1 iterates until modularity is stable.
    // Single thread so the result is deterministic.
    Aux::setNumberOfThreads(1);
    const std::vector<std::pair<node, node>> edges = {
        {3, 0},   {4, 0},  {4, 1},   {6, 3},   {6, 5},   {7, 0},   {7, 6},   {8, 3},
        {8, 4},   {8, 7},  {9, 1},   {9, 2},   {9, 8},   {10, 4},  {11, 3},  {11, 6},
        {11, 10}, {12, 4}, {13, 1},  {13, 6},  {13, 12}, {14, 10}, {14, 12}, {14, 13},
        {15, 4},  {15, 7}, {15, 10}, {15, 11}, {16, 2},  {16, 6},  {16, 8},  {16, 13}};
    Graph G(17);
    for (const auto &e : edges)
        G.addEdge(e.first, e.second);

    ParallelLeiden fixed(G, 1, false);
    fixed.run();
    ParallelLeiden stable(G, -1, false);
    stable.run();

    EXPECT_EQ(fixed.getPartition().getVector(),
              (std::vector<index>{0, 1, 1, 0, 2, 0, 0, 0, 1, 1, 2, 2, 3, 3, 3, 2, 1}));
    EXPECT_EQ(stable.getPartition().getVector(),
              (std::vector<index>{0, 1, 2, 0, 3, 0, 0, 0, 2, 2, 3, 3, 1, 1, 1, 3, 2}));

    Modularity modularity;
    EXPECT_GT(modularity.getQuality(stable.getPartition(), G),
              modularity.getQuality(fixed.getPartition(), G));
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

TEST_F(CommunityGTest, testCoverageUnassignedPartition) {
    Graph G(5);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    Coverage coverage;

    const auto throwsUnassigned = testing::ThrowsMessage<std::invalid_argument>(
        testing::HasSubstr("do not assign all nodes"));

    // Unassigned elements made the intra-cluster accumulation write far out of bounds
    // (index::none == numeric_limits<index>::max()).
    const Partition empty(G.upperNodeIdBound());
    EXPECT_THAT([&]() -> void { coverage.getQuality(empty, G); }, throwsUnassigned);

    Partition partial(G.upperNodeIdBound());
    partial[0] = 0;
    partial[1] = 0;
    partial[2] = 0;
    EXPECT_THAT([&]() -> void { coverage.getQuality(partial, G); }, throwsUnassigned);
    // Modularity computes the coverage first, so it rejects the partition too.
    Modularity modularity;
    EXPECT_THAT([&]() -> void { modularity.getQuality(partial, G); }, throwsUnassigned);

    // operator[] does not update the upper bound, so subset 3 is out of range.
    Partition staleUpperBound(G.upperNodeIdBound());
    staleUpperBound.allToOnePartition();
    staleUpperBound[4] = 3;
    EXPECT_THAT([&]() -> void { coverage.getQuality(staleUpperBound, G); },
                testing::ThrowsMessage<std::invalid_argument>(testing::HasSubstr("upper bound")));

    // complete partitions still work
    ClusteringGenerator clusteringGenerator;
    EXPECT_DOUBLE_EQ(1.0, coverage.getQuality(clusteringGenerator.makeOneClustering(G), G));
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

TEST_F(CommunityGTest, testJaccardMeasureUnassignedPartition) {
    // Partitions with unassigned nodes used to index the size vectors with
    // index::none (assert in debug, out-of-bounds write in release).
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(2, 3);

    Partition all = ClusteringGenerator().makeSingletonClustering(G);

    Partition partial(4);
    partial.addToSubset(0, 0);
    partial.addToSubset(0, 1);
    partial.addToSubset(0, 2); // node 3 stays unassigned

    JaccardMeasure jaccard;
    const auto throwsUnassigned =
        testing::ThrowsMessage<std::invalid_argument>(testing::HasSubstr("assign all nodes"));
    EXPECT_THAT([&]() -> void { jaccard.getDissimilarity(G, all, partial); }, throwsUnassigned);
    EXPECT_THAT([&]() -> void { jaccard.getDissimilarity(G, partial, all); }, throwsUnassigned);

    partial.setUpperBound(2);
    partial.addToSubset(1, 3);
    EXPECT_NO_THROW(jaccard.getDissimilarity(G, all, partial));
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

TEST_F(CommunityGTest, testNMIDistanceEmptyGraph) {
    // n == 0: the cluster probabilities are 0/0 (NaN) and the entropy asserts fire.
    Graph G(0);
    Partition zeta(0);
    Partition eta(0);
    EXPECT_DOUBLE_EQ(0.0, NMIDistance().getDissimilarity(G, zeta, eta));

    // Unassigned elements have id index::none, which indexes size_* out of bounds in
    // NDEBUG builds.
    Graph G3(3);
    Partition incomplete(3);
    incomplete.addToSubset(0, 0);
    EXPECT_THAT([&]() -> void { NMIDistance().getDissimilarity(G3, incomplete, incomplete); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("do not assign all nodes")));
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

TEST_F(CommunityGTest, testIntrapartitionDensitySingletons) {
    // No cluster has a possible intra-cluster edge, so every cluster counts as fully dense.
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    ClusteringGenerator clusteringGen;
    Partition singletons = clusteringGen.makeSingletonClustering(G);
    IntrapartitionDensity den(G, singletons);
    den.run();
    EXPECT_DOUBLE_EQ(1.0, den.getGlobal());
    EXPECT_DOUBLE_EQ(1.0, den.getUnweightedAverage());
}

TEST_F(CommunityGTest, testIntrapartitionDensityRejectsUnassignedNodes) {
    Graph G(3);
    G.addEdge(0, 1);
    G.addEdge(1, 2);
    Partition P(3);
    P.addToSubset(0, 0);
    P.addToSubset(0, 2);
    IntrapartitionDensity den(G, P);
    EXPECT_THAT([&]() -> void { den.run(); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("must assign all nodes")));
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

TEST_F(CommunityGTest, testCommunicationGraphWithNoneNodes) {
    Partition zeta(std::vector<index>{0, none, none, 1});
    // non-contiguous subset ids, communicationGraph must have two live nodes with ids 5 and 9
    Partition sparse(std::vector<index>{5, none, none, 9});
    // correct length, all elements assigned
    Partition full(std::vector<index>{0, 0, 1, 2});
    // longer than the graph, holey only past the graph, results must be the same as full
    Partition holeyPastGraph(std::vector<index>{0, 0, 1, 2, none, none, 3, 4});
    // correct length, all elements unassigned
    Partition allNone(std::vector<index>{none, none, none, none});
    // empty partition
    Partition emptyPartition(0);

    // unweighted
    Graph emptyG(0);
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(0, 3);
    G.addEdge(1, 2);
    G.addEdge(2, 3);

    // same graph but weighted
    Graph emptyWeighted(0, true);
    Graph weighted(4, true);
    weighted.addEdge(0, 1, 0.5);
    weighted.addEdge(0, 3, 2.5);
    weighted.addEdge(1, 2, 3.0);
    weighted.addEdge(2, 3, 1.5);

    Graph cg = GraphClusteringTools::communicationGraph(G, zeta);
    EXPECT_EQ(cg.numberOfNodes(), 2);
    EXPECT_EQ(cg.numberOfEdges(), 1);
    EXPECT_TRUE(cg.hasNode(0));
    EXPECT_TRUE(cg.hasNode(1));
    EXPECT_DOUBLE_EQ(cg.weight(0, 1), 1.0);

    // a self-loop lies inside one subset, so the result does not change
    G.addEdge(0, 0);
    Graph cgSelfLoop = GraphClusteringTools::communicationGraph(G, zeta);
    EXPECT_EQ(cgSelfLoop.numberOfNodes(), 2);
    EXPECT_EQ(cgSelfLoop.numberOfEdges(), 1);
    EXPECT_DOUBLE_EQ(cgSelfLoop.weight(0, 1), 1.0);
    G.removeEdge(0, 0);

    Graph cgSparse = GraphClusteringTools::communicationGraph(G, sparse);
    EXPECT_EQ(cgSparse.numberOfNodes(), 2);
    EXPECT_EQ(cgSparse.numberOfEdges(), 1);
    EXPECT_FALSE(cgSparse.hasNode(0));
    EXPECT_FALSE(cgSparse.hasNode(1));
    EXPECT_TRUE(cgSparse.hasNode(5));
    EXPECT_TRUE(cgSparse.hasNode(9));
    EXPECT_DOUBLE_EQ(cgSparse.weight(5, 9), 1.0);

    // same structure and weight as for zeta, only the node ids differ
    EXPECT_EQ(cgSparse.numberOfNodes(), cg.numberOfNodes());
    EXPECT_EQ(cgSparse.numberOfEdges(), cg.numberOfEdges());
    EXPECT_DOUBLE_EQ(cgSparse.totalEdgeWeight(), cg.totalEdgeWeight());
    // the input partition is not renumbered
    EXPECT_EQ(sparse[0], 5);
    EXPECT_EQ(sparse[3], 9);

    Graph cgHoleyPastGraph = GraphClusteringTools::communicationGraph(G, holeyPastGraph);
    EXPECT_EQ(cgHoleyPastGraph.numberOfNodes(), 3);
    EXPECT_EQ(cgHoleyPastGraph.numberOfEdges(), 3);
    EXPECT_TRUE(cgHoleyPastGraph.hasNode(0));
    EXPECT_TRUE(cgHoleyPastGraph.hasNode(1));
    EXPECT_TRUE(cgHoleyPastGraph.hasNode(2));
    EXPECT_FALSE(cgHoleyPastGraph.hasNode(3));
    EXPECT_FALSE(cgHoleyPastGraph.hasNode(4));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.weight(0, 1), 1.0);
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.weight(0, 2), 1.0);
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.weight(1, 2), 1.0);

    // holey only past the graph must give the same edges and weights as full
    Graph cgFull = GraphClusteringTools::communicationGraph(G, full);
    EXPECT_EQ(cgHoleyPastGraph.numberOfNodes(), cgFull.numberOfNodes());
    EXPECT_EQ(cgHoleyPastGraph.numberOfEdges(), cgFull.numberOfEdges());
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.weight(0, 1), cgFull.weight(0, 1));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.weight(0, 2), cgFull.weight(0, 2));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.weight(1, 2), cgFull.weight(1, 2));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraph.totalEdgeWeight(), cgFull.totalEdgeWeight());

    // all nodes unassigned: no throw, every edge is ignored and the only subset slot is removed
    Graph cgAllNone = GraphClusteringTools::communicationGraph(G, allNone);
    EXPECT_EQ(cgAllNone.numberOfNodes(), 0);
    EXPECT_EQ(cgAllNone.numberOfEdges(), 0);

    // remove node 2: subset 1 has no live member left, so it is no node of the result
    G.removeNode(2);
    Graph cgRemoveNode = GraphClusteringTools::communicationGraph(G, full);
    EXPECT_EQ(cgRemoveNode.numberOfNodes(), 2);
    EXPECT_EQ(cgRemoveNode.numberOfEdges(), 1);
    EXPECT_TRUE(cgRemoveNode.hasNode(0));
    EXPECT_FALSE(cgRemoveNode.hasNode(1));
    EXPECT_TRUE(cgRemoveNode.hasNode(2));
    EXPECT_DOUBLE_EQ(cgRemoveNode.weight(0, 2), 1.0);

    // empty graph and empty partition give an empty communication graph
    Graph cgEmpty = GraphClusteringTools::communicationGraph(emptyG, emptyPartition);
    EXPECT_EQ(cgEmpty.numberOfNodes(), 0);
    EXPECT_EQ(cgEmpty.numberOfEdges(), 0);

    // same for weighted
    Graph cgWeighted = GraphClusteringTools::communicationGraph(weighted, zeta);
    EXPECT_EQ(cgWeighted.numberOfNodes(), 2);
    EXPECT_EQ(cgWeighted.numberOfEdges(), 1);
    EXPECT_TRUE(cgWeighted.hasNode(0));
    EXPECT_TRUE(cgWeighted.hasNode(1));
    EXPECT_DOUBLE_EQ(cgWeighted.weight(0, 1), 2.5);

    weighted.addEdge(0, 0, 4.0);
    Graph cgSelfLoopWeighted = GraphClusteringTools::communicationGraph(weighted, zeta);
    EXPECT_EQ(cgSelfLoopWeighted.numberOfNodes(), 2);
    EXPECT_EQ(cgSelfLoopWeighted.numberOfEdges(), 1);
    EXPECT_DOUBLE_EQ(cgSelfLoopWeighted.weight(0, 1), 2.5);
    weighted.removeEdge(0, 0);

    Graph cgSparseWeighted = GraphClusteringTools::communicationGraph(weighted, sparse);
    EXPECT_EQ(cgSparseWeighted.numberOfNodes(), 2);
    EXPECT_EQ(cgSparseWeighted.numberOfEdges(), 1);
    EXPECT_FALSE(cgSparseWeighted.hasNode(0));
    EXPECT_FALSE(cgSparseWeighted.hasNode(1));
    EXPECT_TRUE(cgSparseWeighted.hasNode(5));
    EXPECT_TRUE(cgSparseWeighted.hasNode(9));
    EXPECT_DOUBLE_EQ(cgSparseWeighted.weight(5, 9), 2.5);

    EXPECT_EQ(cgSparseWeighted.numberOfNodes(), cgWeighted.numberOfNodes());
    EXPECT_EQ(cgSparseWeighted.numberOfEdges(), cgWeighted.numberOfEdges());
    EXPECT_DOUBLE_EQ(cgSparseWeighted.totalEdgeWeight(), cgWeighted.totalEdgeWeight());
    EXPECT_EQ(sparse[0], 5);
    EXPECT_EQ(sparse[3], 9);

    Graph cgHoleyPastGraphWeighted =
        GraphClusteringTools::communicationGraph(weighted, holeyPastGraph);
    EXPECT_EQ(cgHoleyPastGraphWeighted.numberOfNodes(), 3);
    EXPECT_EQ(cgHoleyPastGraphWeighted.numberOfEdges(), 3);
    EXPECT_TRUE(cgHoleyPastGraphWeighted.hasNode(0));
    EXPECT_TRUE(cgHoleyPastGraphWeighted.hasNode(1));
    EXPECT_TRUE(cgHoleyPastGraphWeighted.hasNode(2));
    EXPECT_FALSE(cgHoleyPastGraphWeighted.hasNode(3));
    EXPECT_FALSE(cgHoleyPastGraphWeighted.hasNode(4));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.weight(0, 1), 3.0);
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.weight(0, 2), 2.5);
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.weight(1, 2), 1.5);

    Graph cgFullWeighted = GraphClusteringTools::communicationGraph(weighted, full);
    EXPECT_EQ(cgHoleyPastGraphWeighted.numberOfNodes(), cgFullWeighted.numberOfNodes());
    EXPECT_EQ(cgHoleyPastGraphWeighted.numberOfEdges(), cgFullWeighted.numberOfEdges());
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.weight(0, 1), cgFullWeighted.weight(0, 1));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.weight(0, 2), cgFullWeighted.weight(0, 2));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.weight(1, 2), cgFullWeighted.weight(1, 2));
    EXPECT_DOUBLE_EQ(cgHoleyPastGraphWeighted.totalEdgeWeight(), cgFullWeighted.totalEdgeWeight());

    Graph cgAllNoneWeighted = GraphClusteringTools::communicationGraph(weighted, allNone);
    EXPECT_EQ(cgAllNoneWeighted.numberOfNodes(), 0);
    EXPECT_EQ(cgAllNoneWeighted.numberOfEdges(), 0);

    weighted.removeNode(2);
    Graph cgRemoveNodeWeighted = GraphClusteringTools::communicationGraph(weighted, full);
    EXPECT_EQ(cgRemoveNodeWeighted.numberOfNodes(), 2);
    EXPECT_EQ(cgRemoveNodeWeighted.numberOfEdges(), 1);
    EXPECT_TRUE(cgRemoveNodeWeighted.hasNode(0));
    EXPECT_FALSE(cgRemoveNodeWeighted.hasNode(1));
    EXPECT_TRUE(cgRemoveNodeWeighted.hasNode(2));
    EXPECT_DOUBLE_EQ(cgRemoveNodeWeighted.weight(0, 2), 2.5);

    Graph cgEmptyWeighted = GraphClusteringTools::communicationGraph(emptyWeighted, emptyPartition);
    EXPECT_EQ(cgEmptyWeighted.numberOfNodes(), 0);
    EXPECT_EQ(cgEmptyWeighted.numberOfEdges(), 0);
}

TEST_F(CommunityGTest, testCommunicationGraphDirected) {
    // subsets of size 3, 1 and 2
    Partition full(std::vector<index>{0, 0, 0, 1, 2, 2});
    // same as full, but nodes 1 and 5 are unassigned
    Partition holey(std::vector<index>{0, none, 0, 1, 2, none});

    // all node pairs are connected in both directions
    Graph G(6, false, true);
    for (node u = 0; u < 6; ++u) {
        for (node v = 0; v < 6; ++v) {
            if (u != v)
                G.addEdge(u, v);
        }
    }

    // every node pair between two subsets counts twice, once per direction
    Graph cgFull = GraphClusteringTools::communicationGraph(G, full);
    EXPECT_FALSE(cgFull.isDirected());
    EXPECT_EQ(cgFull.numberOfNodes(), 3);
    EXPECT_EQ(cgFull.numberOfEdges(), 3);
    EXPECT_DOUBLE_EQ(cgFull.weight(0, 1), 6.0);
    EXPECT_DOUBLE_EQ(cgFull.weight(0, 2), 12.0);
    EXPECT_DOUBLE_EQ(cgFull.weight(1, 2), 4.0);

    // the subsets have 2, 1 and 1 assigned nodes left
    Graph cgHoley = GraphClusteringTools::communicationGraph(G, holey);
    EXPECT_FALSE(cgHoley.isDirected());
    EXPECT_EQ(cgHoley.numberOfNodes(), 3);
    EXPECT_EQ(cgHoley.numberOfEdges(), 3);
    EXPECT_DOUBLE_EQ(cgHoley.weight(0, 1), 4.0);
    EXPECT_DOUBLE_EQ(cgHoley.weight(0, 2), 4.0);
    EXPECT_DOUBLE_EQ(cgHoley.weight(1, 2), 2.0);
}

TEST_F(CommunityGTest, testCommunicationGraphMalformedInput) {

    Partition zeta(2);
    zeta.setUpperBound(1);
    zeta.addToSubset(0, 0);
    zeta.addToSubset(0, 1);

    Partition eta(3);
    eta.setUpperBound(2);
    eta.addToSubset(0, 0);
    eta.addToSubset(1, 2);

    // operator[] does not update the upper bound, so subset id 42 of nodes 1 and 3 is not below it
    Partition staleUpperBound(std::vector<index>{0, 0, 0, 0});
    staleUpperBound[1] = 42;
    staleUpperBound[3] = 42;

    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(2, 3);

    EXPECT_THAT([&]() -> void { GraphClusteringTools::communicationGraph(G, zeta); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Node 2 is not inside the partition")));

    // node 1 and 3 have subset id 42 which is not < zeta.upperBound()
    EXPECT_THAT([&]() -> void { GraphClusteringTools::communicationGraph(G, staleUpperBound); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Subset id of node 1 is not below zeta.upperBound()")));

    G.removeNode(1);

    // eta length now matches number of nodes in graph but node 3 not covered
    EXPECT_EQ(G.numberOfNodes(), eta.numberOfElements());
    EXPECT_THAT([&]() -> void { GraphClusteringTools::communicationGraph(G, eta); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Node 3 is not inside the partition")));

    G.removeNode(3);

    // eta now covers all nodes: nodes 0 and 2 are in different subsets, both edges were removed
    Graph cg = GraphClusteringTools::communicationGraph(G, eta);
    EXPECT_EQ(cg.numberOfNodes(), 2);
    EXPECT_EQ(cg.numberOfEdges(), 0);

    // node 1 and 3 were removed so communicationGraph(G, staleUpperBound) no longer throws
    Graph cgStale = GraphClusteringTools::communicationGraph(G, staleUpperBound);
    EXPECT_EQ(cgStale.numberOfNodes(), 1);
    EXPECT_TRUE(cgStale.hasNode(0));

    // same for weighted
    Graph weighted(4, true);
    weighted.addEdge(0, 1, 0.5);
    weighted.addEdge(2, 3, 1.5);

    EXPECT_THAT([&]() -> void { GraphClusteringTools::communicationGraph(weighted, zeta); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Node 2 is not inside the partition")));

    EXPECT_THAT(
        [&]() -> void { GraphClusteringTools::communicationGraph(weighted, staleUpperBound); },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Subset id of node 1 is not below zeta.upperBound()")));

    weighted.removeNode(1);

    EXPECT_EQ(weighted.numberOfNodes(), eta.numberOfElements());
    EXPECT_THAT([&]() -> void { GraphClusteringTools::communicationGraph(weighted, eta); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Node 3 is not inside the partition")));

    weighted.removeNode(3);

    Graph cgWeighted = GraphClusteringTools::communicationGraph(weighted, eta);
    EXPECT_EQ(cgWeighted.numberOfNodes(), 2);
    EXPECT_EQ(cgWeighted.numberOfEdges(), 0);

    Graph cgWeightedStale = GraphClusteringTools::communicationGraph(weighted, staleUpperBound);
    EXPECT_EQ(cgWeightedStale.numberOfNodes(), 1);
    EXPECT_TRUE(cgWeightedStale.hasNode(0));
}

TEST_F(CommunityGTest, testWeightedDegreeWithClusterEdgeCases) {
    Partition holey(std::vector<index>{0, none, none, 1});

    Partition full(std::vector<index>{0, 0, 1, 1});
    // longer than the graph, holey only past the graph, results must be the same as full
    Partition holeyPastGraph(std::vector<index>{0, 0, 1, 1, none, 2});

    Partition shortPartition(std::vector<index>{0, 0, 0});

    // unweighted
    Graph G(4);
    G.addEdge(0, 1);
    G.addEdge(0, 3);
    G.addEdge(1, 2);
    G.addEdge(2, 3);

    // node 3: neighbor 0 is in subset 0, neighbor 2 is unassigned and ignored
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, holey, 3, 0), 1.0);
    // node 2 has neighbors 1 (unassigned) and 3 (subset 1), so nothing counts for subset 0
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, holey, 2, 0), 0.0);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, holey, 2, none), 1.0);

    G.removeNode(1);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, holey, 2, none), 0.0);

    // shortPartition has as many entries as G has live nodes, but node 3 is past its end
    EXPECT_THAT(
        [&]() -> void { GraphClusteringTools::weightedDegreeWithCluster(G, shortPartition, 2, 0); },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 3 is not inside the partition")));

    // node 1 no longer in graph
    EXPECT_THAT([&]() -> void { GraphClusteringTools::weightedDegreeWithCluster(G, holey, 1, 0); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Node 1 is not in the graph")));

    // reverse G to original
    G.restoreNode(1);
    G.addEdge(0, 1);
    G.addEdge(1, 2);

    // node 42 not in graph
    EXPECT_THAT([&]() -> void { GraphClusteringTools::weightedDegreeWithCluster(G, full, 42, 0); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Node 42 is not in the graph")));

    // holeyPastGraph must give the same degrees as full for every node and cluster
    for (node u = 0; u < 4; ++u) {
        for (index cid : {index(0), index(1), none}) {
            EXPECT_DOUBLE_EQ(
                GraphClusteringTools::weightedDegreeWithCluster(G, holeyPastGraph, u, cid),
                GraphClusteringTools::weightedDegreeWithCluster(G, full, u, cid));
        }
    }

    // a self-loop at node 0 counts once, and only if cid is the subset of node 0
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, full, 0, 0), 1.0);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, full, 0, 1), 1.0);
    G.addEdge(0, 0);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, full, 0, 0), 2.0);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, full, 0, 1), 1.0);

    // short partition does not cover all nodes
    EXPECT_THAT(
        [&]() -> void { GraphClusteringTools::weightedDegreeWithCluster(G, shortPartition, 2, 0); },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 3 is not inside the partition")));

    G.removeNode(3);

    // short partition is now long enough after node 3 has been removed
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(G, shortPartition, 2, 0), 1.0);

    // empty graph: node 0 does not exist
    Graph emptyG(0);
    EXPECT_THAT(
        [&]() -> void {
            GraphClusteringTools::weightedDegreeWithCluster(emptyG, Partition(0), 0, 0);
        },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 0 is not in the graph")));

    // same for weighted
    Graph weighted(4, true);
    weighted.addEdge(0, 1, 0.5);
    weighted.addEdge(0, 3, 2.5);
    weighted.addEdge(1, 2, 3.0);
    weighted.addEdge(2, 3, 1.5);

    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, holey, 3, 0), 2.5);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, holey, 2, 0), 0.0);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, holey, 2, none),
                     3.0);

    weighted.removeNode(1);

    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, holey, 2, none),
                     0.0);
    EXPECT_THAT(
        [&]() -> void {
            GraphClusteringTools::weightedDegreeWithCluster(weighted, shortPartition, 2, 0);
        },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 3 is not inside the partition")));
    EXPECT_THAT(
        [&]() -> void { GraphClusteringTools::weightedDegreeWithCluster(weighted, holey, 1, 0); },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 1 is not in the graph")));

    weighted.restoreNode(1);
    weighted.addEdge(0, 1, 0.5);
    weighted.addEdge(1, 2, 3.0);

    EXPECT_THAT(
        [&]() -> void { GraphClusteringTools::weightedDegreeWithCluster(weighted, full, 42, 0); },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 42 is not in the graph")));

    for (node u = 0; u < 4; ++u) {
        for (index cid : {index(0), index(1), none}) {
            EXPECT_DOUBLE_EQ(
                GraphClusteringTools::weightedDegreeWithCluster(weighted, holeyPastGraph, u, cid),
                GraphClusteringTools::weightedDegreeWithCluster(weighted, full, u, cid));
        }
    }

    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, full, 0, 0), 0.5);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, full, 0, 1), 2.5);
    weighted.addEdge(0, 0, 4.0);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, full, 0, 0), 4.5);
    EXPECT_DOUBLE_EQ(GraphClusteringTools::weightedDegreeWithCluster(weighted, full, 0, 1), 2.5);

    EXPECT_THAT(
        [&]() -> void {
            GraphClusteringTools::weightedDegreeWithCluster(weighted, shortPartition, 2, 0);
        },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 3 is not inside the partition")));

    weighted.removeNode(3);

    EXPECT_DOUBLE_EQ(
        GraphClusteringTools::weightedDegreeWithCluster(weighted, shortPartition, 2, 0), 3.0);

    Graph emptyWeighted(0, true);
    EXPECT_THAT(
        [&]() -> void {
            GraphClusteringTools::weightedDegreeWithCluster(emptyWeighted, Partition(0), 0, 0);
        },
        testing::ThrowsMessage<std::invalid_argument>(
            testing::HasSubstr("Node 0 is not in the graph")));
}

TEST_F(CommunityGTest, testIsProperClusteringEdgeCases) {
    Graph G(3);

    // sanity check
    EXPECT_TRUE(
        GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, 1, 2})));
    EXPECT_FALSE(
        GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, none, 0})));

    // ignore partition past G
    EXPECT_TRUE(
        GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, 1, 2, 7, 7})));
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(
        G, Partition(std::vector<index>{0, 1, 2, none, 7})));

    // malformed partitions
    EXPECT_FALSE(
        GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, none, 0})));
    EXPECT_FALSE(GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, 0})));

    G.removeNode(1);
    EXPECT_TRUE(
        GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, none, 0})));

    G.restoreNode(1);
    G.removeNode(2);
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(G, Partition(std::vector<index>{0, 0})));

    Graph empty(0);
    EXPECT_TRUE(GraphClusteringTools::isProperClustering(empty, Partition(0)));
}

TEST_F(CommunityGTest, testIsOneClusteringEdgeCases) {
    Graph G(3);

    // sanity check
    EXPECT_TRUE(GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, 0, 0})));
    EXPECT_FALSE(GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, 1, 0})));

    // ignore partition past G
    EXPECT_TRUE(
        GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, 0, 0, 7, 7})));
    EXPECT_TRUE(
        GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, 0, 0, none, 7})));

    // malformed partitions
    EXPECT_FALSE(
        GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, none, 0})));
    EXPECT_FALSE(GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, 0})));

    G.removeNode(1);
    EXPECT_TRUE(
        GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, none, 0})));

    G.restoreNode(1);
    G.removeNode(2);
    EXPECT_TRUE(GraphClusteringTools::isOneClustering(G, Partition(std::vector<index>{0, 0})));

    Graph empty(0);
    EXPECT_TRUE(GraphClusteringTools::isOneClustering(empty, Partition(0)));
}

TEST_F(CommunityGTest, testIsSingletonClusteringEdgeCases) {
    Graph G(3);

    // sanity check
    EXPECT_TRUE(
        GraphClusteringTools::isSingletonClustering(G, Partition(std::vector<index>{0, 1, 2})));
    EXPECT_FALSE(
        GraphClusteringTools::isSingletonClustering(G, Partition(std::vector<index>{0, 0, 2})));

    // ignore partition past G
    EXPECT_TRUE(GraphClusteringTools::isSingletonClustering(
        G, Partition(std::vector<index>{0, 1, 2, 2, 2})));
    EXPECT_TRUE(GraphClusteringTools::isSingletonClustering(
        G, Partition(std::vector<index>{0, 1, 2, none, 3})));

    // malformed partitions
    EXPECT_FALSE(
        GraphClusteringTools::isSingletonClustering(G, Partition(std::vector<index>{0, none, 2})));
    EXPECT_FALSE(
        GraphClusteringTools::isSingletonClustering(G, Partition(std::vector<index>{0, 1})));

    // operator[] does not update the upper bound, so subset id 42 is not below upperBound() == 1
    Partition staleUpperBound(std::vector<index>{0, 0, 0});
    staleUpperBound[1] = 42;
    EXPECT_FALSE(GraphClusteringTools::isSingletonClustering(G, staleUpperBound));

    G.removeNode(1);
    EXPECT_TRUE(
        GraphClusteringTools::isSingletonClustering(G, Partition(std::vector<index>{0, none, 2})));

    G.restoreNode(1);
    G.removeNode(2);
    EXPECT_TRUE(
        GraphClusteringTools::isSingletonClustering(G, Partition(std::vector<index>{0, 1})));

    Graph empty(0);
    EXPECT_TRUE(GraphClusteringTools::isSingletonClustering(empty, Partition(0)));
}

TEST_F(CommunityGTest, testEqualClusterings) {
    // triangle 1-2-3 with node 4 attached to node 3, node 0 isolated
    Graph G(5);
    G.addEdge(1, 2);
    G.addEdge(2, 3);
    G.addEdge(1, 3);
    G.addEdge(3, 4);

    // exact length, all assigned
    Partition full(std::vector<index>{0, 0, 1, 1, 2});
    // same clustering as full, permuted subset ids
    Partition fullPermuted(std::vector<index>{2, 2, 0, 0, 1});
    // isolated node 0 unassigned
    Partition isolatedNone(std::vector<index>{none, 0, 1, 1, 2});
    // node 4 unassigned
    Partition holey(std::vector<index>{0, 0, 1, 1, none});
    // too short, all assigned
    Partition shortPartition(std::vector<index>{0, 0, 1, 1});
    // too long, holey only past the graph
    Partition holeyPastGraph(std::vector<index>{0, 0, 1, 1, 2, none, none, 3});
    // different clustering than full, but the same on every edge
    Partition sameOnEdges(std::vector<index>{0, 1, 2, 2, 0});

    EXPECT_TRUE(GraphClusteringTools::equalClusterings(full, fullPermuted, G));

    // edge 2-3 disagrees
    EXPECT_FALSE(GraphClusteringTools::equalClusterings(
        full, Partition(std::vector<index>{0, 0, 1, 2, 2}), G));

    // isolated node 0 must be assigned too
    EXPECT_THAT([&]() -> void { GraphClusteringTools::equalClusterings(isolatedNone, full, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Zeta does not contain node 0")));
    EXPECT_THAT([&]() -> void { GraphClusteringTools::equalClusterings(full, isolatedNone, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Eta does not contain node 0")));

    // node 4 unassigned
    EXPECT_THAT([&]() -> void { GraphClusteringTools::equalClusterings(holey, full, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Zeta does not contain node 4")));
    EXPECT_THAT([&]() -> void { GraphClusteringTools::equalClusterings(full, holey, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Eta does not contain node 4")));

    // node 4 past the end
    EXPECT_THAT([&]() -> void { GraphClusteringTools::equalClusterings(shortPartition, full, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Zeta does not contain node 4")));
    EXPECT_THAT([&]() -> void { GraphClusteringTools::equalClusterings(full, shortPartition, G); },
                testing::ThrowsMessage<std::invalid_argument>(
                    testing::HasSubstr("Eta does not contain node 4")));

    // entries past the graph are ignored
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(full, holeyPastGraph, G));

    // only edges are compared
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(full, sameOnEdges, G));

    // node 4 removed, so holey and shortPartition are valid
    G.removeNode(4);
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(full, holey, G));
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(full, shortPartition, G));

    // empty graph and partitions are equal
    Graph emptyG(0);
    EXPECT_TRUE(GraphClusteringTools::equalClusterings(Partition(0), Partition(0), emptyG));
}

} /* namespace NetworKit */
