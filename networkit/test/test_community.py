#!/usr/bin/env python3
from contextlib import redirect_stdout
from io import StringIO
import unittest
import os
import networkit as nk 


class TestCommunity(unittest.TestCase):

	def setUp(self):
		self.L = nk.readGraph("input/looptest1.gml", nk.Format.GML) #without self-loops
		self.LL = nk.readGraph("input/looptest2.gml", nk.Format.GML) #with self-loops	

	def testCutClustering(self):
		CL = nk.community.CutClustering(self.L, 0.2)
		CLL = nk.community.CutClustering(self.LL, 0.2)
		CL.run()
		CLL.run()
		CLP = CL.getPartition()
		CLLP = CLL.getPartition()
		self.assertIsNot(CLP.getSubsetIds(), None)
		self.assertIsNot(CLLP.getSubsetIds(), None)
		# test if partitions add up to original set
		reconstructedSet = []
		for i in CLP.getSubsetIds():
			for j in CLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.L.iterNodes()), set(reconstructedSet))
		reconstructedSet = []
		for i in CLLP.getSubsetIds():
			for j in CLLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.LL.iterNodes()), set(reconstructedSet))
	
	def testCoverHubDominance(self):
		G = nk.Graph(20)
		G.addEdge(1,2)
		G.addEdge(2,4)
		cover = nk.Cover(20) 
		cover.setUpperBound(3)
		cover.addToSubset(0,0)
		cover.addToSubset(1,1)
		cover.addToSubset(2,2)
		sim=nk.community.CoverHubDominance(G, cover)
		sim.run()
		self.assertEqual(sim.getWeightedAverage(), 1.0)
		self.assertEqual(sim.getUnweightedAverage(), 1.0)
		self.assertEqual(sim.getValue(0), 1.0)
		self.assertListEqual(sim.getValues(),[1.0, 1.0, 1.0])
		self.assertEqual(sim.getMaximumValue(), 1.0)
		self.assertEqual(sim.getMinimumValue(), 1.0)

	def testStablePartitionNodes(self):
		PLM = nk.community.PLM(self.L)
		PLM.run()	
		PLMP = PLM.getPartition()		
		SPN = nk.community.StablePartitionNodes(self.L, PLMP)
		SPN.run()
		self.assertEqual(SPN.getWeightedAverage(), 1.0)
		self.assertEqual(SPN.getUnweightedAverage(), 1.0)
		self.assertTrue(SPN.isStable(0))	

	def testIntrapartitionDensity(self):
		G = nk.community.PLM(self.L).run()
		Gpart = G.getPartition()
		dense=nk.community.IntrapartitionDensity(self.L, Gpart)
		dense.run()
		self.assertAlmostEqual(dense.getWeightedAverage(), 0.685, 3)
		self.assertAlmostEqual(dense.getUnweightedAverage(), 0.683, 3)
		self.assertEqual(dense.getValue(0), 0.7)
		self.assertEqual(dense.getGlobal(), 0.6875)
	
	def testIntrapartitionDensityDegeneratePartitions(self):
		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		P = nk.Partition(3)
		P.allToSingletons()
		dense = nk.community.IntrapartitionDensity(G, P)
		dense.run()
		self.assertEqual(dense.getGlobal(), 1.0)
		Pempty = nk.Partition(3)
		with self.assertRaises(ValueError):
			nk.community.IntrapartitionDensity(G, Pempty).run()

	def testClusteringGenerator(self):
		G = nk.Graph(20)
		G.addEdge(1,2)
		G.addEdge(2,4)
		gen = nk.community.ClusteringGenerator()
		self.assertEqual(gen.makeSingletonClustering(G).numberOfSubsets(), 20)
		self.assertEqual(gen.makeOneClustering(G).numberOfSubsets(), 1)
		self.assertEqual(gen.makeRandomClustering(G,5).numberOfSubsets(), 5)
		self.assertEqual(gen.makeContinuousBalancedClustering(G,5).numberOfSubsets(), 5)
		self.assertEqual(gen.makeNoncontinuousBalancedClustering(G,5).numberOfSubsets(), 5)

	def testGraph(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		CG = nk.community.communityGraph(self.LL, PLMLLP)

	def testEvaluateCommunityDetection(self):
		PLMLL = nk.community.PLM(self.LL)
		nk.community.evalCommunityDetection(PLMLL, self.LL)

	def testInspectCommunitiesWithoutEdges(self):
		for n in (0, 2):
			with self.subTest(n=n):
				G = nk.Graph(n)
				P = nk.Partition(n)
				P.allToSingletons()
				with redirect_stdout(StringIO()) as output:
					nk.community.inspectCommunities(P, G)
				rows = dict(line.rsplit(None, 1) for line in output.getvalue().splitlines()[1:-1])
				size = 1 if n else 0
				self.assertEqual(int(rows["# communities"]), n)
				for label in ("min community size", "max community size", "avg. community size"):
					self.assertEqual(float(rows[label]), size)
				if n:
					self.assertEqual(float(rows["imbalance"]), 1)
				else:
					self.assertEqual(rows["imbalance"], "n/a")
				self.assertEqual(float(rows["edge cut"]), 0)
				self.assertEqual(rows["edge cut (portion)"], "n/a")
				self.assertEqual(rows["modularity"], "n/a")

	def testKCoreCommunityDetection(self):
		with self.assertRaises(RuntimeError) as cm:
			kCCD = nk.community.kCoreCommunityDetection(self.LL, 1, inspect=False)	
	
	def testKCoreCommunityDetectionKeepsHigherCores(self):
		# a 4-clique and a triangle joined by an edge: the core numbers are 3 and 2
		G = nk.Graph(7)
		for u, v in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (4, 5), (4, 6), (5, 6), (0, 4)]:
			G.addEdge(u, v)

		def kCoreNodes(k):
			with redirect_stdout(StringIO()):
				P = nk.community.kCoreCommunityDetection(G, k, inspect=False)
			return [u for u in G.iterNodes() if P[u] != nk.none]

		self.assertListEqual(kCoreNodes(2), [0, 1, 2, 3, 4, 5, 6])
		self.assertListEqual(kCoreNodes(3), [0, 1, 2, 3])
		with self.assertRaisesRegex(RuntimeError, "There is no core for the specified k"):
			nk.community.kCoreCommunityDetection(G, 4, inspect=False)

	def testGraphClusteringTools(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		GCT = nk.community.GraphClusteringTools()
		self.assertIsInstance(GCT.equalClustering(PLMLLP,PLPLLP, self.LL), bool)
		self.assertIsInstance(GCT.getImbalance(PLMLLP), float)
		self.assertIsInstance(GCT.isOneClustering(self.LL, PLPLLP), bool)
		self.assertIsInstance(GCT.isProperClustering(self.LL, PLMLLP), bool)
		self.assertIsInstance(GCT.isSingletonClustering(self.LL, PLPLLP), bool)

	def testGetImbalanceEmptyPartition(self):
		# A partition without subsets crashed in std::max_element(end()).
		G = nk.Graph(4)
		P = nk.Partition(4)
		self.assertRaises(RuntimeError, nk.community.GraphClusteringTools.getImbalance, P, G)

	def testGetImbalanceWithoutGraph(self):
		# The wrapper tested the always-truthy networkit.graph module instead of G, so
		# the one-arg overload was never used and G=None was passed to the C++ call.
		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		P = nk.Partition(3)
		P.allToSingletons()
		self.assertEqual(nk.community.GraphClusteringTools.getImbalance(P), 1.0)
		self.assertEqual(nk.community.GraphClusteringTools.getImbalance(P, G), 1.0)

	def testWeightedDegreeWithCluster(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		GCT = nk.community.GraphClusteringTools()
		wDC = GCT.weightedDegreeWithCluster(self.LL, PLMLLP, 0, 0)
		self.assertEqual(wDC, 1)	

	def testGraphStructuralRandMeasure(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		GSRM = nk.community.GraphStructuralRandMeasure()
		self.assertAlmostEqual(GSRM.getDissimilarity(self.LL, PLMLLP, PLPLLP),0.5, delta=0.5 )

	def testHubdominance(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		HD = nk.community.HubDominance()
		self.assertIsInstance(HD.getQuality(PLMLLP, self.LL),float )

	def testJaccardMeasure(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		JM = nk.community.JaccardMeasure()
		self.assertIsInstance(JM.getDissimilarity(self.LL, PLMLLP, PLPLLP),float)

	def testJaccardMeasureUnassignedPartition(self):
		# Partitions with unassigned nodes used to be indexed with index::none
		# (assert in debug builds, out-of-bounds write in release builds).
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(2, 3)
		full = nk.Partition(4)
		full.allToSingletons()
		partial = nk.Partition(4)
		for u in range(3):
			partial.addToSubset(0, u)  # node 3 stays unassigned
		JM = nk.community.JaccardMeasure()
		self.assertRaises(ValueError, JM.getDissimilarity, G, full, partial)
		self.assertRaises(ValueError, JM.getDissimilarity, G, partial, full)

	def testLPDegreeOrdered(self):
		CL = nk.community.LPDegreeOrdered(self.L)
		CLL = nk.community.LPDegreeOrdered(self.LL)
		CL.run()
		CLL.run()
		CLP = CL.getPartition()
		CLLP = CLL.getPartition()
		self.assertIsNot(CLP.getSubsetIds(), None)
		self.assertIsNot(CLLP.getSubsetIds(), None)
		# test if partitions add up to original set
		reconstructedSet = []
		for i in CLP.getSubsetIds():
			for j in CLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.L.iterNodes()), set(reconstructedSet))
		reconstructedSet = []
		for i in CLLP.getSubsetIds():
			for j in CLLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.LL.iterNodes()), set(reconstructedSet))

	def testNMIDistance(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		NMI = nk.community.NMIDistance()
		self.assertIsInstance(NMI.getDissimilarity(self.LL, PLMLLP, PLPLLP),float)
	
	def testOverlappingNMIDistance(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		NMI_Distance = nk.community.OverlappingNMIDistance()
		self.assertIsInstance(NMI_Distance.getDissimilarity(self.LL, PLMLLP, PLPLLP),float)	

	def testNodeStructuralRandMeasure(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		NSRM = nk.community.NodeStructuralRandMeasure()
		self.assertAlmostEqual(NSRM.getDissimilarity(self.LL, PLMLLP, PLPLLP),0.5, delta=0.5 )		

	def testNodeStructuralRandMeasureSingleNode(self):
		# The divisor n*(n-1) is 0 for a single-node graph (NaN / debug assertion).
		G = nk.Graph(1)
		P = nk.Partition(1)
		P.allToSingletons()
		NSRM = nk.community.NodeStructuralRandMeasure()
		self.assertEqual(NSRM.getDissimilarity(G, P, P), 0.0)

	def testModularity(self):
		PLPLL = nk.community.PLP(self.LL)
		PLPLL.run()
		PLPLLP = PLPLL.getPartition()
		Mod = nk.community.Modularity()
		self.assertAlmostEqual(Mod.getQuality(PLPLLP, self.LL),0.25, delta=0.75)	

	def testNMIDistanceEmptyGraph(self):
		# n == 0 divided by zero in the cluster probabilities (NaN); unassigned
		# elements indexed size_* with index::none.
		G = nk.Graph(0)
		P = nk.Partition(0)
		self.assertEqual(nk.community.NMIDistance().getDissimilarity(G, P, P), 0.0)
		G3 = nk.Graph(3)
		Q = nk.Partition(3)
		Q.addToSubset(0, 0)
		self.assertRaises(ValueError, nk.community.NMIDistance().getDissimilarity, G3, Q, Q)

	def testPartitionIntersection(self):
		CL = nk.community.CutClustering(self.L, 0.2)
		CLL = nk.community.CutClustering(self.LL, 0.2)
		CL.run()
		CLL.run()
		P1 = CL.getPartition()
		P2 = CLL.getPartition()
		self.assertIsInstance(nk.community.PartitionIntersection(P1,P2), nk.community.PartitionIntersection)

	def testPLM(self):
		PLML = nk.community.PLM(self.L)
		PLMLL = nk.community.PLM(self.LL)
		PLML.run()
		PLMLL.run()
		PLMLP = PLML.getPartition()
		PLMLLP = PLMLL.getPartition()
		self.assertIsNot(PLMLP.getSubsetIds(), None)
		self.assertIsNot(PLMLLP.getSubsetIds(), None)
		# test if partitions add up to original set
		reconstructedSet = []
		for i in PLMLP.getSubsetIds():
			for j in PLMLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.L.iterNodes()), set(reconstructedSet))
		reconstructedSet = []
		for i in PLMLLP.getSubsetIds():
			for j in PLMLLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.LL.iterNodes()), set(reconstructedSet))

	def testPLMDetectCommunities(self):
		G = nk.readGraph("input/PGPgiantcompo.graph",nk.Format.METIS)
		comms = nk.community.detectCommunities(G, nk.community.PLM(G))

		# each node must be assigned
		for v in G.iterNodes():
			self.assertTrue(comms.contains(v))	

	def testPLMTiming(self):
		G = nk.readGraph("input/PGPgiantcompo.graph",nk.Format.METIS)
		PLM = nk.community.PLM(G)
		PLM.run()
		#cannot measure exact time because of hardware dependance
		self.assertIsInstance(PLM.getTiming(), dict)

	def testPLMProlong(self):
		PLM = nk.community.PLM(self.L)
		PLM.run()	
		PLMP = PLM.getPartition()		
		coarse = PLM.coarsen(self.L, PLMP)
		part = PLM.prolong(coarse[0], PLMP, self.L, coarse[1])
		self.assertDictEqual(part.subsetSizeMap(), {0:9})

	def testLouvainMapEquation(self):
		LME = nk.community.LouvainMapEquation(self.L)
		LME.run()
		part=LME.getPartition()
		self.assertDictEqual(part.subsetSizeMap(), {0: 5, 1: 4})	

	def testReadCommunities(self):
		comms = nk.community.readCommunities("input/comments.edgelist")
		self.assertDictEqual(comms.subsetSizeMap(), {1: 2, 2: 2, 3: 2, 4: 2, 5: 2, 6: 2, 7: 2, 8: 2, 9: 1, 10: 3})	

	def testPL(self):
		PLL = nk.community.ParallelLeiden(self.L)
		PLLL = nk.community.ParallelLeiden(self.LL)
		PLL.run()
		PLLL.run()
		PLLP = PLL.getPartition()
		PLLLP = PLLL.getPartition()
		self.assertIsNot(PLLP.getSubsetIds(), None)
		self.assertIsNot(PLLLP.getSubsetIds(), None)
		# test if partitions add up to original set
		reconstructedSet = []
		for i in PLLP.getSubsetIds():
			for j in PLLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.L.iterNodes()), set(reconstructedSet))
		reconstructedSet = []
		for i in PLLLP.getSubsetIds():
			for j in PLLLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.LL.iterNodes()), set(reconstructedSet))

	def testPLP(self):
		PLPL = nk.community.PLP(self.L)
		PLPLL = nk.community.PLP(self.LL)
		PLPL.run()
		PLPLL.run()
		PLPLP = PLPL.getPartition()
		PLPLLP = PLPLL.getPartition()
		self.assertIsNot(PLPLP.getSubsetIds(), None)
		self.assertIsNot(PLPLLP.getSubsetIds(), None)
		# test if partitions add up to original set
		reconstructedSet = []
		for i in PLPLP.getSubsetIds():
			for j in PLPLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.L.iterNodes()), set(reconstructedSet))
		reconstructedSet = []
		for i in PLPLLP.getSubsetIds():
			for j in PLPLLP.getMembers(i):
				reconstructedSet.append(j)
		self.assertEqual(set(self.LL.iterNodes()), set(reconstructedSet))
		self.assertIsInstance(PLPL.numberOfIterations(), int)
		self.assertIsInstance(PLPL.getTiming(), list)
	
	def testSpectralPartitionerBalanced(self):
		jazz = nk.readGraph("input/jazz.graph",nk.Format.METIS)
		n=5
		spec = nk.community.SpectralPartitioner(jazz, n, balanced=True)
		spec.run()
		parts=spec.getPartition()
		self.assertEqual(parts.numberOfSubsets(), n)

		expectedPartSize=int(jazz.numberOfNodes()/n)
		for part in parts.getSubsetIds():
			self.assertAlmostEqual(len(parts.getMembers(part)), expectedPartSize, delta=expectedPartSize/2)
		
	def testSpectralPartitionerUnbalanced(self):
		jazz = nk.readGraph("input/jazz.graph",nk.Format.METIS)
		n=5
		spec = nk.community.SpectralPartitioner(jazz, n, balanced=False)
		spec.run()
		self.assertEqual(spec.getPartition().numberOfSubsets(), n)

	def testCutClusteringHierarchy(self):
		jazz = nk.readGraph("input/jazz.graph",nk.Format.METIS)

		cc = nk.community.CutClustering(jazz,0.5076142131979697)

		comms = nk.community.detectCommunities(jazz, cc)
		self.assertEqual(193, comms.numberOfSubsets())

		hierarchy = nk.community.CutClustering.getClusterHierarchy(jazz)
		self.assertEqual(3, len(hierarchy))
	
	def testLFM(self):
		G = nk.readGraph("input/PGPgiantcompo.graph",nk.Format.METIS)
		local = nk.scd.LFMLocal(G)
		lfm = nk.community.LFM(G, local)
		lfm.run()
		cover = lfm.getCover()
		for u in G.iterNodes():
			self.assertGreaterEqual(len(cover.subsetsOf(u)), 1)

	def testCoverage(self):
		PLMLL = nk.community.PLM(self.LL)
		PLMLL.run()
		PLMLLP = PLMLL.getPartition()
		Cov = nk.community.Coverage()
		self.assertAlmostEqual(Cov.getQuality(PLMLLP, self.LL), 0.929, 3)

	def testCoverageUnassignedPartition(self):
		# Unassigned partition elements made the accumulation index out of bounds.
		G = nk.Graph(5)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		G.addEdge(2, 3)
		Cov = nk.community.Coverage()
		with self.assertRaises(ValueError):
			Cov.getQuality(nk.Partition(5), G)
		partial = nk.Partition(5)
		for u in range(4):
			partial[u] = 0
		with self.assertRaises(ValueError):
			Cov.getQuality(partial, G)
	def test_louvain_map_equation_weighted_mixed_magnitudes(self):
		# Regression test for the exact-equality assert in tryLocalMove
		# (vol == weightedDegree(u, true)), which aborted debug/extension builds
		# on healthy graphs because the incremental sum and the accessor sum can
		# differ in the last ulps.
		G = nk.Graph(36, weighted=True)
		G.addEdge(5, 34, 48.31633938655414)
		G.addEdge(17, 9, 70.51063540230379)
		G.addEdge(21, 18, 2555.3939690262305)
		G.addEdge(23, 17, 52.35137210714497)
		G.addEdge(30, 1, 45.696687457109974)
		G.addEdge(24, 33, 84.16078988631409)
		G.addEdge(28, 17, 14.84247618108556)
		G.addEdge(13, 31, 58.88979075264004)
		G.addEdge(9, 32, 97.37108495577398)
		G.addEdge(7, 2, 27.09511550290251)
		G.addEdge(6, 29, 2.2686780481818825)
		G.addEdge(28, 11, 31.448143657429075)
		G.addEdge(31, 24, 7337.889093092528)
		G.addEdge(20, 30, 32.771741491547985)
		G.addEdge(6, 12, 5.438909008135455)
		G.addEdge(5, 13, 74.68235354609526)
		G.addEdge(16, 24, 2.9448877180240953)
		G.addEdge(13, 25, 77.70332748499706)
		G.addEdge(18, 31, 12.02502575390008)
		G.addEdge(1, 9, 40.06642097972301)
		G.addEdge(24, 13, 15.596239689766605)
		mapequation = nk.community.LouvainMapEquation(G)
		mapequation.run()
		self.assertGreater(len(mapequation.getPartition()), 0)

if __name__ == "__main__":
	unittest.main()