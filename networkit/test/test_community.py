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

	def testGCTGetImbalance(self):
		GCT = nk.community.GraphClusteringTools
		G = nk.Graph(3)

		# fully assigned: max subset size 3, average ceil(4 / 2) = 2, imbalance 3 / 2
		unbalanced = nk.Partition(data=[0, 0, 0, 1])
		self.assertAlmostEqual(GCT.getImbalance(unbalanced), 1.5)
		self.assertAlmostEqual(GCT.getImbalance(unbalanced, G), 1.5)

		# fully assigned and balanced: max subset size 2, average 2, imbalance 1
		balanced = nk.Partition(data=[0, 0, 1, 1])
		self.assertAlmostEqual(GCT.getImbalance(balanced), 1.0)
		self.assertAlmostEqual(GCT.getImbalance(balanced, G), 1.0)

		# right length for the graph, all elements are unassigned i.e. partition has no subsets
		zeta = nk.Partition(data=[nk.none, nk.none, nk.none])
		with self.assertRaises(RuntimeError):
			GCT.getImbalance(zeta)
		with self.assertRaises(RuntimeError):
			GCT.getImbalance(zeta, G)

		# right length for the graph, but some elements are unassigned
		eta = nk.Partition(data=[0, nk.none, nk.none])
		GCT.getImbalance(eta, G)

		# longer than the graph
		# all graph nodes are unassigned, but the elements outside G are assigned so the partition has
		# more than zero subsets
		theta = nk.Partition(data=[nk.none, nk.none, nk.none, 0])
		GCT.getImbalance(theta, G)

		with self.assertRaises(TypeError):
			GCT.getImbalance(None)

	def testGCTCommunicationGraphWithNoneNodes(self):
		GCT = nk.community.GraphClusteringTools

		# nodes 1 and 2 are unassigned: edges 0-1 (assigned-none), 1-2 (none-none) and 2-3
		# (none-assigned) are skipped, only 0-3 (assigned-assigned) remains
		zeta = nk.Partition(data=[0, nk.none, nk.none, 1])

		# non-contiguous subset ids: communicationGraph numbers them in subset order, so the result must be the same as for zeta
		sparse = nk.Partition(data=[5, nk.none, nk.none, 9])

		# correct length, all elements assigned
		full = nk.Partition(data=[0, 0, 1, 2])

		# longer than the graph, holey only past the graph, results must be the same as full
		holeyPastGraph = nk.Partition(data=[0, 0, 1, 2, nk.none, nk.none, 3, 4])

		# unweighted
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(0, 3)
		G.addEdge(1, 2)
		G.addEdge(2, 3)

		cg = GCT.communicationGraph(G, zeta)
		self.assertEqual(cg.numberOfNodes(), 2)
		self.assertEqual(cg.numberOfEdges(), 1)
		self.assertAlmostEqual(cg.totalEdgeWeight(), 1.0)

		cgSparse = GCT.communicationGraph(G, sparse)
		self.assertEqual(cgSparse.numberOfNodes(), 2)
		self.assertEqual(cgSparse.numberOfEdges(), 1)
		self.assertAlmostEqual(cgSparse.totalEdgeWeight(), 1.0)

		# must match the result for zeta
		self.assertEqual(cgSparse.numberOfNodes(), cg.numberOfNodes())
		self.assertEqual(cgSparse.numberOfEdges(), cg.numberOfEdges())
		self.assertAlmostEqual(cgSparse.totalEdgeWeight(), cg.totalEdgeWeight())
		# the input partition is not renumbered
		self.assertEqual(sparse[0], 5)
		self.assertEqual(sparse[3], 9)

		# holey only past the graph must give the same edges and weights as full
		cgFull = GCT.communicationGraph(G, full)
		cgHoleyPastGraph = GCT.communicationGraph(G, holeyPastGraph)
		self.assertEqual(cgHoleyPastGraph.numberOfNodes(), cgFull.numberOfNodes())
		self.assertEqual(cgHoleyPastGraph.numberOfEdges(), cgFull.numberOfEdges())
		self.assertAlmostEqual(cgHoleyPastGraph.totalEdgeWeight(), cgFull.totalEdgeWeight())

		# remove node 2, so subset 1 has no live members anymore and does not result in a node in the communication graph
		G.removeNode(2)
		cgRemoveNode = GCT.communicationGraph(G, full)
		self.assertEqual(cgRemoveNode.numberOfNodes(), cgFull.numberOfNodes()-1)
		self.assertEqual(cgRemoveNode.numberOfEdges(), cgFull.numberOfEdges()-2)
		self.assertAlmostEqual(cgRemoveNode.totalEdgeWeight(), cgFull.totalEdgeWeight() - 1.0 - 1.0)

		# empty graph and empty partition give an empty communication graph
		cgEmpty = GCT.communicationGraph(nk.Graph(0), nk.Partition(0))
		self.assertEqual(cgEmpty.numberOfNodes(), 0)
		self.assertEqual(cgEmpty.numberOfEdges(), 0)

		# same for weighted
		weighted = nk.Graph(4, weighted=True)
		weighted.addEdge(0, 1, 0.5)
		weighted.addEdge(0, 3, 2.5)
		weighted.addEdge(1, 2, 3.0)
		weighted.addEdge(2, 3, 1.5)

		cgWeighted = GCT.communicationGraph(weighted, zeta)
		self.assertEqual(cgWeighted.numberOfNodes(), 2)
		self.assertEqual(cgWeighted.numberOfEdges(), 1)
		self.assertAlmostEqual(cgWeighted.totalEdgeWeight(), 2.5)

		cgSparseWeighted = GCT.communicationGraph(weighted, sparse)
		self.assertEqual(cgSparseWeighted.numberOfNodes(), 2)
		self.assertEqual(cgSparseWeighted.numberOfEdges(), 1)
		self.assertAlmostEqual(cgSparseWeighted.totalEdgeWeight(), 2.5)

		self.assertEqual(cgSparseWeighted.numberOfNodes(), cgWeighted.numberOfNodes())
		self.assertEqual(cgSparseWeighted.numberOfEdges(), cgWeighted.numberOfEdges())
		self.assertAlmostEqual(cgSparseWeighted.totalEdgeWeight(), cgWeighted.totalEdgeWeight())

		cgFullWeighted = GCT.communicationGraph(weighted, full)
		cgHoleyPastGraphWeighted = GCT.communicationGraph(weighted, holeyPastGraph)
		self.assertEqual(cgHoleyPastGraphWeighted.numberOfNodes(), cgFullWeighted.numberOfNodes())
		self.assertEqual(cgHoleyPastGraphWeighted.numberOfEdges(), cgFullWeighted.numberOfEdges())
		self.assertAlmostEqual(cgHoleyPastGraphWeighted.totalEdgeWeight(), cgFullWeighted.totalEdgeWeight())

		weighted.removeNode(2)
		cgRemoveNodeWeighted = GCT.communicationGraph(weighted, full)
		self.assertEqual(cgRemoveNodeWeighted.numberOfNodes(), cgFullWeighted.numberOfNodes()-1)
		self.assertEqual(cgRemoveNodeWeighted.numberOfEdges(), cgFullWeighted.numberOfEdges()-2)
		self.assertAlmostEqual(cgRemoveNodeWeighted.totalEdgeWeight(), cgFullWeighted.totalEdgeWeight() - 3.0 - 1.5)

		cgEmptyWeighted = GCT.communicationGraph(nk.Graph(0, weighted=True), nk.Partition(0))
		self.assertEqual(cgEmptyWeighted.numberOfNodes(), 0)
		self.assertEqual(cgEmptyWeighted.numberOfEdges(), 0)

		with self.assertRaises(TypeError):
			GCT.communicationGraph(None, zeta)
		with self.assertRaises(TypeError):
			GCT.communicationGraph(G, None)

	def testGCTCommunicationGraphMalformedInput(self):
		GCT = nk.community.GraphClusteringTools

		zeta = nk.Partition(data=[0, 0])
		eta = nk.Partition(data=[0, nk.none, 1])

		# unweighted
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(2, 3)

		# short partition
		with self.assertRaises(ValueError):
			GCT.communicationGraph(G, zeta)

		G.removeNode(1)

		# eta length now matches number of nodes in graph but node 3 not covered
		self.assertEqual(G.numberOfNodes(), eta.numberOfElements())
		with self.assertRaises(ValueError):
			GCT.communicationGraph(G, eta)

		G.removeNode(3)

		# eta now covers all nodes: nodes 0 and 2 are in different subsets, both edges were removed
		cg = GCT.communicationGraph(G, eta)
		self.assertEqual(cg.numberOfNodes(), 2)
		self.assertEqual(cg.numberOfEdges(), 0)

		# same for weighted
		weighted = nk.Graph(4, weighted=True)
		weighted.addEdge(0, 1, 0.5)
		weighted.addEdge(2, 3, 1.5)
		with self.assertRaises(ValueError):
			GCT.communicationGraph(weighted, zeta)
		weighted.removeNode(1)
		self.assertEqual(weighted.numberOfNodes(), eta.numberOfElements())
		with self.assertRaises(ValueError):
			GCT.communicationGraph(weighted, eta)
		weighted.removeNode(3)
		cgWeighted = GCT.communicationGraph(weighted, eta)
		self.assertEqual(cgWeighted.numberOfNodes(), 2)
		self.assertEqual(cgWeighted.numberOfEdges(), 0)

	def testGCTWeightedDegreeWithCluster(self):
		GCT = nk.community.GraphClusteringTools

		# holey[0] = 0, holey[1] = none, holey[2] = none, holey[3] = 1
		holey = nk.Partition(data=[0, nk.none, nk.none, 1])
		full = nk.Partition(data=[0, 0, 1, 1])
		# longer than the graph, holey only past the graph, results must be the same as full
		holeyPastGraph = nk.Partition(data=[0, 0, 1, 1, nk.none, 2])
		shortPartition = nk.Partition(data=[0, 0, 0])

		# unweighted
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(0, 3)
		G.addEdge(1, 2)
		G.addEdge(2, 3)

		# node 3 has neighbors 0 and 2 but only 0 is in partition subset 0, 2 is unassigned and is ignored
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(G, holey, 3, 0), 1.0)
		# node 2 has neighbors 1 (unassigned) and 3 (subset 1), so nothing counts for subset 0
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(G, holey, 2, 0), 0.0)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(G, holey, 2, nk.none), 1.0)
		G.removeNode(1)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(G, holey, 2, nk.none), 0.0)

		# shortPartition has as many entries as G has live nodes, but node 3 is past its end
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(G, shortPartition, 2, 0)

		# node 1 no longer in graph
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(G, holey, 1, 0)

		G.restoreNode(1)
		G.addEdge(0, 1)
		G.addEdge(1, 2)

		# node 42 not in graph
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(G, full, 42, 0)

		# holeyPastGraph must give the same degrees as full for every node and cluster
		for u in G.iterNodes():
			for cid in [0, 1, nk.none]:
				self.assertAlmostEqual(GCT.weightedDegreeWithCluster(G, holeyPastGraph, u, cid),
					GCT.weightedDegreeWithCluster(G, full, u, cid))

		# short partition does not cover all nodes
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(G, shortPartition, 2, 0)

		G.removeNode(3)

		# short partition is now long enough after node 3 has been removed
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(G, shortPartition, 2, 0), 1.0)

		# empty graph: node 0 does not exist
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(nk.Graph(0), nk.Partition(0), 0, 0)

		# same for weighted
		weighted = nk.Graph(4, weighted=True)
		weighted.addEdge(0, 1, 0.5)
		weighted.addEdge(0, 3, 2.5)
		weighted.addEdge(1, 2, 3.0)
		weighted.addEdge(2, 3, 1.5)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(weighted, holey, 3, 0), 2.5)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(weighted, holey, 2, 0), 0.0)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(weighted, holey, 2, nk.none), 3.0)
		weighted.removeNode(1)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(weighted, holey, 2, nk.none), 0.0)
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(weighted, holey, 1, 0)
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(weighted, shortPartition, 2, 0)
		weighted.restoreNode(1)
		weighted.addEdge(0, 1, 0.5)
		weighted.addEdge(1, 2, 3.0)
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(weighted, full, 42, 0)
		for u in weighted.iterNodes():
			for cid in [0, 1, nk.none]:
				self.assertAlmostEqual(GCT.weightedDegreeWithCluster(weighted, holeyPastGraph, u, cid),
					GCT.weightedDegreeWithCluster(weighted, full, u, cid))
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(weighted, shortPartition, 2, 0)
		weighted.removeNode(3)
		self.assertAlmostEqual(GCT.weightedDegreeWithCluster(weighted, shortPartition, 2, 0), 3.0)
		with self.assertRaises(ValueError):
			GCT.weightedDegreeWithCluster(nk.Graph(0, weighted=True), nk.Partition(0), 0, 0)

		with self.assertRaises(TypeError):
			GCT.weightedDegreeWithCluster(None, holey, 0, 0)
		with self.assertRaises(TypeError):
			GCT.weightedDegreeWithCluster(weighted, None, 0, 0)

	def testGCTIsProperClustering(self):
		GCT = nk.community.GraphClusteringTools
		G = nk.Graph(3)

		# sanity check
		self.assertTrue(GCT.isProperClustering(G, nk.Partition(data=[0, 1, 2])))
		self.assertFalse(GCT.isProperClustering(G, nk.Partition(data=[0, nk.none, 0])))

		# ignore partition past G
		self.assertTrue(GCT.isProperClustering(G, nk.Partition(data=[0, 1, 2, 7, 7])))
		self.assertTrue(GCT.isProperClustering(G, nk.Partition(data=[0, 1, 2, nk.none, 7])))

		# malformed partitions
		self.assertFalse(GCT.isProperClustering(G, nk.Partition(data=[0, nk.none, 0])))
		self.assertFalse(GCT.isProperClustering(G, nk.Partition(data=[0, 0])))

		G.removeNode(1)
		self.assertTrue(GCT.isProperClustering(G, nk.Partition(data=[0, nk.none, 0])))

		G.restoreNode(1)
		G.removeNode(2)
		self.assertTrue(GCT.isProperClustering(G, nk.Partition(data=[0, 0])))

		self.assertTrue(GCT.isProperClustering(nk.Graph(0), nk.Partition(0)))

		with self.assertRaises(TypeError):
			GCT.isProperClustering(None, nk.Partition(0))
		with self.assertRaises(TypeError):
			GCT.isProperClustering(G, None)

	def testGCTIsOneClustering(self):
		GCT = nk.community.GraphClusteringTools
		G = nk.Graph(3)

		# sanity check
		self.assertTrue(GCT.isOneClustering(G, nk.Partition(data=[0, 0, 0])))
		self.assertFalse(GCT.isOneClustering(G, nk.Partition(data=[0, 1, 0])))

		# ignore partition past G
		self.assertTrue(GCT.isOneClustering(G, nk.Partition(data=[0, 0, 0, 7, 7])))
		self.assertTrue(GCT.isOneClustering(G, nk.Partition(data=[0, 0, 0, nk.none, 7])))

		# malformed partitions
		self.assertFalse(GCT.isOneClustering(G, nk.Partition(data=[0, nk.none, 0])))
		self.assertFalse(GCT.isOneClustering(G, nk.Partition(data=[0, 0])))

		G.removeNode(1)
		self.assertTrue(GCT.isOneClustering(G, nk.Partition(data=[0, nk.none, 0])))

		G.restoreNode(1)
		G.removeNode(2)
		self.assertTrue(GCT.isOneClustering(G, nk.Partition(data=[0, 0])))

		self.assertTrue(GCT.isOneClustering(nk.Graph(0), nk.Partition(0)))

		with self.assertRaises(TypeError):
			GCT.isOneClustering(None, nk.Partition(0))
		with self.assertRaises(TypeError):
			GCT.isOneClustering(G, None)

	def testGCTIsSingletonClustering(self):
		GCT = nk.community.GraphClusteringTools
		G = nk.Graph(3)

		# sanity check
		self.assertTrue(GCT.isSingletonClustering(G, nk.Partition(data=[0, 1, 2])))
		self.assertFalse(GCT.isSingletonClustering(G, nk.Partition(data=[0, 0, 2])))

		# ignore partition past G
		self.assertTrue(GCT.isSingletonClustering(G, nk.Partition(data=[0, 1, 2, 2, 2])))
		self.assertTrue(GCT.isSingletonClustering(G, nk.Partition(data=[0, 1, 2, nk.none, 3])))

		# malformed partitions
		self.assertFalse(GCT.isSingletonClustering(G, nk.Partition(data=[0, nk.none, 2])))
		self.assertFalse(GCT.isSingletonClustering(G, nk.Partition(data=[0, 1])))

		G.removeNode(1)
		self.assertTrue(GCT.isSingletonClustering(G, nk.Partition(data=[0, nk.none, 2])))

		G.restoreNode(1)
		G.removeNode(2)
		self.assertTrue(GCT.isSingletonClustering(G, nk.Partition(data=[0, 1])))

		self.assertTrue(GCT.isSingletonClustering(nk.Graph(0), nk.Partition(0)))

		with self.assertRaises(TypeError):
			GCT.isSingletonClustering(None, nk.Partition(0))
		with self.assertRaises(TypeError):
			GCT.isSingletonClustering(G, None)

	def testGCTEqualClustering(self):
		GCT = nk.community.GraphClusteringTools
		K3 = nk.Graph(3)
		K3.addEdge(0, 1)
		K3.addEdge(0, 2)
		K3.addEdge(1, 2)

		# sanity check
		self.assertTrue(GCT.equalClustering(nk.Partition(data=[0, 0, 1]), nk.Partition(data=[5, 5, 7]), K3))
		self.assertFalse(GCT.equalClustering(nk.Partition(data=[0, 0, 1]), nk.Partition(data=[0, 1, 1]), K3))

		# short partitions
		with self.assertRaises(ValueError):
			GCT.equalClustering(nk.Partition(data=[0, 0]), nk.Partition(data=[0, 0, 1]), K3)
		with self.assertRaises(ValueError):
			GCT.equalClustering(nk.Partition(data=[0, 0, 1]), nk.Partition(data=[0, 0]), K3)

		# short partition now covers all nodes after node 2 has been removed
		K3.removeNode(2)
		self.assertTrue(GCT.equalClustering(nk.Partition(data=[0, 0]), nk.Partition(data=[0, 0, 1]), K3))
		self.assertTrue(GCT.equalClustering(nk.Partition(data=[0, 0, 1]), nk.Partition(data=[0, 0]), K3))
		# the only remaining edge 0-1 disagrees
		self.assertFalse(GCT.equalClustering(nk.Partition(data=[0, 0]), nk.Partition(data=[0, 1]), K3))

		# isolated nodes are ignored: graph with only the edge 1-2, nodes 0 and 3 isolated
		G = nk.Graph(4)
		G.addEdge(1, 2)

		# nodes 0 and 3 differ between zeta and eta, but the edge 1-2 agrees
		self.assertTrue(GCT.equalClustering(nk.Partition(data=[0, 0, 0, 0]), nk.Partition(data=[0, 1, 1, 2]), G))

		# the edge 1-2 disagrees, so the clusterings are not equal
		self.assertFalse(GCT.equalClustering(nk.Partition(data=[0, 0, 0, 0]), nk.Partition(data=[0, 0, 1, 1]), G))

		# none on isolated nodes is ignored as well
		self.assertTrue(GCT.equalClustering(nk.Partition(data=[nk.none, 0, 0, nk.none]), nk.Partition(data=[0, 0, 0, 0]), G))

		# node 0 removed: zeta has as many entries as G has live nodes, but node 3 is past its end
		G.removeNode(0)
		with self.assertRaises(ValueError):
			GCT.equalClustering(nk.Partition(data=[0, 0, 0]), nk.Partition(data=[0, 0, 0, 0]), G)

		with self.assertRaises(TypeError):
			GCT.equalClustering(None, nk.Partition(0), G)
		with self.assertRaises(TypeError):
			GCT.equalClustering(nk.Partition(0), None, G)
		with self.assertRaises(TypeError):
			GCT.equalClustering(nk.Partition(0), nk.Partition(0), None)

		# empty graph and empty partitions: nothing to compare, so they are equal
		self.assertTrue(GCT.equalClustering(nk.Partition(0), nk.Partition(0), nk.Graph(0)))


if __name__ == "__main__":
	unittest.main()