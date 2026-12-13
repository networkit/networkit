#!/usr/bin/env python3
import unittest
import random
from copy import copy
import networkit as nk

class TestGraphTools(unittest.TestCase):
	def getSmallGraph(self, weighted=False, directed=False):
		G = nk.Graph(4, weighted, directed)
		G.addEdge(0, 1, 1.0)
		G.addEdge(0, 2, 2.0)
		G.addEdge(3, 1, 4.0)
		G.addEdge(3, 2, 5.0)
		G.addEdge(1, 2, 3.0)

		return G
	
	def testAppend(self):
		n1, n2 = 100, 50
		p1, p2 = 0.01, 0.05
		nodesToDelete = 20

		def testGraphs(G, G1, G2):
			self.assertEqual(G.numberOfNodes(), G1.numberOfNodes() + G2.numberOfNodes())
			self.assertEqual(G.numberOfEdges(), G1.numberOfEdges() + G2.numberOfEdges())
			self.assertEqual(G.isDirected(), G1.isDirected())
			self.assertEqual(G.isDirected(), G2.isDirected())
			self.assertEqual(G.isWeighted(), G1.isWeighted())
			self.assertEqual(G.isWeighted(), G2.isWeighted())

			nodeMap = {}
			v = G1.upperNodeIdBound()
			for u in range(G2.upperNodeIdBound()):
				if G2.hasNode(u):
					nodeMap[u] = v
					v += 1

			G1.forNodes(lambda u: self.assertTrue(G.hasNode(u)))
			G1.forEdges(lambda u, v, w, eid: self.assertTrue(G.hasEdge(u, v)))
			G2.forNodes(lambda u: self.assertTrue(G.hasNode(nodeMap[u])))
			G2.forEdges(lambda u, v, w, eid: self.assertTrue(G.hasEdge(nodeMap[u], nodeMap[v])))

		for seed in range(1, 4):
			nk.setSeed(seed, False)
			random.seed(seed)
			for directed in [True, False]:
				for weighted in [True, False]:
					G1 = nk.generators.ErdosRenyiGenerator(n1, p1, directed).generate()
					G2 = nk.generators.ErdosRenyiGenerator(n2, p2, directed).generate()
					if weighted:
						nk.graphtools.randomizeWeights(G1)
						nk.graphtools.randomizeWeights(G2)

					G = copy(G1)
					nk.graphtools.append(G, G2)
					testGraphs(G, G1, G2)

					for _ in range(nodesToDelete):
						G1.removeNode(nk.graphtools.randomNode(G1))
						G2.removeNode(nk.graphtools.randomNode(G2))
						G3 = copy(G1)
						nk.graphtools.append(G3, G2)
						testGraphs(G3, G1, G2)
	
	def testAugmentedGraph(self):
		nk.engineering.setSeed(42, False)
		n = 20
		G = nk.generators.ErdosRenyiGenerator(n, 0.3).generate()
		augG, root = nk.graphtools.createAugmentedGraph(G);

		self.assertTrue(augG.hasNode(root));
		self.assertEqual(n + 1, augG.numberOfNodes());
		self.assertEqual(G.numberOfEdges() + n, augG.numberOfEdges());
		self.assertEqual(n, augG.degree(root));
	
	def testCopyNodes(self):
		def checkNodes(G, GCopy):
			self.assertEqual(G.isDirected(), GCopy.isDirected())
			self.assertEqual(G.isWeighted(), GCopy.isWeighted())
			self.assertEqual(GCopy.numberOfEdges(), 0)
			for u in range(G.upperNodeIdBound()):
				self.assertEqual(G.hasNode(u), GCopy.hasNode(u))

		for directed in [True, False]:
			for weighted in [True, False]:
				G = self.getSmallGraph(weighted, directed)
				GCopy = nk.graphtools.copyNodes(G)
				checkNodes(G, GCopy)

				for _ in range(1, G.numberOfNodes()):
					G.removeNode(nk.graphtools.randomNode(G))
					GCopy = nk.graphtools.copyNodes(G)
					checkNodes(G, GCopy)

	def testDensity(self):
		def doTest(G):
			d = nk.graphtools.density(G)
			self.assertGreaterEqual(d, 0)
			self.assertEqual(
					d > 0,
					G.numberOfNodes() >= 1 and G.numberOfEdges() - G.numberOfSelfLoops() > 0)

		n, p = 100, 0.1
		for seed in range(1, 4):
			for directed in [True, False]:
				for weighted in [True, False]:
					G = nk.generators.ErdosRenyiGenerator(n, p, directed).generate()
					if weighted:
						G = nk.graphtools.toWeighted(G)
					doTest(G)

					for _ in range(n):
						G.removeNode(nk.graphtools.randomNode(G))
						doTest(G)
				
	def testGraphTranspose(self):
		for seed in range(1, 4):
			nk.setSeed(seed, True)
			random.seed(seed)
			G = nk.generators.ErdosRenyiGenerator(100, 0.2, True).generate()

			for _ in range(20):
				u = nk.graphtools.randomNode(G)
				if not G.hasEdge(u, u):
					G.addEdge(u, u)

			# Delete a few nodes
			for _ in range(10):
				G.removeNode(nk.graphtools.randomNode(G))
			self.assertGreater(G.numberOfSelfLoops(), 0)

			# Assign random weights
			GWeighted = copy(G)
			nk.graphtools.randomizeWeights(GWeighted)

			GWeighted.indexEdges()
			GTrans = nk.graphtools.transpose(GWeighted)

			def checkGWeightedEdges(u, v, w, eid):
				self.assertEqual(GWeighted.edgeId(u, v), GTrans.edgeId(v, u))
				self.assertEqual(GWeighted.weight(u, v), GTrans.weight(v, u))
			GWeighted.forEdges(checkGWeightedEdges)

			def checkGTransEdges(v, u, w, eid):
				self.assertEqual(GWeighted.edgeId(u, v), GTrans.edgeId(v, u))
				self.assertEqual(GWeighted.weight(u, v), GTrans.weight(v, u))
			GTrans.forEdges(checkGTransEdges)

			for u in range(GWeighted.upperNodeIdBound()):
				self.assertEqual(GWeighted.hasNode(u), GTrans.hasNode(u))

			self.assertEqual(GWeighted.numberOfNodes(), GTrans.numberOfNodes())
			self.assertEqual(GWeighted.upperNodeIdBound(), GTrans.upperNodeIdBound())
			self.assertEqual(GWeighted.numberOfEdges(), GTrans.numberOfEdges())
			self.assertEqual(GWeighted.upperEdgeIdBound(), GTrans.upperEdgeIdBound())
			self.assertEqual(GWeighted.numberOfSelfLoops(), GTrans.numberOfSelfLoops())
	
	def testMaxDegree(self):
		n = 100
		p = 0.2
		edgeUpdates = 10

		def computeMaxDeg(G, weighted = False, inDegree = False):
			nodes = []
			G.forNodes(lambda u: nodes.append(u))
			maxDeg = 0
			def getDegree(u):
				if weighted:
					return G.weightedDegreeIn(u) if inDegree else G.weightedDegree(u)
				return G.degreeIn(u) if inDegree else G.degreeOut(u)

			for u in nodes:
				maxDeg = max(maxDeg, getDegree(u))

			return maxDeg

		def doTest(G):
			self.assertEqual(nk.graphtools.maxDegree(G), computeMaxDeg(G, False))
			self.assertEqual(nk.graphtools.maxInDegree(G), computeMaxDeg(G, False, True))
			self.assertEqual(nk.graphtools.maxWeightedDegree(G), computeMaxDeg(G, True))
			self.assertEqual(nk.graphtools.maxWeightedInDegree(G), computeMaxDeg(G, True, True))

		for seed in range(1, 4):
			nk.setSeed(seed, False)
			for directed in [True, False]:
				for weighted in [True, False]:
					G = nk.generators.ErdosRenyiGenerator(n, p, directed).generate()
					if weighted:
						G = nk.graphtools.toWeighted(G)

					doTest(G)
					for _ in range(edgeUpdates):
						e = nk.graphtools.randomEdge(G)
						G.removeEdge(e[0], e[1])
						doTest(G)

					for _ in range(edgeUpdates):
						e = nk.graphtools.randomNode(G), nk.graphtools.randomNode(G)
						while G.hasEdge(e[0], e[1]):
							e = nk.graphtools.randomNode(G), nk.graphtools.randomNode(G)
						G.addEdge(e[0], e[1])
						doTest(G)

	def testMerge(self):
		n1, n2 = 100, 150
		p1, p2 = 0.01, 0.05

		def testGraphs (Gorig, Gmerge, G1):
			for u in range(max(Gorig.upperNodeIdBound(), G1.upperNodeIdBound())):
				self.assertEqual(Gmerge.hasNode(u), Gorig.hasNode(u) or G1.hasNode(u))

			Gorig.forEdges(lambda u, v, w, eid: self.assertTrue(Gmerge.hasEdge(u, v)))
			G1.forEdges(lambda u, v, w, eid: self.assertTrue(Gmerge.hasEdge(u, v)))

			def checkEdges(u, v, w, eid):
				if Gorig.hasNode(u) and Gorig.hasNode(v) and Gorig.hasEdge(u, v):
					self.assertEqual(Gorig.weight(u, v), w)
				else:
					self.assertEqual(G1.weight(u, v), w)
			Gmerge.forEdges(checkEdges)

		for seed in range(1, 4):
			nk.setSeed(seed, False)
			random.seed(seed)
			for directed in [True, False]:
				for weighted in [True, False]:
					Gorig = nk.generators.ErdosRenyiGenerator(n1, p1, directed).generate()
					G1 = nk.generators.ErdosRenyiGenerator(n2, p2, directed).generate()
					if weighted:
						nk.graphtools.randomizeWeights(Gorig)
						nk.graphtools.randomizeWeights(G1)
					Gmerge = copy(Gorig)
					nk.graphtools.merge(Gmerge, G1)
					testGraphs(Gorig, Gmerge, G1)					

	def testRandomNode(self):
		for directed in [True, False]:
			for weighted in [True, False]:
				G = self.getSmallGraph(weighted, directed)
				for i in range(10):
					self.assertTrue(G.hasNode(nk.graphtools.randomNode(G)))
				n = G.numberOfNodes()
				for i in range(n):
					G.removeNode(i)
				self.assertEqual(nk.graphtools.randomNode(G), nk.none)

	def testRandomNodesTooMany(self):
		# n > numberOfNodes() was guarded only by an assert (hang/OOB in release).
		G = nk.Graph(2)
		G.addEdge(0, 1)
		self.assertRaises(ValueError, nk.graphtools.randomNodes, G, 3)
		self.assertRaises(ValueError, nk.graphtools.randomNodes, nk.Graph(0), 1)

	def testRandomNeighbor(self):
		for directed in [True, False]:
			for weighted in [True, False]:
				G = self.getSmallGraph(weighted, directed)
				for i in range(10):
					u = nk.graphtools.randomNode(G)
					v = nk.graphtools.randomNeighbor(G, u)
					self.assertNotEqual(G.degree(u) == 0, G.hasNode(v))

	def testRandomEdge(self):
		for directed in [True, False]:
			for weighted in [True, False]:
				G = self.getSmallGraph(weighted, directed)
				for i in range(10):
					u, v = nk.graphtools.randomEdge(G)
					self.assertTrue(G.hasEdge(u, v))

	def testRandomEdges(self):
		for directed in [True, False]:
			for weighted in [True, False]:
				G = self.getSmallGraph(weighted, directed)
				for i in range(10):
					randomEdges = nk.graphtools.randomEdges(G, 5)
					for u, v in randomEdges:
						self.assertTrue(G.hasEdge(u, v))

	def testRemoveEdgesFromIsolatedSet(self):
		n = 6

		def generateTwoComponents(directed, weighted):
			G = nk.Graph(n, directed, weighted)
			G.addEdge(0, 1)
			G.addEdge(1, 2)
			G.addEdge(2, 0)

			G.addEdge(3, 4)
			G.addEdge(4, 5)
			G.addEdge(5, 3)

			return G

		for directed in [True, False]:
			for weighted in [True, False]:
				G = generateTwoComponents(directed, weighted)
				nk.graphtools.removeEdgesFromIsolatedSet(G, [0, 1, 2])
				self.assertEqual(G.numberOfEdges(), 3)
				self.assertTrue(G.hasEdge(3, 4))
				self.assertTrue(G.hasEdge(4, 5))
				self.assertTrue(G.hasEdge(5, 3))
				nk.graphtools.removeEdgesFromIsolatedSet(G, [3, 4, 5])
				self.assertEqual(G.numberOfEdges(), 0)					

	def testSize(self):
		def doTest(G):
			(n, m) = nk.graphtools.size(G)
			self.assertEqual(G.numberOfNodes(), n)
			self.assertEqual(G.numberOfEdges(), m)

		n, p = 100, 0.1
		for seed in range(1, 4):
			for directed in [True, False]:
				for weighted in [True, False]:
					G = nk.generators.ErdosRenyiGenerator(n, p, directed).generate()
					if weighted:
						G = nk.graphtools.toWeighted(G)
					doTest(G)

					for _ in range(10):
						G.removeNode(nk.graphtools.randomNode(G))
						doTest(G)

					for _ in range(10):
						if G.numberOfEdges() == 0:
							break
						u, v = nk.graphtools.randomEdge(G)
						G.removeEdge(u, v)
						doTest(G)

	def testSortEdgesByWeight(self):
		def checkSortedEdges(g, decreasing):
			for u in g.iterNodes():
				prevNode = g.numberOfNodes() if decreasing else -1
				prevWeight = 2 if decreasing else 0

				for v in g.iterNeighbors(u):
					w = g.weight(u, v)
					if decreasing:
						if w == prevWeight:
							self.assertLess(prevNode, v)
						else:
							self.assertLess(w, prevWeight)
					else:
						if w == prevWeight:
							self.assertLess(prevNode, v)
						else:
							self.assertGreater(w, prevWeight)

					prevNode, prevWeight = v, w

		def doTest(g):
			nk.graphtools.sortEdgesByWeight(g, False)
			checkSortedEdges(g, False)
			nk.graphtools.sortEdgesByWeight(g, True)
			checkSortedEdges(g, True)

		g = nk.readGraph('input/PGPgiantcompo.graph', nk.Format.METIS)
		g.removeSelfLoops()
		g.removeMultiEdges()

		# Test unweighted
		doTest(g)

		random.seed(1)
		nk.graphtools.randomizeWeights(g)
		e = nk.graphtools.randomEdge(g)

		# Test weighted
		doTest(g)
	
	def testSubgraphFromNodesUndirected(self):
		G = self.getSmallGraph(True, False)

		nodes = set([0])
		res = nk.graphtools.subgraphFromNodes(G, nodes)
		self.assertTrue(res.isWeighted())
		self.assertFalse(res.isDirected())
		self.assertEqual(res.numberOfNodes(), 1)
		self.assertEqual(res.numberOfEdges(), 0)

		res = nk.graphtools.subgraphAndNeighborsFromNodes(G, nodes, True)

		self.assertEqual(res.numberOfNodes(), 3)
		self.assertEqual(res.numberOfEdges(), 2) # 0-1, 0-2, NOT 1-2

		self.assertEqual(G.weight(0, 1), 1.0)
		self.assertEqual(G.weight(0, 2), 2.0)

		nodes = set([0, 1])
		res = nk.graphtools.subgraphFromNodes(G, nodes)
		self.assertEqual(res.numberOfNodes(), 2)
		self.assertEqual(res.numberOfEdges(), 1) # 0 - 1

		res = nk.graphtools.subgraphAndNeighborsFromNodes(G, nodes, True)
		self.assertEqual(res.numberOfNodes(), 4)
		self.assertEqual(res.numberOfEdges(), 4) # 0-1, 0-2, 1-2, 1-3

	def testSubgraphFromNodesDirected(self):
		G = self.getSmallGraph(True, True)

		nodes = set([0])
		res = nk.graphtools.subgraphFromNodes(G, nodes)

		self.assertTrue(res.isWeighted())
		self.assertTrue(res.isDirected())

		self.assertEqual(res.numberOfNodes(), 1)
		self.assertEqual(res.numberOfEdges(), 0)

		nodes = set([0])
		res = nk.graphtools.subgraphAndNeighborsFromNodes(G, nodes, True)
		self.assertEqual(res.numberOfNodes(), 3)
		self.assertEqual(res.numberOfEdges(), 2) # 0->1, 0->2, NOT 1->2

		nodes = set([0, 1])
		res = nk.graphtools.subgraphFromNodes(G, nodes)
		self.assertEqual(res.numberOfNodes(), 2)
		self.assertEqual(res.numberOfEdges(), 1) # 0 -> 1

		nodes = set([0, 1])
		res = nk.graphtools.subgraphAndNeighborsFromNodes(G, nodes, True)
		self.assertEqual(res.numberOfNodes(), 3)
		self.assertEqual(res.numberOfEdges(), 3) # 0->1, 0->2, 1->2

		nodes = set([0, 1])
		res = nk.graphtools.subgraphAndNeighborsFromNodes(G, nodes, True, True)
		self.assertEqual(res.numberOfNodes(), 4)
		self.assertEqual(res.numberOfEdges(), 4) # 0->1, 0->2, 1->2, 3->1

	def testToUndirected(self):
		n = 200
		p = 0.2

		def testGraphs(G, G1):
			self.assertEqual(G.numberOfNodes(), G1.numberOfNodes())
			self.assertEqual(G.upperNodeIdBound(), G1.upperNodeIdBound())
			edges = {(min(u, v), max(u, v)) for u, v in G.iterEdges()}
			self.assertEqual(len(edges), G1.numberOfEdges())
			self.assertEqual(G.upperEdgeIdBound(), G1.upperEdgeIdBound())
			self.assertEqual(G.isWeighted(), G1.isWeighted())
			self.assertNotEqual(G.isDirected(), G1.isDirected())
			self.assertEqual(G.hasEdgeIds(), G1.hasEdgeIds())

			def testEdges(u, v, w, eid):
				self.assertTrue(G1.hasEdge(u, v))
				if G.isWeighted() and u != v and G.hasEdge(v, u):
					w += G.weight(v, u)
				self.assertEqual(G1.weight(u, v), w)
			G.forEdges(testEdges)

		for seed in range(1, 4):
			nk.setSeed(seed, False)
			random.seed(seed)
			G = nk.generators.ErdosRenyiGenerator(n, p, True).generate()
			for weighted in [False, True]:
				if weighted:
					nk.graphtools.randomizeWeights(G)
				G1 = nk.graphtools.toUndirected(G)
				testGraphs(G, G1)

	def testToUnWeighted(self):
		n = 200
		p = 0.2

		def testGraphs(G, G1):
			self.assertEqual(G.numberOfNodes(), G1.numberOfNodes())
			self.assertEqual(G.upperNodeIdBound(), G1.upperNodeIdBound())
			self.assertEqual(G.numberOfEdges(), G1.numberOfEdges())
			self.assertNotEqual(G.isWeighted(), G1.isWeighted())
			self.assertEqual(G.isDirected(), G1.isDirected())
			self.assertEqual(G.hasEdgeIds(), G1.hasEdgeIds())

			def checkEdges(u, v, w, eid):
				self.assertTrue(G1.hasEdge(u, v))
				if G1.isWeighted():
					self.assertEqual(G1.weight(u, v), 1.0)
			G.forEdges(checkEdges)

		for seed in range(1, 4):
			nk.setSeed(seed, False)
			random.seed(seed)
			for directed in [True, False]:
				G = nk.generators.ErdosRenyiGenerator(n, p, directed).generate()

				G1 = nk.graphtools.toWeighted(G)
				testGraphs(G, G1)

				nk.graphtools.randomizeWeights(G)

				G1 = nk.graphtools.toUnweighted(G)
				testGraphs(G, G1)

	def testTopologicalSort(self):
		def generateGraph(directed):
			G = nk.Graph(5, False, directed)
			G.addEdge(0, 1)
			G.addEdge(0, 2)
			G.addEdge(2, 1)
			G.addEdge(1, 3)
			G.addEdge(4, 2)
			return G

		def generateMapping():
			mapping = {}
			mapping[0] = 0;
			mapping[1] = 1;
			mapping[2] = 2;
			mapping[4] = 3;
			return mapping

		def assertTopological(G, res):
			self.assertEqual(len(res), G.numberOfNodes())
			indices = {}
			for u in G.iterNodes():
				indices[u] = res.index(u)
			for u in G.iterNodes():
				for v in G.iterNeighbors(u):
					self.assertLess(indices[u], indices[v])
		
		G = generateGraph(False)
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G)

		G = generateGraph(True)
		res = nk.graphtools.topologicalSort(G)
		assertTopological(G, res)
		res2 = nk.graphtools.topologicalSort(G);
		self.assertEqual(res, res2);

		# create the cycle 3-4-2-1
		G.addEdge(3, 4)
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G);

		G.removeNode(3);
		res = nk.graphtools.topologicalSort(G)
		assertTopological(G, res)

		mapping = generateMapping()
		res = nk.graphtools.topologicalSort(G, mapping);
		assertTopological(G, res)

		mapping[5] = 4;
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G, mapping)

		# make mapping non-continuous  
		mapping = generateMapping()
		mapping[1] = 4
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G, mapping, True)

		mapping = generateMapping()
		del mapping[1];
		mapping[5] = 5;
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G, mapping, True)
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G, mapping)

		# make mapping non-injective
		mapping = generateMapping()
		mapping[2] = 1
		with self.assertRaises(Exception):
			nk.graphtools.topologicalSort(G, mapping, True)

	def testVolume(self):
		for directed in [True, False]:
			for weighted in [True, False]:
				G = self.getSmallGraph(weighted, directed)

				# Test total volume
				v1 = nk.graphtools.volume(G)
				mod = 1.0 if G.isDirected() else 2.0;
				baseG = G.totalEdgeWeight() if G.isWeighted() else G.numberOfEdges();
				self.assertEqual(v1, mod * baseG)

				# Test partial volume
				nodes = [nk.graphtools.randomNode(G)]
				v2 = nk.graphtools.inVolume(G, nodes)
				v3 = nk.graphtools.volume(G, nodes)
				self.assertLessEqual(v2, v1)
				self.assertLessEqual(v3, v1)			

	def testIsBipartiteDirectedGraphThrows(self):
		G = nk.Graph(0, False, True)
		with self.assertRaises(RuntimeError):
			nk.graphtools.isBipartite(G)

	def testIsBipartiteEmptyGraph(self):
		self.assertTrue(nk.graphtools.isBipartite(nk.Graph()))

	def testIsBipartiteSingletonNodesGraph(self):
		self.assertTrue(nk.graphtools.isBipartite(nk.Graph(1)))
		self.assertTrue(nk.graphtools.isBipartite(nk.Graph(2)))
		self.assertTrue(nk.graphtools.isBipartite(nk.Graph(3)))

	def testIsBipartiteBinaryTreeGraph(self):
		# 7-nodes binary tree:
		#        0
		#      /   \
		#     1     2
		#    / \   / \
		#   3   4 5   6
		G = nk.Graph(7)

		G.addEdge(0, 1)
		G.addEdge(0, 2)

		G.addEdge(1, 3)
		G.addEdge(1, 4)

		G.addEdge(2, 5)
		G.addEdge(2, 6)

		self.assertTrue(nk.graphtools.isBipartite(G))

	def testIsBipartiteCompleteGraph(self):
		# Complete graph K3:
		#   0
		#  / \
		# 1---2
		G = nk.Graph(3)

		G.addEdge(0, 1)
		G.addEdge(0, 2)
		G.addEdge(1, 2)

		self.assertFalse(nk.graphtools.isBipartite(G))

	def testIsBipartiteCompleteBipartiteGraphK3_3(self):
		G = nk.Graph(6)
		G.addEdge(0, 3)
		G.addEdge(0, 4)
		G.addEdge(0, 5)
		G.addEdge(1, 3)
		G.addEdge(1, 4)
		G.addEdge(1, 5)
		G.addEdge(2, 3)
		G.addEdge(2, 4)
		G.addEdge(2, 5)

		self.assertTrue(nk.graphtools.isBipartite(G))

	def testIsBipartiteDeleteNode(self):
		G = nk.Graph(7)
		G.addEdge(0, 3)
		G.addEdge(0, 4)
		G.addEdge(0, 5)
		G.addEdge(1, 3)
		G.addEdge(1, 4)
		G.addEdge(1, 5)
		G.addEdge(2, 3)
		G.addEdge(2, 4)
		G.addEdge(2, 5)

		# make graph non-bipartite
		G.addEdge(0, 6)
		G.addEdge(5, 6)

		self.assertFalse(nk.graphtools.isBipartite(G))

		# remove node 6 to make graph bipartite again -> K_{3,3}
		G.removeNode(6)
		self.assertTrue(nk.graphtools.isBipartite(G))

	def testIsBipartiteDeleteAndRestoreNodes(self):
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(0, 2)
		G.addEdge(0, 3)
		G.addEdge(1, 2)
		G.addEdge(1, 3)
		G.addEdge(2, 3)

		self.assertFalse(nk.graphtools.isBipartite(G))

		G.removeNode(1)
		self.assertFalse(nk.graphtools.isBipartite(G))

		G.restoreNode(1)
		self.assertFalse(nk.graphtools.isBipartite(G))

		G.removeNode(2)
		self.assertTrue(nk.graphtools.isBipartite(G))

	def testMaxDegreeFunctionsDeletedNodes(self):
		G = nk.Graph(10, weighted=True)
		for u in range(9):
			G.addEdge(u, u + 1, 1.0)
		G.removeNode(5)
		self.assertEqual(nk.graphtools.maxDegree(G), 2)
		self.assertEqual(nk.graphtools.maxInDegree(G), 2)
		self.assertAlmostEqual(nk.graphtools.maxWeightedDegree(G), 2.0)
		self.assertAlmostEqual(nk.graphtools.maxWeightedInDegree(G), 2.0)

	def testIsBipartiteGrid5x5DistArchGraph(self):
		G = nk.readGraph("input/grid-5x5-dist-arch.graph", nk.Format.METIS)
		self.assertTrue(nk.graphtools.isBipartite(G))

	def testIsBipartiteAirfoil1Graph(self):
		G = nk.readGraph("input/airfoil1.graph", nk.Format.METIS)
		self.assertFalse(nk.graphtools.isBipartite(G))

	def testIsBipartiteHepThGraph(self):
		G = nk.readGraph("input/hep-th.graph", nk.Format.METIS)
		self.assertFalse(nk.graphtools.isBipartite(G))

	def testRandomNodesDeletedNodes(self):
		# alreadySelected used to be sized after the number of nodes while being indexed
		# by node id, which accessed memory out of bounds on graphs with deleted nodes.
		G = nk.Graph(300)
		for u in range(149):
			G.removeNode(u)
		for u, v in [(200, 201), (250, 251), (260, 261), (290, 291), (150, 151), (151, 152)]:
			G.addEdge(u, v)
		for _ in range(200):
			nodes = nk.graphtools.randomNodes(G, 5)
			self.assertEqual(len(nodes), 5)
			self.assertEqual(len(set(nodes)), 5)
			self.assertTrue(all(G.hasNode(u) for u in nodes))
	def testGetCompactedGraphInvalidMap(self):
		# Regression: incomplete maps dereferenced end() (release UB) and
		# out-of-range values produced OOB remapping; both now ValueError.
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(2, 3)
		self.assertRaises(ValueError, nk.graphtools.getCompactedGraph, G, {0: 0, 1: 1})
		self.assertRaises(
			ValueError, nk.graphtools.getCompactedGraph, G, {0: 0, 1: 1, 2: 2, 3: 99}
		)
		H = nk.graphtools.getCompactedGraph(G, {0: 0, 1: 1, 2: 2, 3: 3})
		self.assertEqual(H.numberOfNodes(), 4)
		self.assertEqual(H.numberOfEdges(), 2)

if __name__ == "__main__":
	unittest.main()
