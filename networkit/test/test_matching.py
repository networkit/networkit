#!/usr/bin/env python3

import random
import unittest
from copy import copy

import networkit as nk

class TestMatching(unittest.TestCase):

	def setUp(self):
		self.g = nk.readGraph("input/PGPgiantcompo.graph", nk.Format.METIS)
		self.gw = copy(self.g)
		nk.graphtools.randomizeWeights(self.gw)
	
	def hasUnmatchedNeighbors(self, g, m):
		for e in g.iterEdges():
			if not m.isMatched(e[0]) and not m.isMatched(e[1]):
				return True
		return False

	def testPathGrowingMatcher(self):
		def runAlgo(g):
			pgm = nk.matching.PathGrowingMatcher(self.g)
			pgm.run()
			m = pgm.getMatching()

		runAlgo(self.g)
		runAlgo(self.gw)

	def testPathGrowingMatcherNonPositiveWeights(self):
		# With a 0-sentinel bestNeighbor and a weight > 0 filter, non-positive edges
		# made the matcher pick node 0 (dead or non-adjacent); on an all-negative star
		# it matched node 0 with itself and never terminated.
		G = nk.Graph(4, weighted=True)
		G.addEdge(0, 1, 10.0)
		G.addEdge(2, 3, -1.0)
		pgm = nk.matching.PathGrowingMatcher(G)
		pgm.run()
		m = pgm.getMatching()
		self.assertTrue(m.isProper(G))
		self.assertEqual(m.size(G), 1)
		self.assertAlmostEqual(m.weight(G), 10.0)

		S = nk.Graph(4, weighted=True)
		S.addEdge(0, 1, -1.0)
		S.addEdge(0, 2, -2.0)
		S.addEdge(0, 3, -3.0)
		pgsm = nk.matching.PathGrowingMatcher(S)
		pgsm.run()
		ms = pgsm.getMatching()
		self.assertTrue(ms.isProper(S))
		self.assertEqual(ms.size(S), 0)

	def testPathGrowingMatcherEdgeScores(self):
		G = nk.Graph(5)
		G.addEdge(0,1)
		G.addEdge(2,1)
		G.addEdge(3,1)
		G.addEdge(2,4)
		G.indexEdges()
		edgeScores = [0.5, 1.5, 1.0, 2.0]
		pgmes = nk.matching.PathGrowingMatcher(G, edgeScores)
		pgmes.run()
		self.assertEqual(len(pgmes.getMatching().getVector()), 5)
	
	def testSuitorMatcher(self):

		def doTest(g):
			m1 = nk.matching.SuitorMatcher(g, False).run().getMatching()
			nk.graphtools.sortEdgesByWeight(g, True)
			self.assertTrue(m1.isProper(g))
			self.assertFalse(self.hasUnmatchedNeighbors(g, m1))

			m2 = nk.matching.SuitorMatcher(g, True).run().getMatching()
			self.assertTrue(m2.isProper(g))
			self.assertFalse(self.hasUnmatchedNeighbors(g, m2))
			for u in g.iterNodes():
				self.assertEqual(m1.mate(u), m2.mate(u))

		doTest(self.g)
		doTest(self.gw)

	def testMatching(self):
		#test all functions of abstract Matching class 
		m1 = nk.matching.Matching(4)
		G = nk.Graph(4)
		G.addEdge(0,1) # G: 0 -- 1
		G.addEdge(0,2) #	|
		G.addEdge(2,3) #	2 -- 3
		m1.match(0,1)
		m1.match(2,3)
		self.assertTrue(m1.isProper(G))
		self.assertTrue(m1.areMatched(0,1))
		self.assertTrue(m1.isMatched(0))
		self.assertTrue(m1.isMatched(1))
		self.assertEqual(m1.size(G), 2)
		self.assertEqual(m1.mate(1), 0)
		self.assertEqual(m1.weight(G), 2.0)
		G2=nk.Graph(2)#size of matching
		Par=m1.toPartition(G2)
		self.assertEqual(len(Par), 2)
		self.assertListEqual(m1.getVector(), [1, 0, 3, 2])
		m1.unmatch(0,1)
		self.assertFalse(m1.areMatched(0,1))	

	def testBMatching(self):
		#test all functions of BMatching class 
		G = nk.Graph(4, True, False)
		G.addEdge(0,1) # G: 0 -- 1
		G.addEdge(0,2) #	|
		G.addEdge(2,3) #	2 -- 3
		m1 = nk.matching.BMatching(G, [2,2,2,2])
		m1.match(0,1)
		m1.match(2,3)
		self.assertTrue(m1.isProper())
		self.assertTrue(m1.areMatched(0,1))
		self.assertEqual(m1.size(), 2)
		self.assertEqual(m1.weight(), 2.0)
		self.assertEqual(m1.getB(), [2,2,2,2])
		self.assertEqual(m1.getMatches(), [{1},{0},{3},{2}])
		m1.unmatch(0,1)
		self.assertFalse(m1.areMatched(0,1))
		m1.unmatch(0,2)
		self.assertTrue(m1.isUnmatched(0))

	def testBMatchingHoleGraph(self):
		H = nk.Graph(6)
		H.addEdge(4, 5)
		H.addEdge(2, 3)
		H.removeNode(0)
		H.removeNode(1)
		M = nk.matching.BMatching(H, [1] * H.upperNodeIdBound())
		M.match(4, 5)
		self.assertTrue(M.areMatched(4, 5))
		self.assertTrue(M.isProper())
		self.assertEqual(M.size(), 1)
		M.unmatch(4, 5)
		self.assertTrue(M.isUnmatched(4))

	def testBMatchingRaisesOnInvalidInput(self):
		H = nk.Graph(6)
		H.removeNode(0)
		with self.assertRaisesRegex(ValueError, "upperNodeIdBound"):
			nk.matching.BMatching(H, [1] * H.numberOfNodes())
		M = nk.matching.BMatching(H, [1] * H.upperNodeIdBound())
		for call in (lambda: M.match(0, 1), lambda: M.unmatch(0, 1),
				lambda: M.isUnmatched(0), lambda: M.areMatched(0, 1)):
			with self.assertRaisesRegex(ValueError, "not in the graph"):
				call()

		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.addEdge(0, 2)
		B = nk.matching.BMatching(G, [1, 1, 1])
		B.match(0, 1)
		with self.assertRaisesRegex(ValueError, "b-value"):
			B.match(0, 2)

		empty = nk.matching.BMatching()
		with self.assertRaisesRegex(RuntimeError, "not initialized"):
			empty.match(0, 1)

	# Test constructor passing int (BSuitorMatching)
	def testBSuitorMatchingInt(self):
		G = nk.readGraph("input/lesmis.graph")
		G.removeSelfLoops()
		G.removeMultiEdges()
		bsm = nk.matching.BSuitorMatcher(G, 2)
		bsm.run()
		M = bsm.getBMatching()
		self.assertTrue(M.isProper())

	# Test constructor passing list(int) (BSuitorMatching)
	def testBSuitorMatchingConstantList(self):
		G = nk.generators.BarabasiAlbertGenerator(5,10).generate()
		G.removeSelfLoops()
		G.removeMultiEdges()
		G = nk.graphtools.toWeighted(G)
		bsm = nk.matching.BSuitorMatcher(G, [2,2,2,2,2,2,2,2,2,2])
		bsm.run()
		M = bsm.getBMatching()
		self.assertTrue(M.isProper())

	# Test update (DynamicBSuitorMatching)
	def testDynamicBSuitorMatchingSingleUpdate(self):
		G = nk.readGraph("input/lesmis.graph")
		G.removeSelfLoops()
		G.removeMultiEdges()
		dyn_bsm = nk.matching.DynamicBSuitorMatcher(G, 2)
		dyn_bsm.run()
		rem_edge = nk.graphtools.randomEdge(G)
		weight = G.weight(rem_edge[0], rem_edge[1])
		G.removeEdge(rem_edge[0], rem_edge[1])
		event = nk.dynamics.GraphEvent(nk.dynamics.GraphEvent.EDGE_REMOVAL, rem_edge[0], rem_edge[1], weight)
		dyn_bsm.update(event)
		dyn_bsm.buildBMatching()
		M1 = dyn_bsm.getBMatching().getMatches()
		M2 = nk.matching.BSuitorMatcher(G,2).run().getBMatching().getMatches()
		self.assertEqual(M1, M2)

if __name__ == "__main__":
	unittest.main()
