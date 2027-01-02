#!/usr/bin/env python3
import numpy as np
import random
import math
import sys
import unittest

import networkit as nk

class TestDistance(unittest.TestCase):

	def setUp(self):
		self.L = nk.readGraph("input/looptest1.gml", nk.Format.GML) #without self-loops
		self.LL = nk.readGraph("input/looptest2.gml", nk.Format.GML) #with self-loops sprinkled in

	def testAsArrayAPSP(self):
		nk.engineering.setSeed(1, True)
		random.seed(1)
		for directed in [True, False]:
			for weighted in [True, False]:
				g = nk.generators.ErdosRenyiGenerator(100, 0.15, directed).generate()
				if weighted:
					g = nk.graphtools.toWeighted(g)
					g.forEdges(lambda u, v, ew, eid: g.setWeight(u, v, random.random()))
				apsp = nk.distance.APSP(g)
				apsp.run()
				listDistances = apsp.getDistances()
				arrayDistances = apsp.getDistances(asarray=True)
				self.assertIsInstance(listDistances, list)
				self.assertIsInstance(arrayDistances, np.ndarray)
				np.testing.assert_allclose(listDistances, arrayDistances)
	
	def testAStar(self):
		# Builds a mesh graph with the given number of rows and columns
		def buildMesh(rows, cols):
			G = nk.Graph(rows * cols, False, False)
			for i in range(rows):
				for j in range(cols):
					if j < cols - 1:
						G.addEdge(i * cols + j, i * cols + j + 1)
					if i < rows - 1:
						G.addEdge(i * cols + j, (i + 1) * cols + j)
			return G

		# Test the AStar algorithm on a mesh with the given number of rows and columns
		def testMesh(rows, cols):
			G = buildMesh(rows, cols)

			# Test A* on the given source-target pair
			def testPair(s, t):

				# Some distance heuristics:

				# Always returns 0, A* degenerates to Dijkstra
				def zeroDist(u):
					return 0

				# Returns the exact distance from u to the target
				def exactDist(u):
					rowU = int(u / cols)
					colU = int(u % cols)
					rowT = int(t / cols)
					colT = int(t % cols)
					return abs(rowU - rowT) + abs(colU - colT)

				# Returns the eucledian distance from u to the target
				def eucledianDist(u):
					rowT = int(t / cols)
					colT = int(t % cols)
					rowDiff = abs(int(u / cols) - rowT)
					colDiff = abs(int(u % cols) - rowT)
					return (rowDiff**2 + colDiff**2)**.5

				# Use BFS as ground truth
				bfs = nk.distance.BFS(G, s, True, False, t).run()

				# Test A* on all the heuristics
				for heu in [zeroDist, exactDist, eucledianDist]:
					heuristics = [heu(u) for u in range(G.numberOfNodes())]
					astar = nk.distance.AStar(G, heuristics, s, t, True)
					astar.run()

					# Test distance of target
					self.assertEqual(astar.getDistance(), bfs.distance(t))

					# Test path
					path = astar.getPath()
					self.assertEqual(len(path), len(bfs.getPath(t)) - 2)
					if len(path) == 0:
						continue
					for i in range(len(path) - 1):
						self.assertTrue(G.hasEdge(path[i], path[i + 1]))

			# Iterate over all possible source-target pairs
			G.forNodePairs(testPair)

		# Test some meshes
		testMesh(10, 10)
		testMesh(21, 5)
		testMesh(9, 18)
		testMesh(7, 1)
	
	def testAlgebraicDistance(self):
		nk.setSeed(42, True)
		g=nk.Graph(5, directed=False, weighted=False)
		g.addEdge(0,1)
		g.addEdge(2,3)
		g.addEdge(3,4)
		g.indexEdges()
		alge = nk.distance.AlgebraicDistance(g, withEdgeScores=True)
		alge.preprocess()
		res = [0.0, 2.053536340973494e-09, 2.0535364519957966e-09]
		for i in range(len(res)):
			self.assertAlmostEqual(alge.getEdgeScores()[i], res[i], delta=0.01)
		self.assertAlmostEqual(alge.distance(2,4), 4.107072792969291e-09, delta=0.01)			
		
	def testCommuteTimeDistanceApprox(self):
		g=nk.Graph(5, directed=False, weighted=False)
		g.addEdge(0,1)
		g.addEdge(4,1)
		g.addEdge(2,3)
		g.addEdge(3,4)
		g.indexEdges()
		ctd = nk.distance.CommuteTimeDistance(g)
		ctd.runApproximation()
		self.assertAlmostEqual(ctd.distance(2,4), 4.0990815830507925, delta=0.5)

	def testCommuteTimeDistanceParallelApprox(self):
		g=nk.Graph(5, directed=False, weighted=False)
		g.addEdge(0,1)
		g.addEdge(4,1)
		g.addEdge(2,3)
		g.addEdge(3,4)
		g.indexEdges()
		ctd = nk.distance.CommuteTimeDistance(g)
		ctd.runParallelApproximation()
		self.assertAlmostEqual(ctd.distance(1,4), 2.8284089376767025, delta=0.5)

	def testCommuteTimeDistanceSinglePair(self):
		g=nk.Graph(5, directed=False, weighted=False)
		g.addEdge(0,1)
		g.addEdge(4,1)
		g.addEdge(2,3)
		g.addEdge(3,4)
		g.indexEdges()
		ctd = nk.distance.CommuteTimeDistance(g).run()
		ctd.runSinglePair(2,4)
		self.assertAlmostEqual(ctd.distance(2,4), 4.0, delta=0.5)

	def testCommuteTimeDistanceSingleSource(self):
		g=nk.Graph(5, directed=False, weighted=False)
		g.addEdge(0,1)
		g.addEdge(4,1)
		g.addEdge(2,3)
		g.addEdge(3,4)
		g.indexEdges()
		ctd = nk.distance.CommuteTimeDistance(g).run()
		ctd.runSingleSource(3)
		self.assertAlmostEqual(ctd.distance(1,3), 4.0, delta=0.5)

	def testDiameterRange(self):
		D = nk.distance.Diameter(self.LL, nk.distance.DiameterAlgo.ESTIMATED_RANGE, error = 0.01)
		D.run()
		self.assertTupleEqual(D.getDiameter(), (5,5))

	def testDiameterSamples(self):		
		D = nk.distance.Diameter(self.LL, nk.distance.DiameterAlgo.ESTIMATED_SAMPLES, nSamples = 100)
		D.run()
		self.assertTupleEqual(D.getDiameter(), (10,0))


	def testDiameterRangeExact(self):		
		D = nk.distance.Diameter(self.LL, nk.distance.DiameterAlgo.EXACT)
		D.run()
		self.assertTupleEqual(D.getDiameter(), (5,0))

	def testNeighborhoodFunctionHeuristicSingleNode(self):
		# run() never terminated (and wrote out of bounds) for a single-node graph.
		G = nk.Graph(1)
		nfh = nk.distance.NeighborhoodFunctionHeuristic(G)
		nfh.run()
		self.assertEqual(len(nfh.getNeighborhoodFunction()), 0)

	def testEccentricity(self):
		E = nk.distance.Eccentricity()
		E.getValue(self.LL, 0)

	def testEffectiveDiameter(self):
		algo = nk.distance.EffectiveDiameter(self.L)
		algo.run()
		self.assertEqual(algo.getEffectiveDiameter(), 4.0)

	def testEffectiveDiameterInvalidRatio(self):
		with self.assertRaisesRegex(ValueError, r"ratio must be in \(0, 1\]"):
			nk.distance.EffectiveDiameter(self.L, 1.5)

	def testApproxEffectiveDiameter(self):
		algo = nk.distance.EffectiveDiameterApproximation(self.L)
		algo.run()
		self.assertAlmostEqual(algo.getEffectiveDiameter(), 3.55, delta=1)

	def testApproxHopPlot(self):
		algo = nk.distance.HopPlotApproximation(self.L)
		algo.run()
		self.assertAlmostEqual(len(algo.getHopPlot()), 6, delta=2)

	def testNeighborhoodFunction(self):
		algo = nk.distance.NeighborhoodFunction(self.L)
		algo.run()
		self.assertListEqual(algo.getNeighborhoodFunction(), [24, 44, 60, 70, 72])

	def testApproxNeighborhoodFunction(self):
		algo = nk.distance.NeighborhoodFunctionApproximation(self.L)
		algo.run()
		self.assertEqual(len(algo.getNeighborhoodFunction()), 5)

	def testApproxNeighborhoodFunctionHeuristic(self):
		algo = nk.distance.NeighborhoodFunctionHeuristic(self.L)
		algo.run()
		self.assertEqual(algo.getNeighborhoodFunction(), [24, 42, 62, 73, 72])
	
	def genERGraphs(self, n = 100, p = 0.15, seed = 42):
		nk.engineering.setSeed(seed, True)
		random.seed(seed)
		for directed in [True, False]:
			for weighted in [True, False]:
				g = nk.generators.ErdosRenyiGenerator(100, 0.15, directed).generate()
				if weighted:
					g = nk.graphtools.toWeighted(g)
					g.forEdges(lambda u, v, ew, eid: g.setWeight(u, v, random.random()))
				yield g

	def testAsArraySPSP(self):
		nk.engineering.setSeed(1, True)
		random.seed(1)
		for directed in [True, False]:
			for weighted in [True, False]:
				g = nk.generators.ErdosRenyiGenerator(100, 0.15, directed).generate()
				if weighted:
					g = nk.graphtools.toWeighted(g)
					g.forEdges(lambda u, v, ew, eid: g.setWeight(u, v, random.random()))
				spsp = nk.distance.SPSP(g, [0,1,2,3,4])
				spsp.run()
				listDistances = spsp.getDistances()
				arrayDistances = spsp.getDistances(asarray=True)
				self.assertIsInstance(listDistances, list)
				self.assertIsInstance(arrayDistances, np.ndarray)
				np.testing.assert_allclose(listDistances, arrayDistances)
	
	def testSPSP(self):
		for g in self.genERGraphs():
			for nSources in [1, 10, 50]:
				sources = nk.graphtools.randomNodes(g, nSources)
				spsp = nk.distance.SPSP(g, sources)
				spsp.run()
				dists = spsp.getDistances()
				self.assertEqual(len(dists), nSources)
				for distList in dists:
					self.assertEqual(len(distList), g.numberOfNodes())

				for nTargets in [1, 50, 100]:
					targets = nk.graphtools.randomNodes(g, nTargets)
					spsp = nk.distance.SPSP(g, sources, targets)
					spsp.run()
					dists = spsp.getDistances()
					self.assertEqual(len(dists), nSources)
					for distList in dists:
						self.assertEqual(len(distList), nTargets)

	def testMultiTargetSTSP(self):
		for g in self.genERGraphs():
			source = nk.graphtools.randomNode(g)
			for nTargets in [1, 10, 50]:
				targets = nk.graphtools.randomNodes(g, nTargets)
				algo = None
				if g.isWeighted():
					algo = nk.distance.MultiTargetDijkstra(g, source, targets)
				else:
					algo = nk.distance.MultiTargetBFS(g, source, targets)
				algo.setSource(source)
				algo.setTarget(targets[nTargets-1])
				algo.run()
				self.assertLessEqual(len(algo.getPredecessors()),g.numberOfNodes())

	def testSSSP(self):
		for g in self.genERGraphs():
			source = nk.graphtools.randomNode(g)
			for nTargets in [1, 10, 50]:
				targets = nk.graphtools.randomNodes(g, nTargets)
				algo = None
				if g.isWeighted():
					algo = nk.distance.Dijkstra(g, source, targets, storeNodesSortedByDistance = True)
				else:
					algo = nk.distance.BFS(g, source, targets)
				algo.setSource(source)	
				algo.setTarget(targets[nTargets-1])
				algo.run()
				self.assertLessEqual(len(algo.getPredecessors(source)),g.numberOfNodes())
				self.assertLessEqual(len(targets),len(algo.getDistances()))
				self.assertLessEqual(len(algo.getPaths(targets[nTargets-1])),g.numberOfNodes())
				if g.isWeighted():
					self.assertLessEqual(len(algo.getNodesSortedByDistance()), g.numberOfNodes())
				self.assertLessEqual(1.0, algo.numberOfPaths(targets[nTargets-1]))

	def testMultiTargetGetDistance(self):
		# STSP::getDistance() returned an uninitialized value for multi-target
		# searches: always 0.0, even when no target was reachable.
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		b = nk.distance.MultiTargetBFS(G, 0, [3])
		b.run()
		self.assertEqual(b.getDistance(), sys.float_info.max)
		d = nk.distance.MultiTargetDijkstra(G, 0, [3])
		d.run()
		self.assertEqual(d.getDistance(), sys.float_info.max)
		c = nk.distance.MultiTargetBFS(G, 0, [2])
		c.run()
		self.assertEqual(c.getDistance(), 2.0)

	def testDijkstraTargetInNodesSortedByDistance(self):
		g = nk.Graph(4, weighted=True, directed=True)
		g.addEdge(0, 1, 1.0)
		g.addEdge(1, 2, 2.0)
		g.addEdge(2, 3, 3.0)

		algo = nk.distance.Dijkstra(g, 0, storePaths=True, storeNodesSortedByDistance=True, target=2)
		algo.run()
		self.assertEqual(algo.getNodesSortedByDistance(), [0, 1, 2])

		algo.setTarget(0)
		algo.run()
		self.assertEqual(algo.getNodesSortedByDistance(), [0])

	def testDynSSSP(self):
		for g in self.genERGraphs():
			source = nk.graphtools.randomNode(g)
			for nTargets in [1, 10, 50]:
				targets = nk.graphtools.randomNodes(g, nTargets)
				if g.isWeighted():
					algoDyn = nk.distance.DynDijkstra(g, source)
				else:
					algoDyn = nk.distance.DynBFS(g, source)
				algoDyn.run()
				if not g.isWeighted():
					batch = [nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 3, 7, 1.0)]
					batch.append(nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 1, 5, 1.0))
					algoDyn.updateBatch(batch)
					self.assertIsInstance(algoDyn.modified(), bool)

	def testPrunedLandmarkLabeling(self):
		for g in self.genERGraphs():
			pll = nk.distance.PrunedLandmarkLabeling(g)
			pll.run()

			if g.isWeighted():
				g = nk.graphtools.toUnweighted(g)
			apsp = nk.distance.APSP(g)
			apsp.run()

			for u in g.iterNodes():
				for v in g.iterNodes():
					if apsp.getDistance(u, v) > g.numberOfNodes():
						self.assertEqual(pll.query(u, v), nk.none)
					else:
						self.assertEqual(pll.query(u, v), int(apsp.getDistance(u, v)))

	def testDynPrunedLandmarkLabeling(self):
		# 0       3
		#  \     / \
		#   1---2   4

		g = nk.Graph(5, False, False)
		for e in [[0, 1], [2, 3], [3, 4]]:
			g.addEdge(e[0], e[1])

		pll = nk.distance.DynPrunedLandmarkLabeling(g)
		pll.run()

		self.assertEqual(pll.query(0, 1), 1)
		self.assertEqual(pll.query(0, 2), nk.none)

		g.addEdge(1, 2)
		pll.update(nk.dynamics.GraphEvent(
			nk.dynamics.GraphEventType.EDGE_ADDITION, 1, 2, 1))

		self.assertEqual(pll.query(0, 1), 1)
		self.assertEqual(pll.query(2, 4), 2)

		g.removeEdge(2, 3)
		pll.update(nk.dynamics.GraphEvent(
			nk.dynamics.GraphEventType.EDGE_REMOVAL, 2, 3, 1))

		self.assertEqual(pll.query(0, 2), 2)
		self.assertEqual(pll.query(2, 4), nk.none)

	def testDynPrunedLandmarkLabelingDirectedEdgeRemoval(self):
		# 0 -> 1 -> 2 and a longer path 0 -> 3 -> 4 -> 2.
		g = nk.Graph(5, False, True)
		for e in [[0, 1], [1, 2], [0, 3], [3, 4], [4, 2]]:
			g.addEdge(e[0], e[1])

		pll = nk.distance.DynPrunedLandmarkLabeling(g)
		pll.run()
		self.assertEqual(pll.query(0, 2), 2)

		g.removeEdge(1, 2)
		pll.update(nk.dynamics.GraphEvent(
			nk.dynamics.GraphEventType.EDGE_REMOVAL, 1, 2, 1))

		self.assertEqual(pll.query(0, 2), 3)
		self.assertEqual(pll.query(1, 2), nk.none)
		# The removed edge was directed: the opposite direction is unreachable anyway.
		self.assertEqual(pll.query(2, 1), nk.none)

	def testDynPrunedLandmarkLabelingUnsupportedEvent(self):
		g = nk.Graph(3)
		g.addEdge(0, 1)
		pll = nk.distance.DynPrunedLandmarkLabeling(g)
		pll.run()

		with self.assertRaises(RuntimeError):
			pll.update(nk.dynamics.GraphEvent(
				nk.dynamics.GraphEventType.EDGE_WEIGHT_UPDATE, 0, 1, 2))

	def testAdamicAdarDistance(self):
		self.L.indexEdges()
		adam = nk.distance.AdamicAdarDistance(self.L)
		adam.preprocess()
		self.assertEqual(len(adam.getAttribute()), 12)
		self.assertAlmostEqual(adam.distance(2,3), 0.6931471805599453, delta=0.1)	
	
	def testJaccardDistance(self):	
		jaccDis = nk.distance.JaccardDistance(self.L,[1,2,3])
		self.assertIsInstance(jaccDis.getAttribute(), list)	
	
	def testJaccardSimilarity(self):	
		G=nk.Graph(5)
		G.addEdge(0,1)
		G.addEdge(2,1)
		G.addEdge(3,4)
		G.indexEdges()
		jaccSim = nk.distance.JaccardSimilarityAttributizer(G,[1,2,3])
		self.assertListEqual(jaccSim.getAttribute(), [0.5, 2.0, 0.0])	
	
	def testReverseBFS(self):
		rBFS = nk.distance.ReverseBFS(self.L, 0)
		rBFS.run()
		self.assertEqual(rBFS.numberOfPaths(8), 1.0)
	
	def testVolume(self):
		vol = nk.distance.Volume()
		#single instance
		self.assertEqual(vol.volume(self.L, 0.5), 1.0)
		#list test
		self.assertListEqual(vol.volume(self.L, [0.1, 0.2, 0.8]), [1.0, 1.0, 1.0])
		#assert correct types
		self.assertRaises(Exception, vol.volume(self.L, [0.1, 0.2, "wrongType"]))

	def testFloydWarshall_constructor_throws_unweighted_graph(self):
		G = nk.Graph(1, weighted=False)
		with self.assertRaisesRegex(RuntimeError, "unweighted"):
			nk.distance.FloydWarshall(G)

	def testFloydWarshall_getDistance_throws_if_not_run(self):
		G = nk.Graph(1, weighted=True)
		fw = nk.distance.FloydWarshall(G)
		with self.assertRaisesRegex(RuntimeError, "run must be called first"):
			fw.getDistance(0, 1)

	def testFloydWarshall_isNodeInNegativeCycle_throws_if_not_run(self):
		G = nk.Graph(1, weighted=True)
		fw = nk.distance.FloydWarshall(G)
		with self.assertRaisesRegex(RuntimeError, "run must be called first"):
			fw.isNodeInNegativeCycle(0)

	def testFloydWarshall_getNodesOnShortestPath_throws_if_not_run(self):
		G = nk.Graph(2, weighted=True)
		fw = nk.distance.FloydWarshall(G)
		with self.assertRaisesRegex(RuntimeError, "run must be called first"):
			fw.getNodesOnShortestPath(0, 1)

	def testFloydWarshall_completeGraphK3_distances_and_paths(self):
		G = nk.Graph(3, weighted=True, directed=False)
		G.addEdge(0, 1, 1.0)
		G.addEdge(1, 2, 2.0)
		G.addEdge(0, 2, 4.0)
		fw = nk.distance.FloydWarshall(G)
		fw.run()

		expectedDistances = [
			[0.0, 1.0, 3.0],
			[1.0, 0.0, 2.0],
			[3.0, 2.0, 0.0],
		]
		n = G.numberOfNodes()
		for s in range(n):
			for t in range(n):
				self.assertEqual(
					fw.getDistance(s, t), expectedDistances[s][t],
					msg=f"s={s}, t={t}",
				)

		expectedPaths = [
			[[0], [0, 1], [0, 1, 2]],
			[[1, 0], [1], [1, 2]],
			[[2, 1, 0], [2, 1], [2]],
		]
		for s in range(n):
			for t in range(n):
				self.assertEqual(
					fw.getNodesOnShortestPath(s, t), expectedPaths[s][t],
					msg=f"s={s}, t={t}",
				)

	def testFloydWarshall_undirectedGraphWithNegativeEdge(self):
		# Undirected graph with one negative edge -> negative cycles everywhere
		G = nk.Graph(3, weighted=True, directed=False)
		G.addEdge(0, 1, 1.0)
		G.addEdge(1, 2, -2.0)
		G.addEdge(0, 2, 4.0)
		fw = nk.distance.FloydWarshall(G)
		fw.run()

		n = G.numberOfNodes()
		for s in range(n):
			for t in range(n):
				d = fw.getDistance(s, t)
				# C++ returns -infinity here
				self.assertTrue(math.isinf(d) and d < 0, msg=f"s={s}, t={t}")
				self.assertEqual(fw.getNodesOnShortestPath(s, t), [])

		for u in range(n):
			self.assertTrue(fw.isNodeInNegativeCycle(u))

	def testFloydWarshall_directedGraphWithNegativeSelfLoop(self):
		G = nk.Graph(5, weighted=True, directed=True)
		G.addEdge(0, 1, 3.0)
		G.addEdge(1, 1, -2.0)  # self-loop with negative cycle
		G.addEdge(1, 2, 2.0)
		G.addEdge(2, 3, 1.0)
		G.addEdge(3, 4, 4.0)
		G.addEdge(4, 0, 1.0)
		fw = nk.distance.FloydWarshall(G)
		fw.run()

		n = G.numberOfNodes()
		for s in range(n):
			for t in range(n):
				d = fw.getDistance(s, t)
				self.assertTrue(math.isinf(d) and d < 0, msg=f"s={s}, t={t}")
			self.assertTrue(fw.isNodeInNegativeCycle(s))

	def testFloydWarshall_multipleShortestDistancePaths(self):
		G = nk.Graph(11, weighted=True, directed=False)
		# Shortest path 1: 0-1-2-3-10 (5 nodes)
		G.addEdge(0, 1, 1.0)
		G.addEdge(1, 2, 1.0)
		G.addEdge(2, 3, 1.0)
		G.addEdge(3, 10, 2.0)
		# Shortest path 2: 0-4-5-10 (4 nodes, same total distance)
		G.addEdge(0, 4, 1.0)
		G.addEdge(4, 5, 1.0)
		G.addEdge(5, 10, 3.0)
		# Shortest path 3: 0-6-7-8-9-10 (6 nodes, same distance)
		G.addEdge(0, 6, 1.0)
		G.addEdge(6, 7, 1.0)
		G.addEdge(7, 8, 1.0)
		G.addEdge(8, 9, 1.0)
		G.addEdge(9, 10, 1.0)

		fw = nk.distance.FloydWarshall(G)
		fw.run()

		self.assertEqual(fw.getDistance(0, 10), 5.0)
		# Should pick the path with the fewest nodes
		self.assertEqual(fw.getNodesOnShortestPath(0, 10), [0, 4, 5, 10])

	def testFloydWarshall_getDistances(self):
		G = nk.Graph(3, weighted=True, directed=False)
		G.addEdge(0, 1, 2.0)
		G.addEdge(1, 2, 3.0)
		fw = nk.distance.FloydWarshall(G)
		fw.run()
		d = fw.getDistances()
		self.assertAlmostEqual(d[0][2], 5.0)
		self.assertAlmostEqual(d[1][0], 2.0)
		self.assertAlmostEqual(d[0][0], 0.0)

	def testFloydWarshall_deletedNodes(self):
		G = nk.Graph(5, weighted=True)
		G.addEdge(0, 1, 2.0)
		G.addEdge(1, 2, 3.0)
		G.addEdge(3, 4, 1.0)
		G.removeNode(3)
		fw = nk.distance.FloydWarshall(G)
		fw.run()
		self.assertAlmostEqual(fw.getDistance(0, 2), 5.0)
		self.assertFalse(fw.isNodeInNegativeCycle(0))
		d = fw.getDistances()
		self.assertEqual(len(d), 5)
		self.assertEqual(len(d[0]), 5)

	def testDynBFSEdgeInsertionBeyondMaxDistance(self):
		# Nodes queued at levels >= the previously reached maximum distance used to be
		# dropped, leaving nodes reachable via the new edge at infinity.
		ev_type = nk.dynamics.GraphEventType

		for edges, new_edge in ((((0, 1), (1, 2), (2, 3)), (3, 4)),
		                        (((0, 1), (2, 3)), (1, 2))):
			with self.subTest(edges=edges, new_edge=new_edge):
				G = nk.Graph(5)
				for u, v in edges:
					G.addEdge(u, v)
				dyn = nk.distance.DynBFS(G, 0)
				dyn.run()
				u, v = new_edge
				G.addEdge(u, v)
				dyn.update(nk.dynamics.GraphEvent(ev_type.EDGE_ADDITION, u, v, 1.0))
				bfs = nk.distance.BFS(G, 0)
				bfs.run()
				self.assertEqual(dyn.getDistances(), bfs.getDistances())

	def testEccentricityGetValueRaisesOnDeletedNode(self):
		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.removeNode(2)
		with self.assertRaisesRegex(ValueError, "node not in the graph"):
			nk.distance.Eccentricity.getValue(G, 2)

if __name__ == "__main__":
	unittest.main()
