#!/usr/bin/env python3
import unittest
import math
import os
import networkit as nk
import numpy as np
import scipy
import random
from contextlib import contextmanager
from itertools import permutations, product

@contextmanager
def run_single_thread():
    nk.setNumberOfThreads(1)
    try:
        yield
    finally:
        nk.setNumberOfThreads(nk.getMaxNumberOfThreads())


class TestCentrality(unittest.TestCase):

    def checkCovers(self, c1, c2):
        if not c1.numberOfElements() == c2.numberOfElements():
            return False
        if not c1.numberOfSubsets() == c2.numberOfSubsets():
            return False
        for i in range(0, c1.numberOfElements()):
            if not c1.subsetsOf(i) == c2.subsetsOf(i):
                return False
        return True

    def setUp(self):
        self.L = nk.readGraph(
            "input/looptest1.gml", nk.Format.GML
        )  # without self-loops
        self.LL = nk.readGraph(
            "input/looptest2.gml", nk.Format.GML
        )  # with self-loops sprinkled in

    def testScoreAsArray(self):
        CL = nk.centrality.ApproxBetweenness(self.L, epsilon=0.01, delta=0.1)
        CL.run()
        listScores = CL.scores()
        arrayScores = CL.scores(asarray=True)
        self.assertIsInstance(listScores, list)
        self.assertIsInstance(arrayScores.base, np.ndarray)
        np.testing.assert_allclose(listScores, arrayScores)

    def testCompactScores(self):
        n = 6
        G = nk.Graph(n)

        G.addEdge(0, 2)
        G.addEdge(1, 2)
        G.addEdge(2, 3)
        G.addEdge(2, 4)
        G.addEdge(3, 5)
        G.addEdge(4, 5)

        G.removeNode(4)

        bet = nk.centrality.Betweenness(G)
        bet.run()
        bc = bet.compactScores()

        G2 = nk.Graph(n - 1)

        G2.addEdge(0, 2)
        G2.addEdge(1, 2)
        G2.addEdge(2, 3)
        G2.addEdge(3, 4)

        bet2 = nk.centrality.Betweenness(G2)
        bet2.run()
        bc2 = bet2.scores()
        for i in range(len(bc)):
            self.assertEqual(bc[i], bc2[i])

    def testCompactEdgeScores(self):
        n = 6
        G = nk.Graph(n)

        G.indexEdges()

        G.addEdge(0, 2)
        G.addEdge(1, 2)
        G.addEdge(2, 3)
        G.addEdge(2, 4)
        G.addEdge(3, 5)
        G.addEdge(4, 5)

        G.removeEdge(2, 4)

        bet = nk.centrality.Betweenness(G, False, True)
        bet.run()
        bc = bet.compactEdgeScores()

        G2 = nk.Graph(n)

        G2.indexEdges()

        G2.addEdge(0, 2)
        G2.addEdge(1, 2)
        G2.addEdge(2, 3)
        G2.addEdge(3, 5)
        G2.addEdge(4, 5)

        bet2 = nk.centrality.Betweenness(G2, False, True)
        bet2.run()
        bc2 = bet2.edgeScores()
        for i in range(len(bc)):
            self.assertEqual(bc[i], bc2[i])

    def testApproxBetweenness(self):
        CL = nk.centrality.ApproxBetweenness(self.L, epsilon=0.01, delta=0.1)
        CL.run()
        CLL = nk.centrality.ApproxBetweenness(self.LL, epsilon=0.01, delta=0.1)
        CLL.run()
        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))
        for i in range(len(CL.ranking())):
            self.assertAlmostEqual(
                CL.ranking()[i][1], CLL.ranking()[i][1], delta=0.2 * CL.ranking()[i][1]
            )

    def testApproxBetweennessNumberOfSamples(self):
        CL = nk.centrality.ApproxBetweenness(self.L, epsilon=0.01, delta=0.1)
        CL.run()
        self.assertEqual(CL.numberOfSamples(), 63026)

    def testApproxElectricalCloseness(self):
        with run_single_thread():
            for seed in [1, 2, 3]:
                nk.engineering.setSeed(seed, True)
                g = nk.generators.ErdosRenyiGenerator(50, 0.15, False).generate()
                g = nk.components.ConnectedComponents(g).extractLargestConnectedComponent(
                    g, True
                )
                eps = 0.1
                apx = nk.centrality.ApproxElectricalCloseness(g, eps).run().getDiagonal()

                # Create laplacian matrix
                L = np.zeros((g.numberOfNodes(), g.numberOfNodes()))
                for u in g.iterNodes():
                    L[u, u] = g.degree(u)
                    for v in g.iterNeighbors(u):
                        L[u, v] = -1
                        L[v, u] = -1

                pinv = np.linalg.pinv(L).diagonal()
                for u in g.iterNodes():
                    self.assertLessEqual(abs(apx[u] - pinv[u]), eps)

    def testApproxSpanningEdge(self):
        with run_single_thread():
            nk.setSeed(42, False)
            g = nk.generators.ErdosRenyiGenerator(300, 0.1, False).generate()
            g.indexEdges()
            eps = 0.1

            apx = nk.centrality.ApproxSpanningEdge(g, eps)
            apx.run()
            se = nk.centrality.SpanningEdgeCentrality(g, eps)
            se.runParallelApproximation()
            for apxScore, exactScore in zip(apx.scores(), se.scores()):
                self.assertLessEqual(abs(apxScore - exactScore), 2 * eps)

    def testBetweenness(self):
        CL = nk.centrality.Betweenness(self.L)
        CL.run()
        CLL = nk.centrality.Betweenness(self.LL)
        CLL.run()
        self.assertEqual(CL.ranking(), CLL.ranking())
        self.assertEqual(len(CLL.edgeScores()), 0)
        self.assertAlmostEqual(CLL.centralization(), 1.22, 2)
        self.assertEqual(CLL.maximum(), 28.0)

    def testBetweennessNormalizationSmallN(self):
        # Normalization divided by (n - 1) * (n - 2), which is 0 for n < 3:
        # every normalized score was NaN (0/0).
        s = nk.centrality.Betweenness(nk.Graph(1), True)
        s.run()
        self.assertEqual(s.scores(), [0.0])

        p = nk.centrality.Betweenness(nk.Graph(2), True)
        p.run()
        self.assertEqual(p.scores(), [0.0, 0.0])

        w = nk.Graph(2, True)
        w.addEdge(0, 1, 2.0)
        b = nk.centrality.Betweenness(w, True)
        b.run()
        self.assertEqual(b.scores(), [0.0, 0.0])

    def testPercolationCentralityAgainstShortestPathEnumeration(self):
        # With these weights, 0 -> 3 has two shortest paths, and so has 5 -> 1 if undirected.
        weights = {(0, 1): 1, (0, 2): 2, (1, 3): 2, (2, 3): 1, (3, 5): 1, (5, 1): 3, (3, 3): 1}
        for weighted, directed in product([False, True], repeat=2):
            with self.subTest(weighted=weighted, directed=directed):
                G = nk.Graph(7, weighted=weighted, directed=directed)
                G.removeNode(4)
                for (u, v), weight in weights.items():
                    G.addEdge(u, v, weight)
                states = [0.2, 0.5, 0.0, 0.8, 1.0, 0.3, 0.4]
                nodes = list(G.iterNodes())

                def simple_paths(path, target):
                    if path[-1] == target:
                        yield path
                        return
                    for w in G.iterNeighbors(path[-1]):
                        if w not in path:
                            yield from simple_paths(path + [w], target)

                def path_length(path):
                    return sum(G.weight(u, v) for u, v in zip(path, path[1:]))

                expected = [0.0] * G.upperNodeIdBound()
                for s, t in permutations(nodes, 2):
                    paths = list(simple_paths([s], t))
                    if not paths:
                        continue
                    shortest_length = min(map(path_length, paths))
                    shortest_paths = [p for p in paths if path_length(p) == shortest_length]
                    for v in nodes:
                        fraction = sum(v in p[1:-1] for p in shortest_paths) / len(shortest_paths)
                        other_state = sum(states[w] for w in nodes if w != v)
                        expected[v] += fraction * states[s] / other_state / (len(nodes) - 2)

                algorithm = nk.centrality.PercolationCentrality(G, states).run()
                np.testing.assert_allclose(algorithm.scores(), expected, rtol=1e-12)
                np.testing.assert_allclose(algorithm.run().scores(), expected, rtol=1e-12)

                uniform = nk.centrality.PercolationCentrality(G, [0.5] * 7).run()
                betweenness = nk.centrality.Betweenness(G, normalized=True).run()
                np.testing.assert_allclose(uniform.scores(), betweenness.scores(), rtol=1e-12)

    def testPercolationCentralityDegenerateStates(self):
        for n in [0, 1, 2, 3]:
            with self.subTest(n=n):
                G = nk.Graph(n)
                for u in range(n - 1):
                    G.addEdge(u, u + 1)
                self.assertEqual(
                    nk.centrality.PercolationCentrality(G, [0.0] * n).run().scores(),
                    [0.0] * n,
                )
                if n < 3:
                    self.assertEqual(
                        nk.centrality.PercolationCentrality(G, [1.0] * n).run().scores(),
                        [0.0] * n,
                    )

    def testPercolationCentralityTinyState(self):
        G = nk.Graph(3)
        G.addEdge(0, 1)
        G.addEdge(1, 2)
        # The middle node's state is excluded from its own denominator.
        for source_state, expected in [(0.0, 0.0), (math.ulp(0.0), 1.0)]:
            algorithm = nk.centrality.PercolationCentrality(G, [source_state, 1.0, 0.0])
            self.assertEqual(algorithm.run().scores(), [0.0, expected, 0.0])

    def testPercolationCentralityRejectsInvalidInput(self):
        G = nk.Graph(3)
        invalid_states = [[0.0] * 2, [0.0] * 4]
        invalid_states.extend([0.0, 0.0, x] for x in [-0.1, 1.1, math.inf, math.nan])
        for states in invalid_states:
            with self.subTest(states=states):
                with self.assertRaises(ValueError):
                    nk.centrality.PercolationCentrality(G, states)

    def testBetweennessDegenerateGraphs(self):
        # An empty graph or a graph whose node 0 is deleted used to abort the
        # interpreter: the placeholder SSSP source 0 is validated and throws
        # inside an OpenMP region.
        bc = nk.centrality.Betweenness(nk.Graph(0))
        bc.run()
        self.assertEqual(bc.scores(), [])
        abc = nk.centrality.ApproxBetweenness(nk.Graph(0), epsilon=0.1)
        abc.run()
        self.assertEqual(abc.scores(), [])

        G = nk.Graph(5)
        G.removeNode(0)
        G.addEdge(1, 2)
        G.addEdge(2, 3)
        G.addEdge(3, 4)  # diameter 3, so ApproxBetweenness samples paths
        bc = nk.centrality.Betweenness(G)
        bc.run()
        # Unnormalized scores count both (s, t) and (t, s) on undirected graphs.
        self.assertEqual(bc.scores(), [0.0, 0.0, 4.0, 4.0, 0.0])
        abc = nk.centrality.ApproxBetweenness(G, epsilon=0.1)
        abc.run()
        self.assertTrue(all(math.isfinite(s) for s in abc.scores()))

    def testCloseness(self):
        CL = nk.centrality.Closeness(
            self.L, True, nk.centrality.ClosenessVariant.GENERALIZED
        )
        CL.run()
        CLL = nk.centrality.Closeness(
            self.LL, True, nk.centrality.ClosenessVariant.GENERALIZED
        )
        CLL.run()
        self.assertEqual(CL.ranking(), CLL.ranking())

    def testClosenessCheckConnectednessTrue(self):
        ranking = nk.centrality.Closeness(self.L, False, True).run().ranking()
        expected_ranking = [(4, 0.62), (6, 0.57), (1, 0.50), (2, 0.47), (3, 0.47), (7, 0.44), (5, 0.42), (0, 0.35),
                            (8, 0.32)]

        self.assertEqual(len(ranking), len(expected_ranking))
        for (node, score), (expected_node, expected_score) in zip(ranking, expected_ranking):
            self.assertEqual(node, expected_node)
            self.assertAlmostEqual(score, expected_score, places=2)

    def testClosenessCheckConnectednessFalse(self):
        ranking = nk.centrality.Closeness(self.L, False, False).run().ranking()
        expected_ranking = [(4, 0.62), (6, 0.57), (1, 0.50), (2, 0.47), (3, 0.47), (7, 0.44), (5, 0.42), (0, 0.35),
                            (8, 0.32)]

        self.assertEqual(len(ranking), len(expected_ranking))
        for (node, score), (expected_node, expected_score) in zip(ranking, expected_ranking):
            self.assertEqual(node, expected_node)
            self.assertAlmostEqual(score, expected_score, places=2)

    def testClosenessRejectsBothKeywordArguments(self):
        with self.assertRaises(TypeError):
            nk.centrality.Closeness(
                self.L,
                True,
                checkConnectedness=True,
                variant=nk.centrality.ClosenessVariant.GENERALIZED,
            )

    def testClosenessApprox(self):
        # expecting same results from exact algorithm and approx with 50 samples
        apr = nk.centrality.ApproxCloseness(
            self.L, 50, True, nk.centrality.ClosenessVariant.GENERALIZED
        )
        apr.run()
        ex = nk.centrality.Closeness(
            self.L, True, nk.centrality.ClosenessVariant.GENERALIZED
        )
        ex.run()
        self.assertListEqual(apr.ranking(), ex.ranking())
        self.assertListEqual(
            apr.getSquareErrorEstimates(), [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        )

    def testCoreDecomposition(self):
        CL = nk.centrality.CoreDecomposition(self.L)
        CL.run()
        try:
            CLL = nk.centrality.CoreDecomposition(self.LL)
        except RuntimeError:
            import copy

            tmp = copy.deepcopy(self.LL)
            tmp.removeSelfLoops()
            CLL = nk.centrality.CoreDecomposition(tmp)
            CLL.run()
            self.assertTrue(self.checkCovers(CL.getCover(), CLL.getCover()))

    def testComplexPathsAllNodes(self):
        CP = nk.centrality.ComplexPaths(self.L, 3)
        CP.run()

        res = CP.getPLci()
        self.assertEqual(len(res), self.L.numberOfNodes())

    def testComplexPathsSingleNode(self):
        G = nk.Graph(8)
        G.addEdge(0, 2)
        G.addEdge(1, 2)
        G.addEdge(2, 3)
        G.addEdge(2, 4)
        G.addEdge(3, 5)
        G.addEdge(4, 5)
        G.addEdge(4, 7)
        G.addEdge(5, 6)
        G.addEdge(6, 7)

        CP = nk.centrality.ComplexPaths(G, 2, "singleNode", 0)
        CP.run()

        res = CP.getAdopters()
        self.assertListEqual(res, [0, 2])

        resG = CP.getComplexGraph()
        self.assertEqual(resG.numberOfNodes(), 8)
        self.assertEqual(resG.numberOfEdges(), 4)

    def testDegreeCentrality(self):
        g = nk.Graph(8, False, False)

        g.addEdge(0, 2)
        g.addEdge(0, 5)
        g.addEdge(1, 2)
        g.addEdge(2, 3)
        g.addEdge(2, 2)
        g.addEdge(2, 4)
        g.addEdge(3, 5)
        g.addEdge(4, 5)
        g.addEdge(5, 5)
        g.addEdge(5, 6)
        g.addEdge(5, 7)
        g.addEdge(7, 7)

        expected_result = [2.0, 1.0, 4.0, 2.0, 2.0, 5.0, 1.0, 1.0]

        dc = nk.centrality.DegreeCentrality(g).run().scores()

        self.assertListEqual(expected_result, dc)

    def testDynBetweennessRun(self):
        # results of dynBetweenness against Betweenness should be equal
        dyn = nk.centrality.DynBetweenness(self.L)
        ex = nk.centrality.Betweenness(self.L)
        dyn.run()
        ex.run()
        self.assertListEqual(dyn.ranking(), ex.ranking())
        self.assertListEqual(dyn.scores(), ex.scores())
        self.assertEqual(dyn.score(0), ex.score(0))

    def testDynBetweennessUpdate(self):
        G = nk.Graph(4)
        G.addEdge(0, 1)
        dyn = nk.centrality.DynBetweenness(G)
        dyn.run()
        up1 = nk.dynamics.GraphEvent(
            nk.dynamics.GraphEventType.EDGE_ADDITION, 0, 3, 4.0
        )
        dyn.update(up1)
        self.assertListEqual(dyn.ranking(), [(0, 2.0), (1, 0.0), (2, 0.0), (3, 0.0)])

    def testDynBetweennessUpdateBatch(self):
        G = nk.Graph(4)
        G.addEdge(0, 1)
        dyn = nk.centrality.DynBetweenness(G)
        dyn.run()
        up2 = nk.dynamics.GraphEvent(
            nk.dynamics.GraphEventType.EDGE_ADDITION, 2, 3, 1.0
        )
        up3 = nk.dynamics.GraphEvent(
            nk.dynamics.GraphEventType.EDGE_ADDITION, 1, 3, 1.0
        )
        dyn.updateBatch([up2, up3])
        self.assertListEqual(dyn.ranking(), [(1, 2.0), (0, 0.0), (2, 0.0), (3, 0.0)])

    def testDynBetweennessApproxRun(self):
        dyn = nk.centrality.DynApproxBetweenness(self.L)
        dyn.run()
        # due to float inaccuracies we only compare the length of results instead of values
        self.assertEqual(len(dyn.ranking()), 9)
        self.assertEqual(len(dyn.scores()), 9)
        self.assertEqual(dyn.score(0), 0.0)
        self.assertEqual(dyn.getNumberOfSamples(), 63026)

    """def testDynBetweennessApproxUpdate(self):
		G = nk.Graph(4)
		G.addEdge(0,1)
		dyn = nk.centrality.DynApproxBetweenness(G).run()
		up1 = nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 0, 3, 4.0)	
		dyn.update(up1)
		self.assertListEqual(dyn.ranking(), [(0, 0.0), (1, 0.0), (2, 0.0), (3, 0.0)])		

	def testDynBetweennessApproxUpdateBatch(self):
		G = nk.Graph(4)
		G.addEdge(0,1)
		dyn = nk.centrality.DynApproxBetweenness(G).run()		
		up2 = nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 2, 3, 1.0)	
		up3 = nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 1, 3, 1.0)	
		dyn.updateBatch([up2,up3])
		self.assertListEqual(dyn.ranking(), [(0, 0.0), (1, 0.0), (2, 0.0), (3, 0.0)])"""

    # calling run currently results in segfault
    """def testDynBetweennessOneNodeUpdate(self):
		G = nk.Graph(5)
		G.addEdge(0,1)
		dynOne = nk.centrality.DynBetweennessOneNode(G, 4)
		#dynOne.run()
		up1 = nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 0, 2, 1.0)	
		dynOne.update(up1)
		self.assertEqual(dynOne.getDistance(0,3), 1.0)
		self.assertEqual(dynOne.getSigma(0,3), 1.0)
		self.assertEqual(dynOne.getSigmax(0,3), 1.0)
		self.assertEqual(dynOne.getbcx(), 4.0)
		
	def testDynBetweennessOneNodeUpdates(self):
		G = nk.Graph(4)
		G.addEdge(0,1)
		G.addEdge(2,3)
		dynOne = nk.centrality.DynBetweennessOneNode(G, 0)
		dynOne.run()		
		up2 = nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 0, 2, 1.0)	
		up3 = nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 0, 3, 1.0)	
		dynOne.updateBatch([up2,up3])
		self.assertEqual(dynOne.getDistance(0,3), 0.0)
		self.assertEqual(dynOne.getSigma(0,3), 1.0)
		self.assertEqual(dynOne.getSigmax(0,3), 1.0)
		self.assertEqual(dynOne.getbcx(), 4.0)	"""

    def testDynBetweennessOneNodeShutdownNoDoubleFree(self):
        # Regression: DynBetweennessOneNode.__dealloc__ deleted the C++
        # object without nulling the pointer; the base class
        # Algorithm.__dealloc__ then ran in the MRO chain and deleted the
        # same dangling pointer again -> double free -> SIGSEGV at
        # interpreter shutdown (this is why the DynBetweennessOneNode
        # tests above are commented out upstream). The check runs a child
        # process and asserts a clean exit code.
        import subprocess
        import sys

        code = (
            "import networkit as nk\n"
            "G = nk.Graph(4)\n"
            "G.addEdge(0, 1); G.addEdge(1, 2); G.addEdge(2, 3); G.addEdge(0, 3)\n"
            "d = nk.centrality.DynBetweennessOneNode(G, 0)\n"
            "d.run()\n"
            "G.addEdge(1, 3)\n"
            "d.update(nk.dynamics.GraphEvent(nk.dynamics.GraphEventType.EDGE_ADDITION, 1, 3, 1))\n"
            "print('ok')\n"
        )
        p = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True, timeout=120
        )
        self.assertEqual(p.returncode, 0, msg=p.stderr[-500:])
        self.assertIn("ok", p.stdout)

    def testDynKatzCentrality(self):
        CL = nk.centrality.DynKatzCentrality(self.L, 9)
        CL.run()
        # due to float inaccuracies we only compare the length of results instead of values
        self.assertEqual(len(CL.ranking()), 9)
        self.assertEqual(CL.top(), 4)
        self.assertAlmostEqual(CL.bound(0), 0.62, 2)
        self.assertTrue(CL.areDistinguished(0, 8))

    def testHarmonicClosenessSingleton(self):
        for normalized in (False, True):
            with self.subTest(normalized=normalized):
                centrality = nk.centrality.HarmonicCloseness(nk.Graph(1), normalized).run()
                self.assertEqual(centrality.score(0), 0.0)
                self.assertEqual(centrality.maximum(), 0.0)
                self.assertEqual(centrality.ranking(), [(0, 0.0)])

    def testHarmonicClosenessMaximum(self):
        g = nk.Graph(4)
        for u in range(3):
            g.addEdge(u, u + 1)
        for normalized in (False, True):
            centrality = nk.centrality.HarmonicCloseness(g, normalized).run()
            self.assertEqual(centrality.maximum(), 1.0 if normalized else 3.0)
            self.assertAlmostEqual(centrality.centralization(), 2 / 5)

    def testDynTopHarmonicCloseness(self):
        k = 5

        thc = nk.centrality.DynTopHarmonicCloseness(self.L, k, False).run()
        hc = nk.centrality.HarmonicCloseness(self.L, False).run()
        score = thc.ranking()
        refScore = hc.ranking()

        # asserting equal first k values, respecing float inaccuracies
        for i in range(k):
            self.assertAlmostEqual(score[i][1], refScore[i][1], delta=0.5)
        self.assertListEqual(thc.topkNodesList(), [4, 1, 6, 2, 3])

        topK = [5.833, 5.416, 5.333, 4.916, 4.916]
        for i in range(k):
            self.assertAlmostEqual(thc.topkScoresList()[i], topK[i], delta=0.5)

    def testEigenvectorCentrality(self):
        CL = nk.centrality.EigenvectorCentrality(self.L)
        CL.run()
        CLL = nk.centrality.EigenvectorCentrality(self.LL)
        CLL.run()
        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))

    def testEigenvectorCentralityWithoutEdges(self):
        for n in range(4):
            for directed in (False, True):
                G = nk.Graph(n, False, directed)
                ec = nk.centrality.EigenvectorCentrality(G)
                ec.run()
                scores = ec.scores()
                self.assertEqual(len(scores), n)
                self.assertTrue(all(math.isfinite(s) for s in scores))
                for s in scores:
                    self.assertAlmostEqual(s, 1.0 / math.sqrt(n))

    def testEstimateBetweeness(self):
        CL = nk.centrality.EstimateBetweenness(self.L, 50)
        CL.run()
        self.assertEqual(len(CL.ranking()), 9)

    def testForest(self):
        with run_single_thread():
            nk.engineering.setSeed(42, False)
            eps = 0.05
            g = nk.generators.HyperbolicGenerator(200).generate()
            root = nk.graphtools.augmentGraph(g)

            fc = nk.centrality.ForestCentrality(g, root, eps)
            fc.run()
            apxDiag = fc.getDiagonal()

            A = nk.algebraic.adjacencyMatrix(g, "dense")
            Fmat = scipy.sparse.csgraph.laplacian(A)
            diag = np.linalg.pinv(Fmat).diagonal()

            for apx, exact in zip(apxDiag, diag):
                self.assertLessEqual(abs(apx - exact), eps)

    def testGedWalk(self):
        k, epsilon = 2, 0.05
        gedw = nk.centrality.GedWalk(self.L, k, epsilon)
        gedw.run()
        apxScore, group = gedw.getApproximateScore(), gedw.groupMaxGedWalk()
        self.assertGreaterEqual(apxScore, 0)
        self.assertEqual(len(set(group)), k)
        self.assertAlmostEqual(apxScore, gedw.scoreOfGroup(group), 1)

    def testCentralityGroupClosenessGrowShrink(self):
        g = nk.readGraph(
            "input/MIT8.edgelist",
            nk.Format.EdgeList,
            separator="\t",
            firstNode=0,
            continuous=False,
            directed=False,
        )
        g = nk.components.ConnectedComponents(g).extractLargestConnectedComponent(
            g, True
        )
        k = 5

        nk.engineering.setSeed(42, False)
        for weighted in [False, True]:
            group = set()
            while len(group) < k:
                group.add(nk.graphtools.randomNode(g))

            gc = nk.centrality.GroupClosenessGrowShrink(g, group).run()

            groupMaxCC = gc.groupMaxCloseness()
            self.assertEqual(len(set(groupMaxCC)), k)
            self.assertGreaterEqual(gc.numberOfIterations(), 0)

            for u in groupMaxCC:
                self.assertTrue(g.hasNode(u))

    def testGroupBetweennessApprox(self):
        gc = nk.centrality.ApproxGroupBetweenness(self.L, 3, 0.5)
        gc.run()
        self.assertEqual(len(gc.groupMaxBetweenness()), 3)

    def testGroupBetweennessApproxScoreOfGroup(self):
        gc = nk.centrality.ApproxGroupBetweenness(self.L, 3, 0.5)
        self.assertEqual(gc.scoreOfGroup([0, 1, 2]), 14.0)

    def testGroupCloseness(self):
        gc = nk.centrality.GroupCloseness(self.L)
        gc.run()
        self.assertListEqual(gc.groupMaxCloseness(), [4])

    def testGroupClosenessFarness(self):
        gc = nk.centrality.GroupCloseness(self.L)
        self.assertEqual(gc.computeFarness([0, 1, 2]), 14.0)

    def testGroupClosenessScoreOfGroup(self):
        gc = nk.centrality.GroupCloseness(self.L)
        self.assertAlmostEqual(gc.scoreOfGroup([0, 1, 2]), 0.43, 2)

    def testGroupDegree(self):
        gd = nk.centrality.GroupDegree(self.L)
        gd.run()
        self.assertEqual(gd.getScore(), 5)
        self.assertListEqual(gd.groupMaxDegree(), [4])

    def testGroupDegreeScoreOfGroup(self):
        gd = nk.centrality.GroupDegree(self.L)
        self.assertEqual(gd.scoreOfGroup([0, 1, 2]), 5)

    def testGroupClosenessLocalSearch(self):
        g = nk.readGraph("input/celegans_metabolic.graph", nk.Format.METIS)
        k = 5

        nk.engineering.setSeed(42, False)
        for weighted in [False, True]:
            group = set()
            while len(group) < k:
                group.add(nk.graphtools.randomNode(g))

            gc = nk.centrality.GroupClosenessLocalSearch(g, group).run()

            groupMaxCC = gc.groupMaxCloseness()
            self.assertEqual(len(set(groupMaxCC)), k)

            for u in groupMaxCC:
                self.assertTrue(g.hasNode(u))
            self.assertGreaterEqual(gc.numberOfIterations(), 0)

    def testGroupClosenessLocalSwaps(self):
        k = 5
        g = nk.readGraph(
            "input/MIT8.edgelist",
            nk.Format.EdgeList,
            separator="\t",
            firstNode=0,
            continuous=False,
            directed=False,
        )
        g = nk.components.ConnectedComponents(g).extractLargestConnectedComponent(
            g, True
        )
        for weighted in [False, True]:
            group = set()
            while len(group) < k:
                group.add(nk.graphtools.randomNode(g))
            gc = nk.centrality.GroupClosenessLocalSwaps(g, group).run()

            groupMaxCC = gc.groupMaxCloseness()
            self.assertEqual(len(set(groupMaxCC)), k)
            self.assertGreaterEqual(gc.numberOfSwaps(), 0)

            for u in groupMaxCC:
                self.assertTrue(g.hasNode(u))

    def testGroupHarmonicClosenessCentrality(self):
        n, p, k = 50, 0.2, 5
        nk.engineering.setSeed(42, True)
        for directed in [False, True]:
            for weighted in [False, True]:
                g = nk.generators.ErdosRenyiGenerator(n, p, directed).generate()
                if weighted:
                    g = nk.graphtools.toWeighted(g)
                    g.forEdges(lambda u, v, ew, eid: g.setWeight(u, v, random.random()))

                ghc = nk.centrality.GroupHarmonicCloseness(g, k).run()
                group = ghc.groupMaxHarmonicCloseness()
                self.assertEqual(len(group), k)
                self.assertEqual(len(set(group)), k)
                self.assertGreaterEqual(ghc.scoreOfGroup(g, group), 0)

    def testKadabraBetweenness(self):
        KB = nk.centrality.KadabraBetweenness(self.L, err=0.01, delta=0.1, k=3)
        KB.run()
        # check ranking() returns correct rankings
        for i in range(len(KB.ranking())):
            self.assertEqual(KB.ranking()[i][0], KB.topkNodesList()[i])
            self.assertAlmostEqual(
                KB.ranking()[i][1], KB.topkScoresList()[i], delta=0.1
            )

        # check scores() returns correct scores
        scores = [0.0, 0.397, 0.0, 0.0, 0.896, 0.0, 0.844, 0.395, 0.0]
        for i in range(self.L.numberOfNodes()):
            self.assertAlmostEqual(KB.scores()[i], scores[i], delta=0.1)

        # check helper functions, which are non deterministic
        self.assertGreaterEqual(KB.getNumberOfIterations(), 10000)
        self.assertGreaterEqual(KB.getOmega(), 10000)

    def testKPathCentrality(self):
        CL = nk.centrality.KPathCentrality(self.L)
        CL.run()
        CLL = nk.centrality.KPathCentrality(self.LL)
        CLL.run()
        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))

    def testKatzCentrality(self):
        CL = nk.centrality.KatzCentrality(self.L)
        CL.run()
        CLL = nk.centrality.KatzCentrality(self.LL)
        CLL.run()
        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))

    def testLaplacianCentrality(self):
        LC = nk.centrality.LaplacianCentrality(self.L)
        LC.run()
        LCC = nk.centrality.LaplacianCentrality(self.LL)
        LCC.run()
        self.assertEqual(len(LC.ranking()), len(LCC.ranking()))

    def testLaplacianCentralityDegenerateGraphs(self):
        # Normalized Laplacian centrality must not return nan on graphs without
        # edges, on isolated nodes, or on empty graphs (issue #1487).
        G = nk.Graph(3)
        scores = nk.centrality.LaplacianCentrality(G, True).run().scores()
        self.assertEqual(scores, [0.0] * 3)

        G = nk.Graph(4, True)
        G.addEdge(0, 1, 2.0)
        G.removeNode(3)
        unnorm = nk.centrality.LaplacianCentrality(G, False).run()
        self.assertEqual(unnorm.score(0), 16.0)
        self.assertEqual(unnorm.score(1), 16.0)
        self.assertEqual(unnorm.score(2), 0.0)
        norm = nk.centrality.LaplacianCentrality(G, True).run()
        self.assertEqual(norm.score(0), 1.0)
        self.assertEqual(norm.score(1), 1.0)
        self.assertEqual(norm.score(2), 0.0)

    def testLocalClustetingCoefficient(self):
        LCC = nk.centrality.LocalClusteringCoefficient(self.L)
        LCC.run()
        LCCC = nk.centrality.LaplacianCentrality(self.LL)
        LCCC.run()
        self.assertEqual(len(LCC.ranking()), len(LCCC.ranking()))

    def testLocalPartitionCoverage(self):
        part = nk.structures.Partition(9)
        part.setUpperBound(2)
        part.addToSubset(0, 1)
        part.addToSubset(0, 2)
        part.addToSubset(0, 3)
        part.addToSubset(1, 4)
        part.addToSubset(1, 5)
        CL = nk.centrality.LocalPartitionCoverage(self.L, part)
        CL.run()

    def testVoteRank(self):
        G = nk.Graph(5)
        G.addEdge(0, 1)
        G.addEdge(0, 2)
        G.addEdge(0, 3)
        G.addEdge(1, 4)

        voteRank = nk.centrality.VoteRank(G)
        voteRank.run()
        self.assertEqual(voteRank.spreaders(), [0, 1])
        self.assertEqual([u for u, _ in voteRank.ranking()[:2]], [0, 1])

        voteRank = nk.centrality.VoteRank(G, 1)
        voteRank.run()
        self.assertEqual(voteRank.spreaders(), [0])
        self.assertEqual(voteRank.scores(), [3, 0, 0, 0, 0])

        with self.assertRaisesRegex(OverflowError, "negative"):
            nk.centrality.VoteRank(G, -1)

    def testPageRank(self):
        CL = nk.centrality.PageRank(self.L)
        CL.run()
        CLL = nk.centrality.PageRank(self.LL)
        CLL.run()

        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))
        self.assertEqual(CL.norm, CLL.norm)
        self.assertEqual(CL.maxIterations, CLL.maxIterations)

        norm = nk.centrality.Norm.L2_NORM
        maxIters = 2
        CL.norm = norm
        CL.maxIterations = maxIters
        CLL.norm = norm
        CLL.maxIterations = maxIters

        self.assertEqual(CL.norm, CLL.norm)
        self.assertEqual(CL.maxIterations, CLL.maxIterations)

        CL.run()
        CLL.run()

        self.assertLessEqual(CL.numberOfIterations(), maxIters)
        self.assertLessEqual(CLL.numberOfIterations(), maxIters)

    def testPageRankSinkHandling(self):
        SH = nk.centrality.SinkHandling
        self.assertEqual(SH.DISTRIBUTE_SINKS, SH.DistributeSinks)
        self.assertEqual(SH.NO_SINK_HANDLING, SH.NoSinkHandling)
        self.assertNotEqual(SH.DISTRIBUTE_SINKS, SH.NO_SINK_HANDLING)
        with self.assertWarnsRegex(UserWarning, "SinkHandling.L2_NORM is deprecated"):
            self.assertEqual(SH.L2_NORM, SH.DISTRIBUTE_SINKS)
        self.assertFalse(hasattr(SH, "L1_NORM"))
        # 0 -> 1 -> 2, where 2 is a sink. Both modes end with the same scores, so the test compares
        # iterations: without sink handling the scores on this acyclic graph stop changing after
        # three steps and run() stops at the fourth, while spreading the sink's mass needs more.
        G = nk.Graph(3, directed=True)
        G.addEdge(0, 1)
        G.addEdge(1, 2)
        distribute = nk.centrality.PageRank(G, distributeSinks=SH.DISTRIBUTE_SINKS)
        distribute.run()
        ignore = nk.centrality.PageRank(G, distributeSinks=SH.NO_SINK_HANDLING)
        ignore.run()
        self.assertGreater(distribute.numberOfIterations(), ignore.numberOfIterations())

    def testPermanenceCentrality(self):
        part = nk.structures.Partition(9)
        part.setUpperBound(2)
        part.addToSubset(0, 1)
        part.addToSubset(0, 2)
        part.addToSubset(0, 3)
        part.addToSubset(1, 4)
        part.addToSubset(1, 5)
        PC = nk.centrality.PermanenceCentrality(self.L, part)
        PC.run()
        self.assertEqual(PC.getIntraClustering(0), 0.0)
        self.assertEqual(PC.getPermanence(0), -1.0)

    def testRankPerNode(self):
        CL = nk.centrality.PageRank(self.L)
        CL.run()
        CLL = nk.centrality.PageRank(self.LL)
        CLL.run()
        # test if list of pairs and list of ranks have the same length
        self.assertEqual(
            len(CL.ranking()), len(nk.centrality.rankPerNode(CL.ranking()))
        )
        self.assertEqual(
            len(CLL.ranking()), len(nk.centrality.rankPerNode(CLL.ranking()))
        )

    def testSquareClusteringCoefficient(self):
        g = nk.Graph()
        g.addNodes(7)
        edges = [(0, 1), (1, 2), (2, 3), (0, 3), (3, 4), (4, 5), (5, 6), (6, 3)]
        [g.addEdge(*edge) for edge in edges]

        expected_result = [1 / 3, 1.0, 1 / 3, 0.2, 1 / 3, 1.0, 1 / 3]
        scores = nk.centrality.LocalSquareClusteringCoefficient(g).run().scores()
        self.assertListEqual(expected_result, scores)

    def testSciPyPageRank(self):
        CL = nk.centrality.SciPyPageRank(self.L)
        CL.run()
        CLL = nk.centrality.SciPyPageRank(self.LL)
        CLL.run()
        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))

    def testSciPyEVZ(self):
        CL = nk.centrality.SciPyEVZ(self.L)
        CL.run()
        CLL = nk.centrality.SciPyEVZ(self.LL)
        CLL.run()
        # test if lists have the same length
        self.assertEqual(len(CL.ranking()), len(CLL.ranking()))

    def testRelativeRankErrors(self):
        CL = nk.centrality.Betweenness(self.L)
        CL.run()
        CLL = nk.centrality.Betweenness(self.LL)
        CLL.run()
        self.assertEqual(
            len(CL.ranking()),
            len(nk.centrality.relativeRankErrors(CL.ranking(), CLL.ranking())),
        )

    def testTopCloseness(self):
        CC = nk.centrality.Closeness(
            self.L, True, nk.centrality.ClosenessVariant.GENERALIZED
        )
        CC.run()
        k = 5
        TC1 = nk.centrality.TopCloseness(self.L, k, True, True)
        TC1.run()
        TC2 = nk.centrality.TopCloseness(self.L, k, True, False)
        TC2.run()
        TC3 = nk.centrality.TopCloseness(self.L, k, False, True)
        TC3.run()
        TC4 = nk.centrality.TopCloseness(self.L, k, False, False)
        TC4.run()

        # Test if top nodes and scores lists have the same length
        def testTopKLists(with_trail):
            if not with_trail:
                self.assertEqual(len(TC1.topkNodesList()), k)
                self.assertEqual(len(TC2.topkNodesList()), k)
                self.assertEqual(len(TC3.topkNodesList()), k)
                self.assertEqual(len(TC4.topkNodesList()), k)
            self.assertEqual(
                len(TC1.topkNodesList(with_trail)), len(TC1.topkScoresList(with_trail))
            )
            self.assertEqual(
                len(TC2.topkNodesList(with_trail)), len(TC2.topkScoresList(with_trail))
            )
            self.assertEqual(
                len(TC3.topkNodesList(with_trail)), len(TC3.topkScoresList(with_trail))
            )
            self.assertEqual(
                len(TC4.topkNodesList(with_trail)), len(TC4.topkScoresList(with_trail))
            )

        # Test if the ranking is correct
        def testTopKRanking(with_trail):
            def zip_ranking(nodes, scores):
                return [(node, score) for node, score in zip(nodes, scores)]

            length = len(TC1.topkNodesList(with_trail))
            self.assertEqual(
                CC.ranking()[:length],
                zip_ranking(TC1.topkNodesList(), TC1.topkScoresList()),
            )
            self.assertEqual(
                CC.ranking()[:length],
                zip_ranking(TC2.topkNodesList(), TC2.topkScoresList()),
            )
            self.assertEqual(
                CC.ranking()[:length],
                zip_ranking(TC3.topkNodesList(), TC3.topkScoresList()),
            )
            self.assertEqual(
                CC.ranking()[:length],
                zip_ranking(TC4.topkNodesList(), TC4.topkScoresList()),
            )

        testTopKLists(False)
        testTopKLists(True)
        testTopKRanking(False)
        testTopKRanking(True)

    def testTopClosenessDegenerateInputs(self):
        # Issue #1483: results were padded with default entries when fewer than k
        # nodes were analyzed, returning duplicate node ids with closeness 0.
        G1 = nk.Graph(5)
        G1.addEdge(0, 1)
        for G in (nk.Graph(3), G1):
            for k in (1, 2, G.numberOfNodes()):
                TC = nk.centrality.TopCloseness(G, k)
                TC.run()
                topk = TC.topkNodesList()
                self.assertEqual(len(topk), k)
                self.assertEqual(len(topk), len(TC.topkScoresList()))
                self.assertEqual(len(topk), len(set(topk)))
        self.assertEqual(nk.centrality.TopCloseness(nk.Graph(3), 2).run().topkNodesList(), [0, 1])

        with self.assertRaises(RuntimeError):
            nk.centrality.TopCloseness(nk.Graph(5), 6)
        with self.assertRaises(RuntimeError):
            nk.centrality.TopCloseness(nk.Graph(5), 0)

    def testTopHarmonicCloseness(self):
        CC = nk.centrality.HarmonicCloseness(self.L, False)
        CC.run()
        scores = CC.scores()
        tol = 1e-6
        k = 5

        for useNBbound in [True, False]:
            thc = nk.centrality.TopHarmonicCloseness(self.L, k, useNBbound).run()
            self.assertEqual(len(thc.topkNodesList()), k)
            self.assertEqual(len(thc.topkScoresList()), k)
            self.assertGreaterEqual(len(thc.topkNodesList(True)), k)
            self.assertGreaterEqual(len(thc.topkScoresList(True)), k)

            for node, score in zip(thc.topkNodesList(True), thc.topkScoresList(True)):
                self.assertAlmostEqual(score, scores[node], delta=tol)

            for score_thc, score in zip(
                thc.topkScoresList(True), sorted(scores, reverse=True)
            ):
                self.assertAlmostEqual(score_thc, score, delta=tol)


class TestApproxElectricalClosenessParameters(unittest.TestCase):
    def testInvalidEpsilonAndKappa(self):
        # epsilon == 0 divides by zero in the number of USTs to sample and run() never
        # terminated.
        G = nk.Graph(5)
        for u, v in [(0, 1), (1, 2), (2, 3), (3, 4)]:
            G.addEdge(u, v)

        with self.assertRaises(ValueError):
            nk.centrality.ApproxElectricalCloseness(G, 0.0)
        with self.assertRaises(ValueError):
            nk.centrality.ApproxElectricalCloseness(G, 0.1, 1.0)

        apx = nk.centrality.ApproxElectricalCloseness(G, 0.5, 0.5)
        apx.run()
        self.assertEqual(len(apx.getDiagonal()), G.numberOfNodes())


class TestCentralityParameterValidation(unittest.TestCase):
    def testInvalidSamplingParameters(self):
        # ApproxBetweenness/DynApproxBetweenness with epsilon == 0 sampled forever
        # (the number of samples is proportional to 1/epsilon^2); EstimateBetweenness
        # and ApproxCloseness with zero samples divided by zero.
        G = nk.Graph(6)
        for u, v in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]:
            G.addEdge(u, v)

        with self.assertRaises(ValueError):
            nk.centrality.ApproxBetweenness(G, 0.0, 0.1)
        with self.assertRaises(ValueError):
            nk.centrality.ApproxBetweenness(G, 0.01, 0.0)
        with self.assertRaises(ValueError):
            nk.centrality.DynApproxBetweenness(G, 0.0, 0.1)
        with self.assertRaises(ValueError):
            nk.centrality.EstimateBetweenness(G, 0)
        with self.assertRaises(ValueError):
            nk.centrality.ApproxCloseness(G, 0)
        with self.assertRaises(ValueError):
            nk.centrality.ApproxCloseness(G, 6, -1.0)


if __name__ == "__main__":
    unittest.main()
