#!/usr/bin/env python3
import unittest
import os
import networkit as nk

class TestColoring(unittest.TestCase):

	def testSpectralColoring(self):
		G = nk.readGraph("input/karate.graph", nk.Format.METIS)
		spCol = nk.coloring.SpectralColoring(G)

		spCol.run()

		self.assertLessEqual(len(spCol.getColoring()), G.upperNodeIdBound())

	def checkProperColoring(self, G):
		spCol = nk.coloring.SpectralColoring(G)
		spCol.run()
		coloring = spCol.getColoring()
		self.assertEqual(set(coloring), set(G.iterNodes()))
		for u, v in G.iterEdges():
			self.assertNotEqual(coloring[u], coloring[v])

	def testSpectralColoringSmallGraphs(self):
		for n in [2, 4]:
			G = nk.Graph(n)
			for i in range(n if n > 2 else 1):
				G.addEdge(i, (i + 1) % n)
			self.checkProperColoring(G)

		G = nk.Graph(4, weighted=True)
		for i in range(4):
			G.addEdge(i, (i + 1) % 4, 2.5)
		self.checkProperColoring(G)

	def testSpectralColoringDirected(self):
		G = nk.Graph(20, directed=True)
		for i in range(20):
			G.addEdge(i, (i + 1) % 20)
			G.addEdge(i, (i + 7) % 20)
		self.checkProperColoring(G)

	def testSpectralColoringDeletedNodes(self):
		# The eigenvector budget is computed against upperNodeIdBound();
		# deleted nodes contribute zero-row eigenvectors that are useless
		# for splitting.
		G = nk.Graph(8)
		for u, v in [(1, 2), (2, 4), (4, 5), (5, 6), (6, 2), (1, 4)]:
			G.addEdge(u, v)
		for u in (0, 3, 7):
			G.removeNode(u)
		self.checkProperColoring(G)

	def testSpectralColoringSelfLoopsThrow(self):
		# Graphs with self-loops have no proper coloring; run() rejects
		# them.
		G = nk.Graph(3)
		G.addEdge(0, 0)
		G.addEdge(1, 2)
		spCol = nk.coloring.SpectralColoring(G)
		self.assertRaisesRegex(ValueError, "no proper coloring", spCol.run)

	def testSpectralColoringEdgeless(self):
		# Edgeless graphs get a single color (valid and optimal); the zero
		# adjacency matrix would make ARPACK fail.
		for n in (2, 4):
			G = nk.Graph(n)
			spCol = nk.coloring.SpectralColoring(G)
			spCol.run()
			coloring = spCol.getColoring()
			self.assertEqual(set(coloring), set(G.iterNodes()))
			self.assertEqual(len(set(coloring.values())), 1)

	def testSpectralColoringExhaustedEigenvectors(self):
		spCol = nk.coloring.SpectralColoring(nk.Graph(2))
		spCol.eigenvectors = []
		spCol.colors = {0: set([0, 1])}
		spCol.nextColor = 1
		with self.assertRaises(RuntimeError):
			spCol.split(0)
		self.assertEqual(spCol.nextColor, 1)

	def testSpectralColoringEmptyGraph(self):
		for directed in [False, True]:
			spCol = nk.coloring.SpectralColoring(nk.Graph(0, directed=directed))
			spCol.run()
			self.assertEqual(spCol.getColoring(), {})

if __name__ == "__main__":
	unittest.main()
