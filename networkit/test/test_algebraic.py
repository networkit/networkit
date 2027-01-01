#!/usr/bin/env python3
import unittest
import os
import networkit as nk
import numpy as np
import scipy
import random

class TestAlgebraic(unittest.TestCase):

	def testAdjacencyMatrixDenseDirected(self):
		G = nk.Graph(2, directed=True)
		G.addEdge(0,1)
		A = nk.algebraic.adjacencyMatrix(G, "dense")
		self.assertEqual(A[0][0], 0.0)
		self.assertEqual(A[0][1], 1.0)
		self.assertEqual(A[1][0], 0.0)
		self.assertEqual(A[1][1], 0.0)
		self.assertIsInstance(A, np.ndarray)

		G2 = nk.Graph(2, directed=True, weighted=False)
		G2.addEdge(0,1)
		A2 = nk.algebraic.adjacencyMatrix(G2, "dense")
		self.assertEqual(A[0][0], 0)
		self.assertEqual(A[0][1], 1)
		self.assertEqual(A[1][0], 0)
		self.assertEqual(A[1][1], 0)

	def testAdjacencyMatrixDenseUndirected(self):
		G = nk.Graph(2, directed=False)
		G.addEdge(0,1)
		A = nk.algebraic.adjacencyMatrix(G, "dense")
		self.assertEqual(A[0][0], 0.0)
		self.assertEqual(A[0][1], 1.0)
		self.assertEqual(A[1][0], 1.0)
		self.assertEqual(A[1][1], 0.0)
		self.assertIsInstance(A, np.ndarray)

		G2 = nk.Graph(2, directed=False, weighted=False)
		G2.addEdge(0,1)
		A2 = nk.algebraic.adjacencyMatrix(G2, "dense")
		self.assertEqual(A[0][0], 0)
		self.assertEqual(A[0][1], 1)
		self.assertEqual(A[1][0], 1)
		self.assertEqual(A[1][1], 0)
		
	def testAdjacencyMatrixSparse(self):	
		G = nk.Graph(3)
		G.addEdge(0,1)
		G.addEdge(1,2)
		A2 = nk.algebraic.adjacencyMatrix(G, "sparse")
		self.assertIsInstance(A2, scipy.sparse.csr_matrix)

	def testAdjacencyMatrixUnknownType(self):
		G = nk.Graph(2)
		G.addEdge(0, 1)
		with self.assertRaises(ValueError) as ctx:
			nk.algebraic.adjacencyMatrix(G, "bogus")
		self.assertIn("unknown matrix type", str(ctx.exception))

	def testPageRankMatrixEmptyGraph(self):
		emptied = nk.Graph(2)
		emptied.addEdge(0, 1)
		emptied.removeNode(0)
		emptied.removeNode(1)

		for graph in (nk.Graph(0), emptied):
			with self.subTest(upperNodeIdBound=graph.upperNodeIdBound()):
				matrix = nk.algebraic.PageRankMatrix(graph)
				self.assertIsInstance(matrix, scipy.sparse.csr_matrix)
				self.assertEqual(matrix.shape, (0, 0))
				self.assertEqual(matrix.nnz, 0)

	def testPageRankMatrixWithDeletedNodes(self):
		for directed in (False, True):
			for deleted in ([2], [0, 5]):
				with self.subTest(directed=directed, deleted=deleted):
					G = nk.Graph(6, weighted=True, directed=directed)
					for u in range(5):
						G.addEdge(u, u + 1, u + 2)
					for v in deleted:
						G.removeNode(v)
					matrix = nk.algebraic.PageRankMatrix(G)
					self.assertIsInstance(matrix, scipy.sparse.csr_matrix)
					matrix = matrix.toarray()
					self.assertEqual(matrix.shape, (6, 6))
					self.assertFalse(matrix[deleted].any())
					self.assertFalse(matrix[:, deleted].any())

					nodes = list(G.iterNodes())
					compact = nk.graphtools.getCompactedGraph(G, dict(zip(nodes, range(len(nodes)))))
					expected = nk.algebraic.PageRankMatrix(compact).toarray()
					np.testing.assert_allclose(matrix[np.ix_(nodes, nodes)], expected)

	def testPageRankMatrixWithDeletedLastNode(self):
		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		G.removeNode(2)
		matrix = nk.algebraic.PageRankMatrix(G).toarray()
		np.testing.assert_allclose(matrix, [[0.075, 0.85, 0], [0.85, 0.075, 0], [0, 0, 0]])

	def testSciPyPageRankWithDeletedNode(self):
		G = nk.Graph(2)
		G.removeNode(1)
		scores = nk.centrality.SciPyPageRank(G, normalized=True).run().scores()
		np.testing.assert_allclose(scores, [1.0])

	def testAdjacencyEigenvector(self):
		G = nk.readGraph("input/jazz2_directed.gml",nk.Format.GML)
		eigen1 = nk.algebraic.adjacencyEigenvector(G, 1)
		self.assertAlmostEqual(eigen1[0], 1.0000000000000004+7.45058059692383e-09j, delta=0.5)

	def testLaplacianMatrix(self):	
		G = nk.readGraph("input/jazz2_directed.gml",nk.Format.GML)
		B = nk.algebraic.laplacianMatrix(G)
		self.assertIsInstance(B, scipy.sparse.coo_matrix)

	def testLaplacianEigenvectorsDirected(self):	
		G = nk.readGraph("input/jazz2_directed.gml",nk.Format.GML)
		eigen = nk.algebraic.laplacianEigenvectors(G)
		self.assertAlmostEqual(eigen[0][0], 3.4994785119452635e-34+0j, delta=0.5)
		eigenIndex1 = nk.algebraic.laplacianEigenvector(G, 1)
		self.assertAlmostEqual(eigenIndex1[0], 8.15657495e-01+0.j, delta=0.5)
		
	def testLaplacianEigenvectorsUndirected(self):
		G2 = nk.readGraph("input/jazz2_undirected.gml",nk.Format.GML)
		eigen = nk.algebraic.laplacianEigenvectors(G2)
		self.assertAlmostEqual(eigen[0][0], 8.071939453165987e-18, delta=0.5)
		eigenIndex1 = nk.algebraic.laplacianEigenvector(G2, 1)
		self.assertAlmostEqual(eigenIndex1[0], 1.0, delta=0.5)

	def testEigenvectorIndex(self):
		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		G.addEdge(2, 3)

		Gd = nk.Graph(4, weighted=True, directed=True)
		Gd.addEdge(0, 1, 1.0)
		Gd.addEdge(1, 0, 1.0)
		Gd.addEdge(1, 2, 2.0)
		Gd.addEdge(2, 1, 1.0)
		Gd.addEdge(2, 3, 3.0)
		Gd.addEdge(3, 2, 1.0)

		for graph, maxIndex in ((G, 3), (Gd, 2)):
			for func, matrix in ((nk.algebraic.laplacianEigenvector, nk.algebraic.laplacianMatrix(graph).toarray()),
					(nk.algebraic.adjacencyEigenvector, nk.algebraic.adjacencyMatrix(graph, "dense"))):
				reference = np.sort(np.linalg.eigvals(matrix))
				for i in range(maxIndex):
					for reverse in (False, True):
						with self.subTest(directed=graph.isDirected(), func=func.__name__, i=i, reverse=reverse):
							value, vector = func(graph, i, reverse=reverse)
							expected = reference[i] if reverse else reference[-i - 1]
							self.assertAlmostEqual(value, expected)
							np.testing.assert_allclose(matrix @ vector, value * vector, atol=1e-8)
				with self.assertRaises(ValueError):
					func(graph, -1)

	def testEigenvectors(self):
		A = scipy.sparse.csr_matrix(np.array([[-1.3, 2.7, 0.2], [0.8, 4.1, 2.2], [2.1, 4.4, -1.9]]))
		eigen = nk.algebraic.eigenvectors(A)
		self.assertAlmostEqual(eigen[0][0], 5.89137873002843+0j, delta=0.5)

	def testEigenvectorsReverse(self):
		A = scipy.sparse.csr_matrix(np.array([[-1.3, 2.7, 0.2], [0.8, 4.1, 2.2], [2.1, 4.4, -1.9]]))
		eigen = nk.algebraic.eigenvectors(A, reverse=True)
		self.assertAlmostEqual(eigen[0][0], -2.495689365014214+0.517336521966834j, delta=0.5)	

if __name__ == "__main__":
	unittest.main()
