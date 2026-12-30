#!/usr/bin/env python3
import unittest

import networkit as nk


class TestEmbedding(unittest.TestCase):
	def testNode2VecRaisesOnZeroWalkCount(self):
		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		G.addEdge(2, 0)
		with self.assertRaisesRegex(ValueError, "must be positive"):
			nk.embedding.Node2Vec(G, 1, 1, 5, 0, 8)


if __name__ == "__main__":
	unittest.main()
