#!/usr/bin/env python3
import unittest

import networkit as nk


class TestEmbedding(unittest.TestCase):
	def testNode2VecInvalidParameters(self):
		# Non-positive walk length / walk count / dimension used to segfault
		# (N = 0: empty walk loops with out-of-bounds accesses).
		G = nk.Graph(6)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		G.addEdge(2, 0)
		G.addEdge(3, 4)
		G.addEdge(4, 5)
		G.addEdge(5, 3)
		G.addEdge(0, 3)
		for args in [(1, 1, 5, 0, 8), (1, 1, 5, 10, 0), (1, 1, 0, 10, 8)]:
			with self.subTest(args=args):
				with self.assertRaises(ValueError):
					nk.embedding.Node2Vec(G, *args)
		embed = nk.embedding.Node2Vec(G, 1, 1, 5, 2, 4)
		embed.run()
		self.assertEqual(len(embed.getFeatures()), 6)


if __name__ == "__main__":
	unittest.main()
