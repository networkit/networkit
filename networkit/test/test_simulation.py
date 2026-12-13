#!/usr/bin/env python3
import unittest
import networkit as nk


class TestSimulation(unittest.TestCase):
	def testSEIRRejectsInvalidStartNode(self):
		# GraphTools::randomNode returns none for an empty graph; infecting the
		# resolved start node used to write out of bounds (segmentation fault).
		sim = nk.simulation.EpidemicSimulationSEIR(nk.Graph(0), 5)
		with self.assertRaises(ValueError):
			sim.run()

		G = nk.Graph(4)
		G.addEdge(0, 1)
		G.removeNode(2)
		for start in (2, 100):
			with self.subTest(start=start):
				sim = nk.simulation.EpidemicSimulationSEIR(G, 5, zero=start)
				with self.assertRaises(ValueError):
					sim.run()

	def testSEIRStillRuns(self):
		G = nk.Graph(6)
		for u in range(5):
			G.addEdge(u, u + 1)
		for zero in (0, nk.none):
			with self.subTest(zero=zero):
				sim = nk.simulation.EpidemicSimulationSEIR(G, 4, zero=zero)
				sim.run()
				self.assertEqual(len(sim.getData()), 16)


if __name__ == "__main__":
	unittest.main()
