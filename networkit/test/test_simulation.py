#!/usr/bin/env python3
import unittest
import networkit as nk


class TestSimulation(unittest.TestCase):
	def testSEIRRaisesOnEmptyGraph(self):
		sim = nk.simulation.EpidemicSimulationSEIR(nk.Graph(0), 5)
		with self.assertRaisesRegex(ValueError, "start node is not in the graph"):
			sim.run()

	def testSEIRGetData(self):
		G = nk.Graph(2)
		G.addEdge(0, 1)
		sim = nk.simulation.EpidemicSimulationSEIR(G, 4, zero=0)
		sim.run()
		data = sim.getData()
		self.assertEqual(list(data.columns), ["zero", "time", "state", "count"])
		self.assertEqual(len(data), 16)


if __name__ == "__main__":
	unittest.main()
