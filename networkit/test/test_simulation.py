import unittest

import networkit as nk


class TestSEIR(unittest.TestCase):
    def testReRunResetsStats(self):
        # Regression: run() appended to the stats member and mutated the
        # start — a second run doubled the timeline (DataFrame rows) and
        # silently reused the first run's random zero node.
        G = nk.Graph(6)
        for u, v in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]:
            G.addEdge(u, v)
        sim = nk.simulation.EpidemicSimulationSEIR(G, 5, 0.5, 2, 3, 0)
        sim.run()
        self.assertEqual(len(sim.getData()), 20)  # 5 timesteps x 4 states
        sim.run()
        data = sim.getData()
        self.assertEqual(len(data), 20)  # without the fix: 40
        self.assertTrue((data["zero"] == 0).all())


if __name__ == "__main__":
    unittest.main()