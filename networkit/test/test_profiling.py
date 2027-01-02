#!/usr/bin/env python3
import math
import multiprocessing
import unittest
import warnings
from unittest.mock import patch

import networkit as nk
import numpy as np
from networkit.profiling import plot
from networkit.profiling import stat as stat_module
from networkit.profiling.job import Job
from networkit.profiling.multiprocessing_helper import ThreadPool
from networkit.profiling.profiling import Config, Profile
from networkit.profiling.stat import Correlation, Stat


class TestTheme(unittest.TestCase):
	@unittest.skipUnless(plot.have_mpl, "matplotlib is required")
	def testRcParamsForLightTheme(self):
		theme = plot.Theme()
		self.assertEqual(theme.getRcParams(), {})
		theme.set("light", (1, 0, 0))
		self.assertEqual(theme.getRcParams(), {})


class TestThreadPoolWorkers(unittest.TestCase):
	def testWorkersAreDaemonicWhenStarted(self):
		before = set(multiprocessing.active_children())
		pool = ThreadPool(2)
		workers = [p for p in multiprocessing.active_children() if p not in before]
		try:
			self.assertIs(pool.isParallel(), True)
			self.assertEqual(pool.numberOfWorkers(), 2)
			self.assertEqual(len(workers), 2)
			self.assertEqual([worker.daemon for worker in workers], [True, True])
		finally:
			pool.join()
			for worker in workers:
				worker.join(timeout=30)
		self.assertEqual([worker.is_alive() for worker in workers], [False, False])


class TestJob(unittest.TestCase):
	def testRunRaisesNotImplementedError(self):
		with self.assertRaises(NotImplementedError) as ctx:
			Job("type", "name").run()
		self.assertIn("overwrite this method", str(ctx.exception))


class TestProfilingConfig(unittest.TestCase):
	def testCreateConfigUnknownPresetRaisesValueError(self):
		with self.assertRaises(ValueError) as ctx:
			Config.createConfig("typo")
		msg = str(ctx.exception)
		self.assertIn("unknown preset", msg)
		self.assertIn("typo", msg)

	def testCreateConfigKnownPresets(self):
		for preset in ("complete", "minimal", "default"):
			cfg = Config.createConfig(preset)
			self.assertIsInstance(cfg, Config)


class TestProfileCreate(unittest.TestCase):
	def testCreateOnOneAndTwoNodeGraphs(self):
		# Issue #1498: KPathCentrality scores are NaN on these graphs, and
		# Profile.create used to divide by zero inside ranked().
		for n in (1, 2):
			with self.subTest(n=n):
				self.assertIsInstance(Profile.create(nk.Graph(n)), Profile)

	def testCreateWithPartitionMeasures(self):
		# Timings for assortativity and centralization only exist for node centralities;
		# partition-only configs used to raise UnboundLocalError, and a partition after
		# a centrality reported that centrality's timings.
		G = nk.Graph(3)
		G.addEdge(0, 1)
		G.addEdge(1, 2)
		G.addEdge(0, 2)
		for measures in (["Partition.Communities"], ["Centrality.Degree", "Partition.Communities"]):
			with self.subTest(measures=measures):
				cfg = Config()
				for measure in measures:
					cfg.setMeasure(measure)
				profile = Profile.create(G, config=cfg)
				self.assertEqual(profile.getElapsedTime("Partition.Communities")[3:], (0.0, 0.0))


class TestStat(unittest.TestCase):
	def _correlationValues(self, sampleA, sampleB, offsets):
		rankedA = list(nk.helpers.ranked(sampleA))
		rankedB = list(nk.helpers.ranked(sampleB))
		with warnings.catch_warnings():
			warnings.simplefilter("error", RuntimeWarning)
			statA = Stat("a", (sampleA, sorted(sampleA), rankedA, False)).run()
			statB = Stat("b", (sampleB, sorted(sampleB), rankedB, False)).run()
			with patch.object(stat_module, "have_plt", True), patch.object(
				stat_module, "plt", create=True
			) as plt:
				image = plt.hexbin.return_value
				image.get_array.return_value = np.array([len(sampleA)])
				image.get_offsets.return_value = np.array(offsets)
				image.get_paths.return_value = [object()]
				values = Correlation(
					"a", ("b", sampleA, rankedA, statA, sampleB, rankedB, statB)
				).run()[1]["Value"]
		return values, statA, statB

	def testRunRejectsEmptySample(self):
		# Issue #1503: Stat.run used to raise IndexError on an empty sample.
		for calculatePie in (False, True):
			with self.subTest(calculatePie=calculatePie):
				with self.assertRaises(ValueError) as ctx:
					Stat("measure", ([], [], [], calculatePie)).run()
				self.assertIn("empty", str(ctx.exception))

	def testRunOnNonEmptySample(self):
		# Control: a normal sample must still be computed as before.
		sample = [1.0, 2.0, 3.0]
		with warnings.catch_warnings():
			warnings.simplefilter("error", RuntimeWarning)
			results = Stat("measure", (sample, sorted(sample), [0, 1, 2], False)).run()
		self.assertEqual(results["Properties"]["Size"], 3)
		self.assertEqual(results["Location"]["Min"], 1.0)
		self.assertEqual(results["Location"]["Max"], 3.0)

	def testRunPinsDescriptiveStatistics(self):
		sample = [1, 2, 3, 4, 10]
		with warnings.catch_warnings():
			warnings.simplefilter("error", RuntimeWarning)
			results = Stat(
				"measure", (sample, sorted(sample), list(nk.helpers.ranked(sample)), False)
			).run()
		expected = {
			("Location", "Arithmetic Mean"): 4.0,
			("Dispersion", "Variance"): 12.5,
			("Dispersion", "Uncorrected Variance"): 10.0,
			("Location", "1st Quartile"): 2,
			("Location", "Median"): 3,
			("Location", "3rd Quartile"): 4,
			("Location", "Interquartile Mean"): 3.0,
		}
		self.assertEqual(
			{(section, key): results[section][key] for section, key in expected}, expected
		)
		floatKeys = (
			("Location", "Arithmetic Mean"),
			("Location", "Interquartile Mean"),
			("Dispersion", "Uncorrected Variance"),
			("Dispersion", "Uncorrected Variance (Rank)"),
			("Dispersion", "Variance"),
			("Dispersion", "Variance (Rank)"),
			("Dispersion", "Coefficient Of Variation"),
			("Dispersion", "Uncorrected Coefficient Of Variation"),
			("Shape", "Skewness YP"),
			("Shape", "Skewness M"),
			("Shape", "Kurtosis"),
		)
		for section, key in floatKeys:
			with self.subTest(section=section, key=key):
				self.assertIs(type(results[section][key]), float)
		self.assertAlmostEqual(results["Shape"]["Skewness M"], 0.8145870119269027)
		self.assertAlmostEqual(results["Shape"]["Kurtosis"], -1.21568)

	def testInterquartileMeanPropagatesNan(self):
		sample = [float("nan"), 1.0, 2.0, 3.0]
		with warnings.catch_warnings():
			warnings.simplefilter("ignore", RuntimeWarning)
			results = Stat(
				"measure", (sample, sorted(sample), list(nk.helpers.ranked(sample)), False)
			).run()
		self.assertTrue(math.isnan(results["Location"]["Interquartile Mean"]))

	def _binning(self, sample):
		with warnings.catch_warnings():
			warnings.simplefilter("ignore", RuntimeWarning)
			results = Stat(
				"measure", (sample, sorted(sample), list(nk.helpers.ranked(sample)), False)
			).run()
		return results["Binning"]

	def testHistogramCountsValuesOnInnerEdgesInTheLowerBin(self):
		binning = self._binning([10, 0, 4, 1, 2, 3, 5])
		self.assertEqual(binning["Intervals Histogram"], [0, 2, 4, 6, 8, 10])
		self.assertEqual(binning["Absolute Frequencies Histogram"], [3, 2, 1, 0, 1])
		self.assertEqual(binning["Absolute Frequencies CDF"], [1, 2, 3, 4, 5, 6, 7])
		for key in ("Absolute Frequencies Histogram", "Absolute Frequencies CDF"):
			with self.subTest(key=key):
				self.assertEqual([type(x) for x in binning[key]], [int] * len(binning[key]))

	def testHistogramOfAConstantSample(self):
		binning = self._binning([2.0, 2.0, 2.0])
		self.assertEqual(binning["Absolute Frequencies Histogram"], [3])
		self.assertEqual(binning["Absolute Frequencies CDF"], [3])

	def testHistogramWhenTheMaximumIsBelowTheLastBin(self):
		# Rounding, or an infinite or NaN edge, puts the maximum into an earlier bin.
		inf = float("inf")
		for sample, histogram, cdf in (
			([1.0, math.nextafter(1.0, 2.0)], [1, 0, 1, 0, 0], [1, 2]),
			([1.0, inf], [2, 0, 0, 0, 0], [2]),
			([-inf, 1.0], [2, 0, 0, 0, 0], [2]),
		):
			with self.subTest(sample=sample):
				binning = self._binning(sample)
				self.assertEqual(binning["Absolute Frequencies Histogram"], histogram)
				self.assertEqual(binning["Absolute Frequencies CDF"], cdf)

	def testHistogramCountsNanInTheBinOfTheValueBeforeIt(self):
		binning = self._binning([1.0, 2.0, float("nan"), 3.0])
		self.assertEqual(binning["Absolute Frequencies Histogram"], [1, 0, 2, 0, 1])
		self.assertEqual(binning["Absolute Frequencies CDF"], [1, 3, 4])

	def testHistogramOfNonFiniteSamples(self):
		# The bin edges of these samples are all infinite or all NaN.
		for value in (float("-inf"), float("nan")):
			with self.subTest(value=value):
				binning = self._binning([value] * 3)
				self.assertEqual(binning["Absolute Frequencies Histogram"], [3])
				self.assertEqual(binning["Absolute Frequencies CDF"], [3])

	def testCorrelationPinsTiedSamples(self):
		sampleA = [1, 1, 2, 3, 3]
		sampleB = [5, 4, 4, 2, 1]
		results, _, _ = self._correlationValues(sampleA, sampleB, [[0, 0]])
		self.assertAlmostEqual(results["Covariance"], -1.2)
		self.assertAlmostEqual(results["Covariance (Rank)"], -1.65)
		self.assertAlmostEqual(results["Pearson's Correlation Coefficient"], -0.9128709291752768)
		self.assertAlmostEqual(results["Spearman's Rank Correlation Coefficient"], -0.8922178162191939)
		self.assertAlmostEqual(results["Fechner's Correlation Coefficient"], -0.6)
		for key in (
			"Covariance",
			"Covariance (Rank)",
			"Pearson's Correlation Coefficient",
			"Spearman's Rank Correlation Coefficient",
		):
			with self.subTest(key=key):
				self.assertIs(type(results[key]), float)

	def testCorrelationConstantSamplesReturnNanWithoutWarnings(self):
		sampleA = [2.0, 2.0, 2.0]
		sampleB = [5.0, 5.0, 5.0]
		results, _, _ = self._correlationValues(sampleA, sampleB, [[2.0, 5.0]])
		self.assertTrue(math.isnan(results["Pearson's Correlation Coefficient"]))
		self.assertTrue(math.isnan(results["Spearman's Rank Correlation Coefficient"]))

	def testInfiniteSamplesPreserveResultsWithoutWarnings(self):
		# Repeated negative infinity has defined Stat and Correlation results.
		sampleA = [float("-inf")] * 4
		sampleB = [4.0, 3.0, 2.0, 1.0]
		correlation, statA, _ = self._correlationValues(
			sampleA, sampleB, [[float("-inf"), 1.0]]
		)

		self.assertEqual(statA["Location"]["Arithmetic Mean"], float("-inf"))
		self.assertEqual(statA["Location"]["Interquartile Mean"], float("-inf"))
		self.assertTrue(math.isnan(statA["Dispersion"]["Uncorrected Variance"]))
		self.assertTrue(math.isnan(statA["Shape"]["Skewness M"]))
		self.assertTrue(math.isnan(statA["Shape"]["Kurtosis"]))
		self.assertTrue(math.isnan(correlation["Covariance"]))
		self.assertTrue(math.isnan(correlation["Pearson's Correlation Coefficient"]))
		self.assertTrue(math.isnan(correlation["Spearman's Rank Correlation Coefficient"]))


if __name__ == "__main__":
	unittest.main()
