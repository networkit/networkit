#
# file: stat.py
# author: Mark Erb
#

from . import job

import math

import numpy as np
from scipy import stats

try:
	import matplotlib.pyplot as plt
except ImportError:
	have_plt = False
else:
	have_plt = True

from ..support import MissingDependencyError


class Stat(job.Job):
	""" statistical computation object """
	
	def __init__(self, name, params):
		""" constructor: see PlotJob and .run() """
		job.Job.__init__(
			self,
			"Stat",
			name
		)
		self.__params = params

	def run(self):
		""" computation """
		(sample, sampleSorted, sampleRanked, calculatePie) = self.__params
		n = len(sample)
		if n == 0:
			# min/max/mean/stddev of an empty sample are undefined; report that
			# explicitly instead of failing with an IndexError on sampleSorted[0].
			raise ValueError("Stat.run: sample is empty (n=0), statistics are undefined")

		results = {}
		results["Properties"] = {}
		results["Location"] =  {}
		results["Dispersion"] =  {}
		results["Shape"] =  {}
		results["Binning"] = {}
		results["Distribution"] = {}
		sampleArray = np.asarray(sample, dtype=float)
		sampleRankedArray = np.asarray(sampleRanked, dtype=float)
		with np.errstate(invalid="ignore", over="ignore", divide="ignore"):
			arithmeticMean = float(np.mean(sampleArray))
			variance_uncorrected = float(np.var(sampleArray))
			variance_Rank_uncorrected = float(np.var(sampleRankedArray))
			variance = float(np.var(sampleArray, ddof=1)) if n > 1 else float("nan")
			variance_Rank = float(np.var(sampleRankedArray, ddof=1)) if n > 1 else float("nan")

		results["Properties"]["Size"] = n

		def funcMin():
			result = sampleSorted[0]
			return result
		results["Location"]["Min"] = min = funcMin()

		def funcMax():
			result = sampleSorted[n-1]
			return result
		results["Location"]["Max"] = max = funcMax()

		def funcBesselsCorrection():
			try:
				result = n / (n-1)
			except:
				result = float("nan")
			return result
		results["Properties"]["Bessel's Correction"] = besselsCorrection = funcBesselsCorrection()

		def hoelderMean(sample, p):
			result = 0
			for i in range(n):
				result += sample[i] ** p
			result /= n
			result **= 1 / p
			return result
		results["Location"]["Arithmetic Mean"] = arithmeticMean
		results["Location"]["Quadratic Mean"] = quadraticMean = hoelderMean(sample, 2)
		results["Location"]["Cubic Mean"] = cubicMean = hoelderMean(sample, 3)
		if min > 0:
			results["Location"]["Harmonic Mean"] = harmonicMean = hoelderMean(sample, -1)
		else:
			results["Location"]["Harmonic Mean"] = harmonicMean = float("nan")

		def funcArithmeticMeanRank():
			result = (n + 1) / 2
			return result
		results["Location"]["Arithmetic Mean (Rank)"] = arithmeticMean_Rank = funcArithmeticMeanRank()

		results["Dispersion"]["Uncorrected Variance"] = variance_uncorrected
		results["Dispersion"]["Uncorrected Variance (Rank)"] = variance_Rank_uncorrected
		results["Dispersion"]["Variance"] = variance
		results["Dispersion"]["Variance (Rank)"] = variance_Rank

		def funcStandardDeviation(variance):
			result = math.sqrt(variance)
			return result
		results["Dispersion"]["Standard Deviation"] = s_n = funcStandardDeviation(variance)
		results["Dispersion"]["Standard Deviation (Rank)"] = s_n_Rank = funcStandardDeviation(variance_Rank)
		results["Dispersion"]["Uncorrected Standard Deviation"] = s_n_uncorrected = funcStandardDeviation(variance_uncorrected)
		results["Dispersion"]["Uncorrected Standard Deviation (Rank)"] = s_n_Rank_uncorrected = funcStandardDeviation(variance_Rank_uncorrected)

		def funcCoefficientOfVariation(s_n, arithmeticMean):
			result = float("nan")
			if arithmeticMean != 0:
				result = s_n / arithmeticMean
			return result
		results["Dispersion"]["Coefficient Of Variation"] = c_v = funcCoefficientOfVariation(s_n, arithmeticMean)
		results["Dispersion"]["Coefficient Of Variation (Rank)"] = c_v_Rank = funcCoefficientOfVariation(s_n_Rank, arithmeticMean_Rank)
		results["Dispersion"]["Uncorrected Coefficient Of Variation"] = c_v = funcCoefficientOfVariation(s_n_uncorrected, arithmeticMean)
		results["Dispersion"]["Uncorrected Coefficient Of Variation (Rank)"] = c_v_Rank = funcCoefficientOfVariation(s_n_Rank_uncorrected, arithmeticMean_Rank)
		
		def funcAlphaQuartile(alpha):
			k_real = (alpha * n)
			k = math.floor(k_real)
			if (k != k_real) or (k < 1):
				result = sampleSorted[(k-1)+1]
			else:
				result = 0.5 * (sampleSorted[(k-1)] + sampleSorted[(k-1)+1])
			return result
		results["Location"]["1st Quartile"] = Q1 = funcAlphaQuartile(0.25)
		results["Location"]["Median"] = median = funcAlphaQuartile(0.5)
		results["Location"]["3rd Quartile"] = Q3 = funcAlphaQuartile(0.75)

		with np.errstate(invalid="ignore", over="ignore", divide="ignore"):
			IQM = (
				float("nan")
				if np.isnan(sampleArray).any()
				else float(stats.trim_mean(sampleArray, 0.25))
			)
		results["Location"]["Interquartile Mean"] = IQM

		def funcIQR():
			result = Q3 - Q1
			return result
		results["Dispersion"]["Interquartile Range"] = IQR = funcIQR()

		def funcSampleRange():
			result = max - min
			return result
		results["Dispersion"]["Sample Range"] = sampleRange = funcSampleRange()

		def funcMidRange():
			result = (min + max)/ 2
			return result
		results["Location"]["Mid-Range"] = midRange = funcMidRange()

		def funcSkewnessYP():
			result = float("nan")
			if s_n != 0:
				result = 3 * (arithmeticMean - median) / s_n
			return result
		results["Shape"]["Skewness YP"] = skewness_yp = funcSkewnessYP()

		with np.errstate(invalid="ignore", over="ignore", divide="ignore"):
			skewnewss_m = (
				float(np.mean(((sampleArray - arithmeticMean) / s_n) ** 3))
				if s_n != 0 else float("nan")
			)
			kurtosis = (
				float(np.mean(((sampleArray - arithmeticMean) / s_n) ** 4) - 3)
				if s_n != 0 else float("nan")
			)
		results["Shape"]["Skewness M"] = skewnewss_m
		results["Shape"]["Kurtosis"] = kurtosis

		def funcNumberOfBins(commulative):
			result = 1
			if min < max:
				if commulative:
					result = 256
				else:
					result = math.sqrt(n)
					if (result < 5):
						result = 5
					elif (result > 20):
						result = 20
			return int(result)
		results["Binning"]["Number Histogram"] = k_Bins_Histogram = funcNumberOfBins(False)
		k_Bins_CDF = funcNumberOfBins(True)

		def funcIntervals(numberOfBins):
			result = []
			w = sampleRange / numberOfBins
			result.append(min)
			for i in range(1, numberOfBins):
				result.append(min + w * i)
			result.append(max if min < max else max+10e-12)
			return result
		results["Binning"]["Intervals Histogram"] = intervalsHistogram = funcIntervals(k_Bins_Histogram)
		intervalsCDF = funcIntervals(k_Bins_CDF)

		sortedArray = np.asarray(sampleSorted, dtype=float)

		def funcBinAbsoluteFrequencies(numberOfBins, intervals, comulative):
			# A value belongs to the first bin whose upper edge is not smaller than it,
			# so a value on an inner edge is counted in the lower bin (numpy.histogram
			# counts it in the upper one). An upper edge of NaN is not smaller than any
			# value, and a NaN value stays in the bin of the value before it.
			upperEdges = np.array(intervals[1:], dtype=float)
			upperEdges[np.isnan(upperEdges)] = np.inf
			bins = np.searchsorted(np.maximum.accumulate(upperEdges), sortedArray)
			bins[np.isnan(sortedArray)] = 0
			bins = np.maximum.accumulate(bins)
			result = np.zeros(numberOfBins, dtype=int)
			np.add.at(result, bins, 1)
			if comulative:
				result = np.cumsum(result)
				# The bins after the one of the last value stay empty.
				result[bins[-1] + 1:] = 0
			return result.tolist()
		results["Binning"]["Absolute Frequencies Histogram"] = absoluteFrequenciesHistogram = funcBinAbsoluteFrequencies(k_Bins_Histogram, intervalsHistogram, False)
		absoluteFrequenciesCDF = funcBinAbsoluteFrequencies(k_Bins_CDF, intervalsCDF, True)

		def funcJoinEmptyBins(k_Bin, intervals, frequencies, commulative):
			result = k_Bin
			value = 0
			for i in range(k_Bin):
				if frequencies[k_Bin-i-1] == value:
					del frequencies[k_Bin-i-1]
					del intervals[k_Bin-i]
					result -= 1
				if commulative:
					value = frequencies[k_Bin-i-1]
			return result
		results["Binning"]["Number CDF"] = k_Bins_CDF = funcJoinEmptyBins(k_Bins_CDF, intervalsCDF, absoluteFrequenciesCDF, True)
		results["Binning"]["Absolute Frequencies CDF"] = absoluteFrequenciesCDF
		results["Binning"]["Intervals CDF"] = intervalsCDF

		def funcBinRelativeFrequencies(absoluteFrequencies):
			result = []
			for H in absoluteFrequencies:
				result.append(H / n)
			return result
		results["Binning"]["Relative Frequencies Histogram"] = relativeFrequenciesHistogram = funcBinRelativeFrequencies(absoluteFrequenciesHistogram)
		results["Binning"]["Relative Frequencies CDF"] = relativeFrequenciesCDF = funcBinRelativeFrequencies(absoluteFrequenciesCDF)

		def funcMode():
			index = 0
			max = 0
			for i in range(len(absoluteFrequenciesHistogram)):
				if absoluteFrequenciesHistogram[i] > max:
					max = absoluteFrequenciesHistogram[i]
					index = i
			result = ((intervalsHistogram[index]+intervalsHistogram[index+1]) / 2, max)
			return result
		results["Binning"]["Mode"] = mode = funcMode()

		def funcLowerOutliers():
			lowerBound = Q1 - IQR * 3
			upperBound = Q1 - IQR * 1.5
			result_lower = min
			result_upper = min
			state = 0
			for i in range(n):
				value = sampleSorted[i]
				if value >= lowerBound and state == 0:
					result_lower = value
					state = 1
				if value >= upperBound and state == 1:
					result_upper = value
					break
			return (result_lower, result_upper)
		results["Location"]["Outlier (Lower)"] = funcLowerOutliers()

		def funcUpperOutliers():
			lowerBound = Q3 + IQR * 1.5
			upperBound = Q3 + IQR * 3
			result_lower = max
			result_upper = max
			state = 0
			for i in range(n):
				value = sampleSorted[n-i-1]
				if value <= upperBound and state == 0:
					result_upper = value
					state = 1
				if value <= lowerBound and state == 1:
					result_lower = value
					break
			return (result_upper, result_lower)
		results["Location"]["Outlier (Upper)"] = funcUpperOutliers()

		if calculatePie:
			def funcPie():
				n = len(sample)
				sum = 0
				for i in range(n):
					sum += sample[i]

				min = 0.015
				cutSize = 0
				cutValue = 0
				relativeFrequencies = [0]
				for i in range(n):
					value = sampleSorted[i]/sum
					if value < min:
						relativeFrequencies[0] += value
						cutSize += 1
						cutValue += value
					else:
						relativeFrequencies.append(value)
				return (relativeFrequencies, cutSize)
			results["Binning"]["Pie"] = funcPie()

		return results


class Correlation(job.Job):
	""" correlation computation object """
	
	def __init__(self, name, params):
		""" constructor: see PlotJob and .run() """
		job.Job.__init__(
			self,
			"Correlation",
			name
		)
		self.__params = params

		
	def run(self):
		""" computation """
		(nameB, sample_1, sampleRanked_1, stat_1, sample_2, sampleRanked_2, stat_2) = self.__params
		n = len(sample_1)
		assert (n == len(sample_2)), "sample sizes are not equal"

		results = {}
		results["Value"] = {}
		sampleArray_1 = np.asarray(sample_1, dtype=float)
		sampleArray_2 = np.asarray(sample_2, dtype=float)
		sampleRankedArray_1 = np.asarray(sampleRanked_1, dtype=float)
		sampleRankedArray_2 = np.asarray(sampleRanked_2, dtype=float)
		with np.errstate(invalid="ignore", over="ignore", divide="ignore"):
			covariance = float(np.cov(sampleArray_1, sampleArray_2, ddof=0)[0, 1])
			covarianceRanked = float(
				np.cov(sampleRankedArray_1, sampleRankedArray_2, ddof=0)[0, 1]
			)
		results["Value"]["Covariance"] = covariance
		results["Value"]["Covariance (Rank)"] = covarianceRanked

		standardDeviationProduct = (
			stat_1["Dispersion"]["Uncorrected Standard Deviation"]
			* stat_2["Dispersion"]["Uncorrected Standard Deviation"]
		)
		standardDeviationRankProduct = (
			stat_1["Dispersion"]["Uncorrected Standard Deviation (Rank)"]
			* stat_2["Dispersion"]["Uncorrected Standard Deviation (Rank)"]
		)
		pearson = (
			covariance / standardDeviationProduct
			if standardDeviationProduct != 0 else float("nan")
		)
		spearman = (
			covarianceRanked / standardDeviationRankProduct
			if standardDeviationRankProduct != 0 else float("nan")
		)
		results["Value"]["Pearson's Correlation Coefficient"] = pearson
		results["Value"]["Spearman's Rank Correlation Coefficient"] = spearman

		def funcFechnersCorrelationCoefficent(arithmeticMean_1, arithmeticMean_2):
			result = 0
			for i in range(n):
				result += math.copysign(1.0, (sample_1[i] - arithmeticMean_1) * (sample_2[i] - arithmeticMean_2))
			result /= n
			return result
		results["Value"]["Fechner's Correlation Coefficient"] = funcFechnersCorrelationCoefficent(
			stat_1["Location"]["Arithmetic Mean"],
			stat_2["Location"]["Arithmetic Mean"]
		)
		
		def funcHexBinning(sample_1, sample_2):
			""" binning for scatter plots """
			result = {}
			n = 32
			if not have_plt:
				raise MissingDependencyError("matplotlib")
			fig = plt.figure()
			extent = [
				stat_1["Location"]["Min"],
				stat_1["Location"]["Max"],
				stat_2["Location"]["Min"],
				stat_2["Location"]["Max"]
			]
			image = plt.hexbin(
				sample_1,
				sample_2,
				gridsize = n,
				extent = extent
			)
			
			result["Grid Size"] = n
			result["Absolute Frequencies"] = frequencies = image.get_array()
			max = 0
			for value in frequencies:
				if max < value:
					max = value
			result["Max Frequency"] = max
			result["Offsets"] = image.get_offsets()
			result["Paths"] = image.get_paths()[0]
			plt.close(fig)
			return result
		results["Binning"] = funcHexBinning(
			sample_1,
			sample_2
		)

		return (nameB, results)
