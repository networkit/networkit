/*
 * EvaluationMetric.cpp
 *
 *  Created on: 17.03.2015
 *      Author: Kolja Esders
 */

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Parallel.hpp>
#include <networkit/linkprediction/EvaluationMetric.hpp>
#include <networkit/linkprediction/PredictionsSorter.hpp>

namespace NetworKit {

EvaluationMetric::EvaluationMetric() : testGraph(nullptr) {}

EvaluationMetric::EvaluationMetric(const Graph &testGraph) : testGraph(&testGraph) {}

void EvaluationMetric::setTestGraph(const Graph &newTestGraph) {
    testGraph = &newTestGraph;
}

std::pair<std::vector<double>, std::vector<double>>
EvaluationMetric::getCurve(std::vector<LinkPredictor::prediction> predictions,
                           count numThresholds) {
    if (testGraph == nullptr) {
        throw std::logic_error("Set testGraph first.");
    } else if (predictions.empty()) {
        throw std::logic_error("predictions.size() == 0");
    } else if (numThresholds < 2) {
        throw std::invalid_argument("numThresholds < 2: At least 2 thresholds needed for curve.");
    }
    PredictionsSorter::sortByScore(predictions);

    // Generate ceil(i * n / intervals) without floating point or a large product.
    // Starting the remainder at intervals - 1 rounds each rank up.
    const count n = predictions.size();
    const count intervals = std::min(n, numThresholds - 1);
    const count step = n / intervals;
    const count extra = n % intervals;
    count remainder = intervals - 1;
    index rank = 0;
    thresholds.assign(1, 0);
    for (index i = 1; i <= intervals; ++i) {
        rank += step;
        remainder += extra;
        if (remainder >= intervals) {
            ++rank;
            remainder -= intervals;
        }

        // A score threshold includes the whole tie. Skip ranks already covered by it
        // so we walk each block at most once.
        if (rank <= thresholds.back())
            continue;
        index threshold = rank;
        while (threshold < n && predictions[threshold].second == predictions[rank - 1].second)
            ++threshold;
        thresholds.push_back(threshold);
    }
    this->predictions = predictions;
    calculateStatisticalMeasures();
    generatedPoints = generatePoints();
    return generatedPoints;
}

double EvaluationMetric::getAreaUnderCurve(
    std::pair<std::vector<double>, std::vector<double>> curve) const {
    if (curve.first.size() < 2) {
        throw std::invalid_argument("At least 2 points needed for AUC.");
    } else if (curve.first.size() != curve.second.size()) {
        throw std::invalid_argument("X- and Y-vector differ in size().");
    }
    // Sort points so that x-values start at zero.
    sortPointsOfCurve(curve);
    double AUC = 0;
    for (index i = 0; i < curve.first.size() - 1; ++i) {
        // Trapezoid rule
        AUC +=
            0.5 * (curve.first[i + 1] - curve.first[i]) * (curve.second[i] + curve.second[i + 1]);
    }
    return AUC;
}

double EvaluationMetric::getAreaUnderCurve() const {
    if (generatedPoints.first.empty()) {
        throw std::logic_error("Call getCurve first or use getAreaUnderCurve(curve).");
    }
    return getAreaUnderCurve(generatedPoints);
}

void EvaluationMetric::calculateStatisticalMeasures() {
#pragma omp parallel sections
    {
#pragma omp section
        setTrueAndFalsePositives();
#pragma omp section
        setTrueAndFalseNegatives();
#pragma omp section
        setPositivesAndNegatives();
    }
}

void EvaluationMetric::setTrueAndFalsePositives() {
    count tmpTruePositives = 0;
    count tmpFalsePositives = 0;
    truePositives.clear();
    falsePositives.clear();
    std::vector<index>::iterator thresholdIt = thresholds.begin();
    for (index i = 0; i < predictions.size(); ++i) {
        // Check in the beginning to catch threshold = 0 as well.
        if (thresholdIt != thresholds.end() && i == *thresholdIt) {
            truePositives.push_back(tmpTruePositives);
            falsePositives.push_back(tmpFalsePositives);
            ++thresholdIt;
        }
        bool hasEdge = testGraph->hasEdge(predictions[i].first.first, predictions[i].first.second);
        if (hasEdge) {
            tmpTruePositives++;
        } else {
            tmpFalsePositives++;
        }
    }
    // If there is a threshold at predictions.size() add it as well
    if (thresholdIt != thresholds.end()) {
        truePositives.push_back(tmpTruePositives);
        falsePositives.push_back(tmpFalsePositives);
    }
}

void EvaluationMetric::setTrueAndFalseNegatives() {
    count tmpTrueNegatives = 0;
    count tmpFalseNegatives = 0;
    trueNegatives.clear();
    falseNegatives.clear();
    std::vector<index>::reverse_iterator thresholdIt = thresholds.rbegin();
    for (index i = predictions.size(); i > 0; --i) {
        // Check in the beginning to catch threshold = predictions.size().
        if (thresholdIt != thresholds.rend() && i == *thresholdIt) {
            trueNegatives.push_back(tmpTrueNegatives);
            falseNegatives.push_back(tmpFalseNegatives);
            if (*thresholdIt != 0)
                ++thresholdIt;
        }
        bool hasEdge =
            testGraph->hasEdge(predictions[i - 1].first.first, predictions[i - 1].first.second);
        if (hasEdge) {
            tmpFalseNegatives++;
        } else {
            tmpTrueNegatives++;
        }
    }
    // If there is a threshold at 0 add it as well
    if (thresholdIt != thresholds.rend()) {
        trueNegatives.push_back(tmpTrueNegatives);
        falseNegatives.push_back(tmpFalseNegatives);
    }
    // We need to reverse so that TN/FN and TP/FP have the same index for a given threshold.
    // As we have started at the bottom of the predictions we need to reverse our results since
    // the TP/FP calculation started at the top.
    std::reverse(trueNegatives.begin(), trueNegatives.end());
    std::reverse(falseNegatives.begin(), falseNegatives.end());
}

void EvaluationMetric::setPositivesAndNegatives() {
    numPositives = 0;
#pragma omp parallel for
    for (omp_index i = 0; i < static_cast<omp_index>(predictions.size()); ++i) {
        if (testGraph->hasEdge(predictions[i].first.first, predictions[i].first.second)) {
#pragma omp atomic
            numPositives++;
        }
    }
    numNegatives = predictions.size() - numPositives;
}

void EvaluationMetric::sortPointsOfCurve(
    std::pair<std::vector<double>, std::vector<double>> &curve) const {
    // Create a permutation that you would use in sorting the x-values ascendingly
    std::vector<int> permutation(curve.first.size());
    std::iota(permutation.begin(), permutation.end(), 0);
    // Keep the order of points with equal x-values (e.g. vertical segments of a ROC curve).
    std::ranges::stable_sort(permutation, {},
                             [&](int point) -> double { return curve.first[point]; });
    // Actually sort x-vector
    Aux::Parallel::sort(curve.first.begin(), curve.first.end());
    // Apply the permutation to the y-vector
    std::vector<double> sortedY(permutation.size());
    std::transform(permutation.begin(), permutation.end(), sortedY.begin(),
                   [&](int i) { return curve.second[i]; });
    curve.second = sortedY;
}

} // namespace NetworKit
