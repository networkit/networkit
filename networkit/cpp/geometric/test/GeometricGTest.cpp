/*
 * GeometricGTest.cpp
 *
 *  Created on: 29.07.2014
 *      Author: moritzl
 */

#include <cmath>
#include <numbers>
#include <tuple>
#include <vector>
#include <gtest/gtest.h>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/geometric/HyperbolicSpace.hpp>
#include <networkit/viz/Point.hpp>

#include <cmath>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/geometric/HyperbolicSpace.hpp>
#include <networkit/geometric/Point2DWithIndex.hpp>

namespace NetworKit {

class GeometricGTest : public testing::Test {};

/**
 * test conversion of polar coordinates to cartesian coordinates and back
 */
TEST_F(GeometricGTest, testConversion) {
    Point2DWithIndex<double> a(6, 7);
    double epsilon = 10E-6;
    double angle, radius;
    HyperbolicSpace::cartesianToPolar(a, angle, radius);
    Point2DWithIndex<double> back = HyperbolicSpace::polarToCartesian(angle, radius);
    EXPECT_NEAR(a[0], back[0], epsilon);
    EXPECT_NEAR(a[1], back[1], epsilon);
    count n = 1000;
    vector<double> angles(n);
    vector<double> radii(n);
    HyperbolicSpace::fillPoints(angles, radii, 1, 1);
    for (index i = 0; i < n; i++) {
        Point2DWithIndex<double> point = HyperbolicSpace::polarToCartesian(angles[i], radii[i]);
        double phi, r;
        HyperbolicSpace::cartesianToPolar(point, phi, r);
        EXPECT_GE(phi, 0) << "Point (" << point[0] << "," << point[1]
                          << ") was not converted correctly";
        EXPECT_GE(r, 0);
        EXPECT_LE(std::abs(phi - angles[i]), epsilon);
        EXPECT_LE(std::abs(r - radii[i]), epsilon);
    }
}

/**
 * Test numeric stability of Euclidean Circle conversion
 */
TEST_F(GeometricGTest, testEuclideanCircleConsistency) {
    const count n = 100000;
    vector<double> angles(n);
    vector<double> radii(n);
    double stretch = 2;
    double alpha = 3;
    double epsilon = 10E-6;
    double R = stretch * HyperbolicSpace::hyperbolicAreaToRadius(n);
    HyperbolicSpace::fillPoints(angles, radii, R, alpha);

    for (index i = 0; i < n; i++) {
        radii[i] = HyperbolicSpace::hyperbolicRadiusToEuclidean(radii[i]);
    }

    for (index i = 0; i < n; i++) {
        Point2DWithIndex<double> cartesianPoint =
            HyperbolicSpace::polarToCartesian(angles[i], radii[i]);
        double r_e, euRadius;
        HyperbolicSpace::getEuclideanCircle(radii[i], R, r_e, euRadius);
        double mirrorangle = fmod(angles[i] + std::numbers::pi, 2 * std::numbers::pi);
        double mirrorradiusInside = std::abs(r_e - euRadius) - epsilon;
        Point2DWithIndex<double> counterPointInside =
            HyperbolicSpace::polarToCartesian(mirrorangle, mirrorradiusInside);
        EXPECT_LE(HyperbolicSpace::poincareMetric(cartesianPoint, counterPointInside), R)
            << "(" << cartesianPoint.getX() << ", " << cartesianPoint.getY() << ")"
            << " and (" << counterPointInside.getX() << ", " << counterPointInside.getY() << ")"
            << " are " << HyperbolicSpace::poincareMetric(cartesianPoint, counterPointInside)
            << " apart from each other, which is more than " << R << ".";

        double mirrorradiusOutside = std::abs(r_e - euRadius) + epsilon;
        Point2DWithIndex<double> counterPointOutside =
            HyperbolicSpace::polarToCartesian(mirrorangle, mirrorradiusOutside);
        EXPECT_GE(HyperbolicSpace::poincareMetric(cartesianPoint, counterPointOutside), R);
    }
}

TEST_F(GeometricGTest, testHyperbolicTargetRadius) {
    const count n = 5000;
    const double T = 10;
    const double k = 5;
    const double alpha = 1;
    double R = HyperbolicSpace::getTargetRadius(n, (n * k) / 2, alpha, T);
    EXPECT_NEAR(R, 167.08503, 1e-4);
}

TEST_F(GeometricGTest, testHyperbolicTargetRadiusUnreachableDegreeThrows) {
    // HyperbolicGenerator(10, 8) and DynamicHyperbolicGenerator(10, 8) make this call (gamma = 3).
    // The result is stored so that the search cannot be optimized away.
    volatile double radius = 0;
    EXPECT_THROW(radius = HyperbolicSpace::getTargetRadius(10, 10 * 8 / 2.0, 1),
                 std::runtime_error);
    EXPECT_EQ(radius, 0);
}

TEST_F(GeometricGTest, testHyperbolicTargetRadiusFailedBracketStillConverges) {
    // These targets fail the old bracket assertions, yet the search converges (issue #1671).
    const std::vector<std::tuple<double, double, double>> cases = {
        {35, 19, 1}, {70, 38, 1}, {16, 9, 1.5}}; // (n, average degree, alpha = (gamma - 1) / 2)
    for (const auto &[n, avgDegree, alpha] : cases) {
        const double radius = HyperbolicSpace::getTargetRadius(n, n * avgDegree / 2, alpha);
        EXPECT_TRUE(std::isfinite(radius));
        EXPECT_NEAR(HyperbolicSpace::getExpectedDegree(n, alpha, radius), avgDegree, 0.01);
    }
}

TEST_F(GeometricGTest, testHyperbolicTargetRadiusCold) {
    const double radius = HyperbolicSpace::getTargetRadius(1000, 5000);
    EXPECT_NEAR(HyperbolicSpace::getExpectedDegree(1000, 1, radius), 10, 0.01);
}

} /* namespace NetworKit */
