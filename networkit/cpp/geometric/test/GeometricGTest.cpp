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
#include <gmock/gmock.h>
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
    EXPECT_THAT([]() -> void { HyperbolicSpace::getTargetRadius(10, 10 * 8 / 2.0, 1); },
                testing::ThrowsMessage<std::runtime_error>(testing::HasSubstr("did not reach")));
}

TEST_F(GeometricGTest, testHyperbolicTargetRadiusFailedBracketStillConverges) {
    // These targets fail the old bracket assertions, yet the search converges (issue #1671).
    const std::vector<std::tuple<double, double, double>> cases = {
        {35, 19, 1}, {70, 38, 1}, {16, 9, 1.5}}; // (n, average degree, alpha = (gamma - 1) / 2)
    for (const auto &[n, avgDegree, alpha] : cases) {
        const double radius = HyperbolicSpace::getTargetRadius(n, n * avgDegree / 2, alpha);
        EXPECT_NEAR(HyperbolicSpace::getExpectedDegree(n, alpha, radius), avgDegree, 0.01);
    }
}

TEST_F(GeometricGTest, testHyperbolicTargetRadiusCold) {
    const double radius = HyperbolicSpace::getTargetRadius(1000, 5000);
    EXPECT_NEAR(HyperbolicSpace::getExpectedDegree(1000, 1, radius), 10, 0.01);
TEST_F(GeometricGTest, testNativeDistanceLargeRadiusStability) {
    // Regression: the naive form
    //     cosh(r1)cosh(r2) - sinh(r1)sinh(r2)cos(dphi)
    // cancels catastrophically for large radii: at r ~ 22 the products
    // are ~5e18 (ULP ~1000) while the true coshDist is ~50, so the
    // subtraction returned garbage below 1 and the guard silently mapped
    // it to distance 0. QuadNode sampling then tripped
    // assert(distance >= distancePair.first) and debug builds aborted
    // (debugHyperbolicHighTemperatureGraphs).
    // Invariant broken by the cancellation: |r1 - r2| is a strict lower
    // bound for the hyperbolic distance (equality iff equal angles).

    struct Pair {
        double a1, r1, a2, r2;
    };
    const Pair pairs[] = {
        // the exact pair that aborted debugHyperbolicHighTemperatureGraphs
        {4.2504013352897401, 22.85932849596513, 4.2504013304825836, 21.569539828926963},
        {0.0, 25.0, 1e-9, 24.0},
        {3.0, 20.0, 3.0 + 1e-12, 26.0},
    };
    for (const auto& pr : pairs) {
        double d = HyperbolicSpace::nativeDistance(pr.a1, pr.r1, pr.a2, pr.r2);
        double dRev = HyperbolicSpace::nativeDistance(pr.a2, pr.r2, pr.a1, pr.r1);
        EXPECT_GE(d, std::abs(pr.r1 - pr.r2) - 1e-9) << "radial lower bound violated";
        EXPECT_DOUBLE_EQ(d, dRev);
        EXPECT_GT(d, 0.0);
    }

    // Randomized battery: large radii, small angle gaps (the cancellation
    // regime). Lower bound must hold for every sample.
    Aux::Random::setSeed(42, false);
    for (int i = 0; i < 500; i++) {
        double r1 = 15 + 10 * Aux::Random::real();
        double r2 = 15 + 10 * Aux::Random::real();
        double a1 = 2 * std::numbers::pi * Aux::Random::real();
        double a2 = a1 + (Aux::Random::real() - 0.5) * 0.01;
        if (a2 < 0)
            a2 += 2 * std::numbers::pi;
        if (a2 >= 2 * std::numbers::pi)
            a2 -= 2 * std::numbers::pi;
        double d = HyperbolicSpace::nativeDistance(a1, r1, a2, r2);
        EXPECT_GE(d, std::abs(r1 - r2) - 1e-9)
            << "radial lower bound violated at r1=" << r1 << " r2=" << r2 << " a1=" << a1;
    }

    // Equal angles: exact |dr| via the shortcut path.
    EXPECT_DOUBLE_EQ(3.0, HyperbolicSpace::nativeDistance(1.0, 20.0, 1.0, 23.0));
}

} /* namespace NetworKit */
