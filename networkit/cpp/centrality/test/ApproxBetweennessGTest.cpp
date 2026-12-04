/*
 * ApproxBetweennessGTest.cpp
 *
 *  Created on: 30.06.2014
 *      Author: moritzl
 */

#include <gtest/gtest.h>

#include <networkit/centrality/ApproxBetweenness.hpp>
#include <networkit/distance/Diameter.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>

#include <stdexcept>

namespace NetworKit {

class ApproxBetweennessGTest : public testing::Test {};

TEST_F(ApproxBetweennessGTest, benchApproxDiameterErdos) {
    ErdosRenyiGenerator gen(1000, 0.002);
    Graph G1 = gen.generate();
    ApproxBetweenness approx(G1, 0.05, 0.1);
    approx.run();
}

TEST_F(ApproxBetweennessGTest, testInvalidParameters) {
    // An epsilon of zero makes the number of samples infinite, which made run() loop
    // forever; delta outside of (0, 1) breaks the probability guarantee in the same way.
    Graph G(10, false, false);
    G.addEdge(0, 1);
    G.addEdge(1, 2);

    EXPECT_THROW(ApproxBetweenness(G, 0.0, 0.1), std::invalid_argument);
    EXPECT_THROW(ApproxBetweenness(G, -1.0, 0.1), std::invalid_argument);
    EXPECT_THROW(ApproxBetweenness(G, 0.01, 0.0), std::invalid_argument);
    EXPECT_THROW(ApproxBetweenness(G, 0.01, 1.0), std::invalid_argument);
    EXPECT_THROW(ApproxBetweenness(G, 0.01, 0.1, 0.0), std::invalid_argument);

    // valid parameters must still work
    ApproxBetweenness approx(G, 0.01, 0.1);
    approx.run();
}

} // namespace NetworKit
