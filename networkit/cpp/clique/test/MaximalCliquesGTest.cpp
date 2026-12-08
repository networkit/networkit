#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <set>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/clique/MaximalCliques.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/EdgeListReader.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

class MaximalCliquesGTest : public testing::Test {};

TEST_F(MaximalCliquesGTest, testGetCliquesThrowsWithCallback) {
    Graph graph(0, false, true, false);
    MaximalCliques maxClique(graph, [&](const std::vector<node> &) {});
    EXPECT_THROW(maxClique.getCliques(), std::runtime_error);
}

TEST_F(MaximalCliquesGTest, testMaximalCliques) {

    METISGraphReader reader;
    Graph G = reader.read("input/hep-th.graph");

    node seed = 2;
    std::vector<node> sn(G.neighborRange(seed).begin(), G.neighborRange(seed).end());
    auto sneighbors = std::unordered_set<node>(sn.begin(), sn.end());
    sneighbors.insert(seed);
    const auto subG = GraphTools::subgraphFromNodes(G, sneighbors);

    MaximalCliques clique(subG);

    DEBUG("Call MaximalCliques()");

    clique.run();
    const auto &result = clique.getCliques();

    EXPECT_GT(result.size(), 0u);

    // check results (are they cliques?)
    for (auto cliq : result) {
        auto cli = std::unordered_set<node>(cliq.begin(), cliq.end());
        const auto cliqueGraph = GraphTools::subgraphFromNodes(G, cli);

        EXPECT_EQ(cliqueGraph.numberOfEdges(),
                  (cliqueGraph.numberOfNodes() * (cliqueGraph.numberOfNodes() - 1) / 2));
        EXPECT_EQ(cli.count(seed), 1u);
    }
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesOnWholeGraph) {

    METISGraphReader reader;
    Graph G = reader.read("input/hep-th.graph");

    MaximalCliques clique(G);

    DEBUG("Call MaximalCliques()");

    clique.run();
    const auto &result = clique.getCliques();

    EXPECT_GT(result.size(), 0u);

    // check results (are they cliques?)
    std::vector<bool> inClique(G.upperNodeIdBound());
    for (const auto &cliq : result) {
        for (node u : cliq) {
            inClique[u] = true;
        }

        const count expected_degree = cliq.size() - 1;

        for (node u : cliq) {
            count neighborsInClique = 0;
            G.forNeighborsOf(u, [&](node v) { neighborsInClique += inClique[v]; });

            EXPECT_EQ(expected_degree, neighborsInClique);
        }

        for (node u : cliq) {
            inClique[u] = false;
        }
    }
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesWithCallback) {

    METISGraphReader reader;
    Graph G = reader.read("input/hep-th.graph");

    std::vector<bool> inClique(G.upperNodeIdBound());

    count numCliques = 0;
    MaximalCliques clique(G, [&](const std::vector<node> &cliq) {
        ++numCliques;

        for (node u : cliq) {
            inClique[u] = true;
        }

        const count expected_degree = cliq.size() - 1;

        for (node u : cliq) {
            count neighborsInClique = 0;
            G.forNeighborsOf(u, [&](node v) { neighborsInClique += inClique[v]; });

            EXPECT_EQ(expected_degree, neighborsInClique);
        }

        for (node u : cliq) {
            inClique[u] = false;
        }
    });

    DEBUG("Call MaximalCliques()");

    clique.run();

    EXPECT_GT(numCliques, 1u);
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesAgainstBruteForce) {
    Aux::Random::setSeed(42, false);
    constexpr count n = 14;

    for (const double p : {0.1, 0.3, 0.5, 0.7, 0.9, 1.0}) {
        for (int repetition = 0; repetition < 10; ++repetition) {
            Graph G(n);
            std::vector<uint32_t> neighbors(n, 0);
            for (node u = 0; u < n; ++u) {
                for (node v = u + 1; v < n; ++v) {
                    if (Aux::Random::probability() < p) {
                        G.addEdge(u, v);
                        neighbors[u] |= 1u << v;
                        neighbors[v] |= 1u << u;
                    }
                }
            }

            // A set of nodes is a maximal clique if it is a clique without common neighbors
            std::vector<uint32_t> expected;
            for (uint32_t set = 1; set < (1u << n); ++set) {
                bool isClique = true;
                uint32_t common = (1u << n) - 1;
                for (node u = 0; u < n; ++u) {
                    if (set & (1u << u)) {
                        isClique &= (set & ~(neighbors[u] | (1u << u))) == 0;
                        common &= neighbors[u];
                    }
                }
                if (isClique && !common)
                    expected.push_back(set);
            }

            MaximalCliques cliques(G);
            cliques.run();

            std::vector<uint32_t> found;
            for (const auto &clique : cliques.getCliques()) {
                uint32_t set = 0;
                for (node u : clique)
                    set |= 1u << u;
                found.push_back(set);
            }
            std::sort(found.begin(), found.end());
            EXPECT_EQ(found, expected);
        }
    }
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesWithManyCandidates) {
    // A complete graph on 100 nodes without the edges {2i, 2i + 1} for i < 5: every maximal clique
    // contains exactly one node of each of these five pairs and all remaining 90 nodes.
    constexpr count n = 100, pairs = 5;
    Graph G(n);
    for (node u = 0; u < n; ++u) {
        for (node v = u + 1; v < n; ++v) {
            if (u >= 2 * pairs || v != (u ^ 1))
                G.addEdge(u, v);
        }
    }

    MaximalCliques cliques(G);
    cliques.run();

    std::set<std::vector<node>> found;
    for (auto clique : cliques.getCliques()) {
        EXPECT_EQ(clique.size(), n - pairs);
        std::sort(clique.begin(), clique.end());
        for (node u = 0; u < 2 * pairs; u += 2) {
            EXPECT_NE(std::binary_search(clique.begin(), clique.end(), u),
                      std::binary_search(clique.begin(), clique.end(), u + 1));
        }
        found.insert(std::move(clique));
    }
    EXPECT_EQ(found.size(), 1u << pairs);
    EXPECT_EQ(cliques.getCliques().size(), 1u << pairs);

    MaximalCliques maximum(G, true);
    maximum.run();
    ASSERT_EQ(maximum.getCliques().size(), 1u);
    EXPECT_EQ(maximum.getCliques().front().size(), n - pairs);
}

TEST_F(MaximalCliquesGTest, benchMaximalCliques) {
    std::string graphPath;

    std::cout << "[INPUT] graph file path (edge list tab 0, like SNAP) > " << std::endl;
    std::getline(std::cin, graphPath);

    EdgeListReader r('\t', 0, "#", false);
    Graph G = r.read(graphPath);
    G.removeSelfLoops();
    INFO(GraphTools::size(G));
    INFO("Starting MaximalCliques");
    Aux::Timer timer;
    count numCliques = 0;
    count maxSize = 0;
    MaximalCliques clique(G, [&](const std::vector<node> &clique) {
        ++numCliques;
        if (clique.size() > maxSize) {
            maxSize = clique.size();
        }
    });
    timer.start();
    clique.run();
    timer.stop();
    INFO("Found ", numCliques, " cliques");
    INFO("Maximum clique size found: ", maxSize);
    INFO("Needed ", timer.elapsedMilliseconds(), "ms for clique detection");

    {
        INFO("Starting again to just find the maximum");
        Aux::Timer timer;
        MaximalCliques clique(G, true);
        timer.start();
        clique.run();
        timer.stop();
        const auto &cliques = clique.getCliques();
        EXPECT_EQ(1u, cliques.size());
        EXPECT_EQ(cliques.front().size(), maxSize);
        INFO("Just finding the maximum clique needed ", timer.elapsedMilliseconds(), "ms");
    }
}

} // namespace NetworKit
