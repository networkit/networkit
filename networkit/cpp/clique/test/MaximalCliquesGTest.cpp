#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/clique/MaximalCliques.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/EdgeListReader.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

class MaximalCliquesGTest : public testing::Test {};

namespace {

// The nodes first, ..., last - 1
std::vector<node> nodesBetween(node first, node last) {
    std::vector<node> nodes(last - first);
    std::iota(nodes.begin(), nodes.end(), first);
    return nodes;
}

void addClique(Graph &G, const std::vector<node> &nodes) {
    for (index i = 0; i < nodes.size(); ++i) {
        for (index j = i + 1; j < nodes.size(); ++j) {
            G.addEdge(nodes[i], nodes[j]);
        }
    }
}

// Adds all edges between the nodes of A and the nodes of B
void connectAll(Graph &G, const std::vector<node> &A, const std::vector<node> &B) {
    for (const node u : A) {
        for (const node v : B) {
            G.addEdge(u, v);
        }
    }
}

uint32_t toBitMask(const std::vector<node> &nodes) {
    uint32_t mask = 0;
    for (const node u : nodes) {
        mask |= uint32_t{1} << u;
    }
    return mask;
}

// All maximal cliques of a graph with fewer than 32 nodes, as sorted bit masks: a set of nodes is
// a maximal clique if it is a clique without common neighbors.
std::vector<uint32_t> bruteForceMaximalCliques(const Graph &G) {
    const count n = G.numberOfNodes();
    std::vector<uint32_t> neighbors(n, 0);
    G.forEdges([&](node u, node v) {
        neighbors[u] |= uint32_t{1} << v;
        neighbors[v] |= uint32_t{1} << u;
    });

    const uint32_t allNodes = (uint32_t{1} << n) - 1;
    std::vector<uint32_t> cliques;
    for (uint32_t set = 1; set <= allNodes; ++set) {
        bool isClique = true;
        uint32_t commonNeighbors = allNodes;
        for (node u = 0; u < n; ++u) {
            if (set & (uint32_t{1} << u)) {
                isClique &= (set & ~(neighbors[u] | (uint32_t{1} << u))) == 0;
                commonNeighbors &= neighbors[u];
            }
        }
        if (isClique && !commonNeighbors) {
            cliques.push_back(set);
        }
    }
    return cliques;
}

// Checks that MaximalCliques lists exactly the maximal cliques found by brute force and that, with
// maximumOnly, it returns one of the largest.
void expectSameAsBruteForce(const Graph &G) {
    const std::vector<uint32_t> expected = bruteForceMaximalCliques(G);

    MaximalCliques all(G);
    all.run();
    std::vector<uint32_t> found;
    for (const auto &clique : all.getCliques()) {
        found.push_back(toBitMask(clique));
    }
    std::ranges::sort(found);
    EXPECT_EQ(found, expected);

    MaximalCliques maximum(G, true);
    maximum.run();
    ASSERT_THAT(maximum.getCliques(), testing::SizeIs(1));
    const uint32_t largest = toBitMask(maximum.getCliques().front());
    EXPECT_THAT(expected, testing::Contains(largest));
    const auto popcount = [](uint32_t clique) -> int { return std::popcount(clique); };
    EXPECT_EQ(popcount(largest), popcount(std::ranges::max(expected, {}, popcount)));
}

// A graph in which MaximalCliques starts from node 0 with the candidates P = {1, ...,
// numCandidates}, connected by candidateEdges, and with X = {numCandidates + 1, ...}: one node per
// entry of excludedNeighbors, adjacent to node 0 and to the listed candidates (fewer than
// numCandidates). A clique of numCandidates further nodes is adjacent to all of P. Thus, every node
// of X has a smaller degree than node 0, and node 0 a smaller one than every node of P, so the
// degeneracy order is: X, node 0, P. Any order of the remaining nodes leaves this subproblem
// unchanged.
Graph subproblemGraph(count numCandidates, const std::vector<std::pair<node, node>> &candidateEdges,
                      const std::vector<std::vector<node>> &excludedNeighbors) {
    const std::vector<node> candidates = nodesBetween(1, numCandidates + 1);
    const node firstPadding = numCandidates + 1 + excludedNeighbors.size();
    const std::vector<node> padding = nodesBetween(firstPadding, firstPadding + numCandidates);

    Graph G(padding.back() + 1);
    connectAll(G, {0}, candidates);
    for (const auto &[u, v] : candidateEdges) {
        G.addEdge(u, v);
    }
    for (index i = 0; i < excludedNeighbors.size(); ++i) {
        const node x = numCandidates + 1 + i;
        G.addEdge(0, x);
        connectAll(G, {x}, excludedNeighbors[i]);
    }
    addClique(G, padding);
    connectAll(G, padding, candidates);
    return G;
}

} // namespace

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

TEST_F(MaximalCliquesGTest, testMaximalCliquesNodeOfXAdjacentToAllCandidates) {
    // In a complete graph every node but the first in the degeneracy order has an earlier neighbor
    // (in X) that is adjacent to all of its later neighbors (P).
    Graph complete(4);
    addClique(complete, nodesBetween(0, 4));
    expectSameAsBruteForce(complete);

    // P: the edge 1 - 2 and node 3 adjacent to 4, 5 and 6. X: node 7 adjacent to 1 and 2.
    // Node 3 is the pivot, so the search branches on 1, where node 7 is adjacent to the only
    // remaining candidate 2.
    expectSameAsBruteForce(subproblemGraph(6, {{1, 2}, {3, 4}, {3, 5}, {3, 6}}, {{1, 2}}));

    // P: the triangle 1, 2, 3 and node 4 adjacent to 5, 6 and 7. X is empty.
    // Node 4 is the pivot, so the search branches on the triangle: the first triangle node it
    // branches on is then moved to X, where it is adjacent to all candidates of the next branch.
    expectSameAsBruteForce(
        subproblemGraph(7, {{1, 2}, {1, 3}, {2, 3}, {4, 5}, {4, 6}, {4, 7}}, {}));
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesNodesOfXWithoutCandidateNeighbors) {
    // P: the edge 1 - 2 and node 3. X: nodes 4 and 6 have no neighbors in P and are dropped,
    // node 5 is adjacent to 1 and 2 and must be kept, else {0, 1, 2} would be reported.
    expectSameAsBruteForce(subproblemGraph(3, {{1, 2}}, {{}, {1, 2}, {}}));
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesMaximumOnlyPruning) {
    Graph G(19);
    // The complete tripartite graph on 0, ..., 8 has the largest core number, so it is processed
    // first: before the rest, a clique of size 3 is known.
    connectAll(G, {0, 1, 2}, {3, 4, 5, 6, 7, 8});
    connectAll(G, {3, 4, 5}, {6, 7, 8});
    // Each of the nodes 9, ..., 13, which are not adjacent to each other, is adjacent to the
    // triangle 14, 15, 16 and to the edge 17 - 18. They come first in the degeneracy order, so
    // each of them has the triangle as candidates. Branches into the edge can only find cliques of
    // size 3 and are pruned. The first branch into the triangle can find a clique of size 4, one
    // more than known, and must not be pruned. After it, the other branches into the triangle are
    // pruned as well.
    connectAll(G, nodesBetween(9, 14), nodesBetween(14, 19));
    addClique(G, {14, 15, 16});
    G.addEdge(17, 18);
    expectSameAsBruteForce(G);
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesWith64Candidates) {
    // The first node in the degeneracy order has the other 64 nodes as candidates, which fill all
    // 64 bits.
    constexpr count n = 65;
    Graph G(n);
    const std::vector<node> allNodes = nodesBetween(0, n);
    addClique(G, allNodes);

    for (const bool maximumOnly : {false, true}) {
        SCOPED_TRACE(testing::Message() << "maximumOnly = " << maximumOnly);
        MaximalCliques cliques(G, maximumOnly);
        cliques.run();
        EXPECT_THAT(cliques.getCliques(),
                    testing::ElementsAre(testing::UnorderedElementsAreArray(allNodes)));
    }
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesWithManyCandidates) {
    // A complete graph on 100 nodes without the edges {2i, 2i + 1} for i < 5: every maximal clique
    // contains exactly one node of each of these five pairs and all remaining 90 nodes.
    constexpr count n = 100, pairs = 5;
    Graph G(n);
    for (node u = 0; u < n; ++u) {
        for (node v = u + 1; v < n; ++v) {
            if (u >= 2 * pairs || v != (u ^ 1)) {
                G.addEdge(u, v);
            }
        }
    }

    MaximalCliques cliques(G);
    cliques.run();

    std::set<std::vector<node>> found;
    for (auto clique : cliques.getCliques()) {
        EXPECT_THAT(clique, testing::SizeIs(n - pairs));
        std::ranges::sort(clique);
        for (node u = 0; u < 2 * pairs; u += 2) {
            EXPECT_NE(std::ranges::binary_search(clique, u),
                      std::ranges::binary_search(clique, u + 1));
        }
        found.insert(std::move(clique));
    }
    EXPECT_THAT(found, testing::SizeIs(1u << pairs));
    EXPECT_THAT(cliques.getCliques(), testing::SizeIs(1u << pairs));

    MaximalCliques maximum(G, true);
    maximum.run();
    ASSERT_THAT(maximum.getCliques(), testing::ElementsAre(testing::SizeIs(n - pairs)));
}

TEST_F(MaximalCliquesGTest, testMaximalCliquesWithManyCandidatesMovedToX) {
    // Node 0 is adjacent to the clique C = {1, ..., 63} and the triangle T = {64, 65, 66}. The
    // clique D = {67, ..., 132} is adjacent to all of C and T, except for the edge 66 - 67.
    // Node 0 has the smallest degree, then node 66, so node 0 starts with the 66 candidates C and
    // T. The pivot is in C, so besides the pivot the search branches on 64, 65 and 66, the
    // neighbors of node 0 in this order, and moves each to X afterwards. On the bit sets for branch
    // 65, node 64 is in X, and its edge to the candidate 66 is stored at 66, which comes earlier in
    // the degeneracy order.
    const std::vector<node> C = nodesBetween(1, 64), T = nodesBetween(64, 67),
                            D = nodesBetween(67, 133);
    Graph G(133);
    connectAll(G, {0}, C);
    connectAll(G, {0}, T);
    addClique(G, C);
    addClique(G, T);
    addClique(G, D);
    connectAll(G, D, C);
    connectAll(G, D, {64, 65});
    connectAll(G, nodesBetween(68, 133), {66});

    const auto with = [](std::vector<node> nodes,
                         const std::vector<node> &more) -> std::vector<node> {
        nodes.insert(nodes.end(), more.begin(), more.end());
        std::ranges::sort(nodes);
        return nodes;
    };
    const std::vector<node> largest = with(C, D);

    MaximalCliques cliques(G);
    cliques.run();
    std::vector<std::vector<node>> found = cliques.getCliques();
    for (auto &clique : found) {
        std::ranges::sort(clique);
    }
    EXPECT_THAT(found,
                testing::UnorderedElementsAre(with({0}, C), with({0}, T), largest,
                                              with(D, {64, 65}), with(nodesBetween(68, 133), T)));

    MaximalCliques maximum(G, true);
    maximum.run();
    EXPECT_THAT(maximum.getCliques(),
                testing::ElementsAre(testing::UnorderedElementsAreArray(largest)));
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
