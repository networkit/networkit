#include <networkit/matching/BMatching.hpp>

#include <stdexcept>

namespace NetworKit {

BMatching::BMatching(const Graph &G, const std::vector<count> &b)
    : G(&G), b(b), matches(G.upperNodeIdBound()) {
    if (b.size() < G.upperNodeIdBound()) {
        throw std::invalid_argument(
            "The b vector must have at least G.upperNodeIdBound() entries.");
    }
}

void BMatching::assureInitialized() const {
    if (G == nullptr) {
        throw std::logic_error("BMatching is not initialized.");
    }
}

void BMatching::checkNode(node u) const {
    assureInitialized();
    if (!G->hasNode(u)) {
        throw std::invalid_argument("BMatching: node is not in the graph.");
    }
}

bool BMatching::isProper() const {
    assureInitialized();
    // check if entries are symmetric and every pair exists as an edge
    for (node v : G->nodeRange()) {
        for (node w : matches[v]) {
            if (matches[w].find(v) == matches[w].end()) {
                DEBUG("node ", v, " is not symmetrically matched");
                return false;
            }
            if ((v != w) && !G->hasEdge(v, w)) {
                DEBUG("matched pair (", v, ",", w, ") is not an edge");
                return false;
            }
        }
    }
    return true;
}

void BMatching::match(node u, node v) {
    checkNode(u);
    checkNode(v);
    if (!matches[u].contains(v) && matches[u].size() >= b[u]) {
        throw std::invalid_argument("BMatching::match: b-value of node exceeded.");
    }
    if (!matches[v].contains(u) && matches[v].size() >= b[v]) {
        throw std::invalid_argument("BMatching::match: b-value of node exceeded.");
    }
    matches[u].insert(v);
    matches[v].insert(u);
}

void BMatching::unmatch(node u, node v) {
    checkNode(u);
    checkNode(v);
    matches[u].erase(v);
    matches[v].erase(u);
}

bool BMatching::isUnmatched(node u) const {
    checkNode(u);
    return matches[u].empty();
}

bool BMatching::areMatched(node u, node v) const {
    checkNode(u);
    checkNode(v);
    return matches[u].find(v) != matches[u].end();
}

count BMatching::size() const {
    assureInitialized();
    double size = G->parallelSumForNodes([&](node v) { return !isUnmatched(v); });
    return static_cast<count>(size / 2);
}

edgeweight BMatching::weight() const {
    assureInitialized();
    return G->parallelSumForNodes([&](node v) {
        edgeweight weight_per_node = 0.0;
        for (node u : matches[v]) {
            if (v < u) {
                weight_per_node += G->weight(v, u);
            }
        }
        return weight_per_node;
    });
}

const std::vector<std::unordered_set<node>> &BMatching::getMatches() const {
    return matches;
}

const std::vector<count> &BMatching::getB() const {
    return b;
}

void BMatching::reset() {
    for (auto &nodeMatches : matches) {
        nodeMatches.clear();
    }
}

} // namespace NetworKit
