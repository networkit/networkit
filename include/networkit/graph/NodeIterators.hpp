/*
 * NodeIterators.hpp
 *
 *  Created on: 16.09.2024
 */

#ifndef NETWORKIT_GRAPH_NODE_ITERATORS_HPP_
#define NETWORKIT_GRAPH_NODE_ITERATORS_HPP_

#include <cassert>
#include <iterator>
#include <ranges>

#include <networkit/Globals.hpp>
#include <networkit/graph/GraphConcepts.hpp>

namespace NetworKit {

/**
 * Class to iterate over the nodes of a graph.
 */
template <class GraphType, GraphNode NodeT, GraphEdgeWeight EdgeWeightT>
class NodeIteratorBase {

    const GraphType *G;
    NodeT u{NullNodeId<NodeT>};

public:
    // The value type of the nodes (i.e. nodes). Returned by
    // operator*().
    using value_type = NodeT;

    // Reference to the value_type, required by STL.
    using reference = value_type;

    // Pointer to the value_type, required by STL.
    using pointer = value_type *;

    // STL iterator category.
    using iterator_category = std::bidirectional_iterator_tag;

    // Signed integer type of the result of subtracting two pointers,
    // required by STL.
    using difference_type = ptrdiff_t;

    // Own type.
    using self = NodeIteratorBase;

    NodeIteratorBase(const GraphType *G, NodeT u) : G(G), u(u) {
        if (!G->hasNode(u) && u < G->upperNodeIdBound()) {
            ++(*this);
        }
    }

    /**
     * @brief WARNING: This constructor is required for Python and should not be used as the
     * iterator is not initialized.
     */
    NodeIteratorBase() : G(nullptr) {}

    ~NodeIteratorBase() = default;

    NodeIteratorBase &operator++() {
        assert(u < G->upperNodeIdBound());
        do {
            ++u;
        } while (!(G->hasNode(u) || u >= G->upperNodeIdBound()));
        return *this;
    }

    NodeIteratorBase operator++(int) {
        auto tmp = *this;
        ++(*this);
        return tmp;
    }

    NodeIteratorBase &operator--() {
        assert(u);
        do {
            --u;
        } while (!G->hasNode(u));
        return *this;
    }

    NodeIteratorBase operator--(int) {
        auto tmp = *this;
        --(*this);
        return tmp;
    }

    bool operator==(const NodeIteratorBase &rhs) const noexcept { return u == rhs.u; }

    NodeT operator*() const noexcept {
        assert(u < G->upperNodeIdBound());
        return u;
    }
};

/**
 * Wrapper class to iterate over a range of the nodes of a graph.
 */
template <class GraphType, GraphNode NodeT, GraphEdgeWeight EdgeWeightT>
class NodeRangeBase : public std::ranges::view_base {

    const GraphType *G;

public:
    NodeRangeBase(const GraphType &G) : G(&G) {}

    NodeRangeBase() : G(nullptr) {};

    ~NodeRangeBase() = default;

    NodeIteratorBase<GraphType, NodeT, EdgeWeightT> begin() const noexcept {
        assert(G != nullptr);
        return NodeIteratorBase<GraphType, NodeT, EdgeWeightT>(G, NodeT{0});
    }

    NodeIteratorBase<GraphType, NodeT, EdgeWeightT> end() const noexcept {
        assert(G);
        return NodeIteratorBase<GraphType, NodeT, EdgeWeightT>(G, G->upperNodeIdBound());
    }
};

} // namespace NetworKit

namespace std::ranges {
template <class GraphType, NetworKit::GraphNode NodeT, NetworKit::GraphEdgeWeight EdgeWeightT>
inline constexpr bool
    enable_borrowed_range<NetworKit::NodeRangeBase<GraphType, NodeT, EdgeWeightT>> = true;
} // namespace std::ranges

#endif // NETWORKIT_GRAPH_NODE_ITERATORS_HPP_
