/*
 * IndependentSetFinder.hpp
 *
 *  Created on: 27.02.2013
 *      Author: Christian Staudt
 */

#ifndef NETWORKIT_INDEPENDENTSET_INDEPENDENT_SET_FINDER_HPP_
#define NETWORKIT_INDEPENDENTSET_INDEPENDENT_SET_FINDER_HPP_

#include <networkit/graph/Graph.hpp>

namespace NetworKit {

/**
 * @ingroup independentset
 *
 * Abstract base class for independent set algorithms.
 */
class IndependentSetFinder {

public:
    /** Default destructor */
    virtual ~IndependentSetFinder() = default;

    /**
     * Returns a boolean vector of length G.upperNodeIdBound() where vec[v] is @c true iff v is
     * in the independent set.
     * @param[in]  G  The graph.
     * @return A boolean vector of length G.upperNodeIdBound().
     */
    virtual std::vector<bool> run(const Graph &G) = 0;

    /**
     * Checks whether a set is independent.
     * @param set The set which is supposed to be independent.
     * @param The graph.
     * @return @c true iff @a set is independent.
     */
    bool isIndependentSet(const std::vector<bool> &set, const Graph &G) const;
};

} /* namespace NetworKit */
#endif // NETWORKIT_INDEPENDENTSET_INDEPENDENT_SET_FINDER_HPP_
