/*
 * Curveball.hpp
 *
 *  Created on: 26.05.2018
 *      Author:  Hung Tran <htran@ae.cs.uni-frankfurt.de>, Manuel Penschuck <networkit@manuel.jetzt>
 */

#ifndef NETWORKIT_RANDOMIZATION_CURVEBALL_HPP_
#define NETWORKIT_RANDOMIZATION_CURVEBALL_HPP_

#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

// pImpl
namespace CurveballDetails {
class CurveballIM;
}

class Curveball final : public Algorithm {
public:
    /**
     * @param G The undirected, unweighted graph to randomize.
     * @throws std::invalid_argument if @a G has no nodes or contains self-loops.
     */
    explicit Curveball(const Graph &G);

    ~Curveball() override;

    void run() final {
        throw std::runtime_error("run() is not supported by this algorithm; use run(trades)");
    };

    /**
     * Apply the given sequence of trades sequentially.
     * @throws std::invalid_argument if @a trades is empty.
     */
    void run(const std::vector<std::pair<node, node>> &trades);

    Graph getGraph(bool parallel = false);

    count getNumberOfAffectedEdges() const;

private:
    std::unique_ptr<CurveballDetails::CurveballIM> impl;
};

} // namespace NetworKit

#endif // NETWORKIT_RANDOMIZATION_CURVEBALL_HPP_
