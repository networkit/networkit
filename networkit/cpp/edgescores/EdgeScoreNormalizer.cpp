#include <limits>
#include <stdexcept>

#include <networkit/edgescores/EdgeScoreNormalizer.hpp>

namespace NetworKit {

template <typename A>
EdgeScoreNormalizer<A>::EdgeScoreNormalizer(const Graph &G, const std::vector<A> &score,
                                            bool invert, double lower, double upper)
    : EdgeScore<double>(G), input(&score), invert(invert), lower(lower), upper(upper) {}

template <typename A>
void EdgeScoreNormalizer<A>::run() {
    if (!G->hasEdgeIds()) {
        throw std::runtime_error("edges have not been indexed - call indexEdges first");
    }
    if (input->size() < G->upperEdgeIdBound()) {
        throw std::invalid_argument("EdgeScoreNormalizer: the score has fewer entries than the "
                                    "graph has edge ids");
    }

    A minValue = std::numeric_limits<A>::max();
    A maxValue = std::numeric_limits<A>::lowest();

    G->forEdges([&](node, node, edgeid eid) {
        if ((*input)[eid] < minValue) {
            minValue = (*input)[eid];
        }

        if ((*input)[eid] > maxValue) {
            maxValue = (*input)[eid];
        }
    });

    // A constant score maps to the bound of the range that the minimum maps to.
    double factor =
        (maxValue == minValue) ? 0. : (upper - lower) / static_cast<double>(maxValue - minValue);
    double offset = lower - minValue * factor;

    if (invert) {
        factor *= -1.0;
        offset = upper - minValue * factor;
    }

    scoreData.assign(G->upperEdgeIdBound(), std::numeric_limits<double>::quiet_NaN());

    G->parallelForEdges(
        [&](node, node, edgeid eid) { scoreData[eid] = factor * (*input)[eid] + offset; });

    hasRun = true;
}

template class EdgeScoreNormalizer<double>;
template class EdgeScoreNormalizer<count>;

} /* namespace NetworKit */
