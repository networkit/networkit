#ifndef NETWORKIT_COMMUNITY_PARALLEL_LEIDEN_HPP_
#define NETWORKIT_COMMUNITY_PARALLEL_LEIDEN_HPP_

#include <algorithm>
#include <mutex>
#include <networkit/Globals.hpp>
#include <networkit/auxiliary/Parallel.hpp>
#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/community/CommunityDetectionAlgorithm.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/structures/Partition.hpp>

namespace NetworKit {

class ParallelLeiden final : public CommunityDetectionAlgorithm {
public:
    /**
     * Parallel Leiden algorithm for community detection.
     *
     * Directed and undirected inputs use parallel moving, refinement, and aggregation.
     * Edge weights and gamma must be finite and nonnegative, and the total edge weight
     * must be finite.
     *
     * @param graph A networkit graph
     * @param iterations Number of Leiden Iterations to be run
     * @param randomize Randomize node order?
     * @param gamma Resolution parameter
     */
    explicit ParallelLeiden(const Graph &graph, int iterations = 3, bool randomize = true,
                            double gamma = 1);

    void run() override;

    int VECTOR_OVERSIZE = 10000;

private:
    friend class CommunityGTest;

    inline double normalizedWeight(edgeweight weight) const {
        // Divide first: an inverse can overflow for tiny positive totals, while 2*m
        // can overflow for large finite totals. Directed strengths use m, undirected 2*m.
        return (weight / totalEdgeWeight) * (G->isDirected() ? 1.0 : 0.5);
    }

    inline long double modularityDelta(double cut, double degree, double inDegree, double volume,
                                       double inVolume) const {
        const long double penalty = G->isDirected()
                                        ? static_cast<long double>(degree) * inVolume
                                              + static_cast<long double>(inDegree) * volume
                                        : static_cast<long double>(degree) * volume;
        return static_cast<long double>(cut) - static_cast<long double>(gamma) * penalty;
    }

    inline long double modularityThreshold(double cut, double degree, double inDegree,
                                           double volume, double inVolume) const {
        return modularityDelta(cut, degree, inDegree, std::max(0.0, volume - degree),
                               std::max(0.0, inVolume - inDegree));
    }

    static inline void lockLowerFirst(index a, index b, std::vector<std::mutex> &locks) {
        if (a < b) {
            locks[a].lock();
            locks[b].lock();
        } else {
            locks[b].lock();
            locks[a].lock();
        }
    }

    void flattenPartition();

    void calculateVolumes(const Graph &graph);

    void parallelMove(const Graph &graph);

    Partition parallelRefine(const Graph &graph);

    double totalEdgeWeight = 0;

    bool weightsValidated = false;

    std::vector<double> communityVolumes;

    std::vector<double> communityInVolumes;

    std::vector<double> nodeVolumes;

    std::vector<double> nodeInVolumes;

    std::vector<std::vector<node>> mappings;

    static constexpr int WORKING_SIZE = 1000;

    double gamma; // Resolution parameter

    bool changed = false;

    int numberOfIterations;

    Aux::SignalHandler handler;

    bool random;
};

} // namespace NetworKit

#endif // NETWORKIT_COMMUNITY_PARALLEL_LEIDEN_HPP_
