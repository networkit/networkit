#ifndef NETWORKIT_CENTRALITY_VOTE_RANK_HPP_
#define NETWORKIT_CENTRALITY_VOTE_RANK_HPP_

#include <algorithm>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/auxiliary/SignalHandling.hpp>
#include <networkit/centrality/Centrality.hpp>

namespace NetworKit {

/**
 * @ingroup centrality
 * Identifies a set of influential spreaders with the VoteRank algorithm from "Identifying a set of
 * influential spreaders in complex networks" by J. Zhang et al. (2016). Nodes vote for their
 * neighbors and the node with the most votes is elected in each round. The elected node stops
 * voting and its neighbors lose 1 / (average degree) of their voting ability, which keeps the
 * spreaders apart.
 *
 * In directed graphs a node receives the votes of its out-neighbors, an elected node weakens them,
 * and the average degree is the average out-degree. Edge weights are ignored. A node does not vote
 * for itself: self-loops are ignored, also in the average degree. The running time is in
 * O(n + min(k, d) m log n) for k spreaders and average degree d.
 *
 * The score of a spreader is the number of votes it received when it was elected, the score of
 * any other node is 0. Scores do not increase from one round to the next and ties go to the
 * smaller node id, so ranking() starts with the spreaders in order of election.
 */
template <class GraphT>
class VoteRank final : public GenericCentrality<GraphT> {
    using NodeT = typename GraphT::NodeT;

public:
    /**
     * Constructs the VoteRank class for the Graph @a G.
     *
     * @param[in] G Graph to be processed.
     * @param[in] k Maximum number of spreaders. The algorithm stops earlier if no node gets votes.
     * By default it continues until then.
     */
    explicit VoteRank(const GraphT &G, count k = none) : GenericCentrality<GraphT>(G), k(k) {}

    /**
     * Elects the spreaders of the graph passed in the constructor.
     *
     * @throws std::overflow_error if the votes of a node do not fit into a count. Votes are
     * counted exactly as integers, so this needs a graph with billions of edges.
     */
    void run() override;

    /**
     * Returns the elected spreaders, in order of election.
     *
     * @return The spreaders, the most influential one first.
     */
    const std::vector<NodeT> &spreaders() const {
        this->assureFinished();
        return spreaderData;
    }

private:
    count k;
    std::vector<NodeT> spreaderData;
};

template <class GraphT>
void VoteRank<GraphT>::run() {
    Aux::SignalHandler handler;
    const GraphT &graph = this->G;
    const count nodeBound = graph.upperNodeIdBound();

    this->scoreData.assign(nodeBound, 0.);
    spreaderData.clear();
    // A node does not vote for itself.
    const count numberOfVotingEdges = graph.numberOfEdges() - graph.numberOfSelfLoops();
    if (numberOfVotingEdges == 0) {
        this->hasRun = true;
        return;
    }

    // Votes are counted in units of 1 / fullAbility. The ability loss, 1 / (average degree), is
    // then the number of nodes, so all values are integers and rounding errors cannot add up.
    const count fullAbility = (graph.isDirected() ? 1 : 2) * numberOfVotingEdges;
    const count abilityLoss = graph.numberOfNodes();

    struct Candidate {
        count votes;
        NodeT node;
    };
    const auto isLowerRanked = [](const Candidate &first, const Candidate &second) -> bool {
        if (first.votes != second.votes) {
            return first.votes < second.votes;
        }
        return first.node > second.node;
    };

    std::vector<count> votingAbility(nodeBound, fullAbility), votes(nodeBound, 0);
    std::vector<Candidate> candidates;
    candidates.reserve(graph.numberOfNodes());
    graph.forNodes([&](NodeT u) -> void {
        count voters = 0;
        graph.forNeighborsOf(u, [&](NodeT voter) -> void {
            if (voter != u) {
                ++voters;
            }
        });
        if (voters > std::numeric_limits<count>::max() / fullAbility) {
            throw std::overflow_error("VoteRank: the votes of a node do not fit into a count");
        }
        votes[u] = voters * fullAbility;
        candidates.push_back({votes[u], u});
    });
    std::priority_queue<Candidate, std::vector<Candidate>, decltype(isLowerRanked)> queue(
        isLowerRanked, std::move(candidates));

    const auto reduceAbility = [&](NodeT voter, count loss) -> void {
        votingAbility[voter] -= loss;
        graph.forInNeighborsOf(voter, [&](NodeT u) -> void {
            if (u != voter) {
                votes[u] -= loss;
            }
        });
    };

    while (spreaderData.size() < k && !queue.empty()) {
        handler.assureRunning();

        const auto [queuedVotes, winner] = queue.top();
        queue.pop();
        // Votes only decrease, so a candidate with up-to-date votes at the top has the most votes.
        if (queuedVotes != votes[winner]) {
            queue.push({votes[winner], winner});
            continue;
        }
        if (queuedVotes == 0) {
            break;
        }

        spreaderData.push_back(winner);
        this->scoreData[winner] =
            static_cast<double>(queuedVotes) / static_cast<double>(fullAbility);
        reduceAbility(winner, votingAbility[winner]);
        graph.forNeighborsOf(winner, [&](NodeT voter) -> void {
            if (votingAbility[voter] > 0) {
                reduceAbility(voter, std::min(votingAbility[voter], abilityLoss));
            }
        });
    }

    this->hasRun = true;
}

} /* namespace NetworKit */

#endif // NETWORKIT_CENTRALITY_VOTE_RANK_HPP_
