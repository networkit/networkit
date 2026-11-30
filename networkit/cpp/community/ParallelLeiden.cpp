#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <limits>
#include <omp.h>
#include <queue>
#include <stdexcept>
#include <thread>
#include <tlx/unused.hpp>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/coarsening/ParallelPartitionCoarsening.hpp>
#include <networkit/community/ParallelLeiden.hpp>

namespace NetworKit {
namespace {

Partition singletons(const Graph &graph) {
    Partition partition(graph.upperNodeIdBound());
    graph.forNodes([&](node u) { partition[u] = u; });
    partition.setUpperBound(graph.upperNodeIdBound());
    return partition;
}

double checkedTotalWeight(const Graph &graph) {
    if (!graph.isWeighted())
        return static_cast<double>(graph.numberOfEdges());
    double total = 0;
    graph.forEdges([&](node, node, edgeweight weight) {
        if (!std::isfinite(weight) || weight < 0)
            throw std::invalid_argument("Leiden requires finite nonnegative weights");
        total += weight;
    });
    if (!std::isfinite(total))
        throw std::invalid_argument("Leiden requires a finite total edge weight");
    return total;
}

template <typename T>
std::atomic_ref<T> atomicReference(T &value) {
    static_assert(alignof(T) >= std::atomic_ref<T>::required_alignment);
    return std::atomic_ref<T>(value);
}

// Keep references local to each operation so quiescent vector resizing remains valid.
template <typename T>
T atomicRead(T &value) {
    return atomicReference(value).load(std::memory_order_relaxed);
}

template <typename T>
void atomicWrite(T &value, T desired) {
    atomicReference(value).store(desired, std::memory_order_relaxed);
}

void atomicAdd(double &value, double increment) {
    atomicReference(value).fetch_add(increment, std::memory_order_relaxed);
}

} // namespace

ParallelLeiden::ParallelLeiden(const Graph &graph, int iterations, bool randomize, double gamma)
    : CommunityDetectionAlgorithm(graph, singletons(graph)), gamma(gamma),
      numberOfIterations(iterations), random(randomize) {
    if (!std::isfinite(gamma) || gamma < 0)
        throw std::invalid_argument("Leiden requires finite nonnegative gamma");
}

void ParallelLeiden::run() {
    if (VECTOR_OVERSIZE < 1) {
        throw std::invalid_argument("VECTOR_OVERSIZE cant be smaller than 1");
    }
    totalEdgeWeight = checkedTotalWeight(*G);
    weightsValidated = true;
    if (totalEdgeWeight == 0) {
        result = singletons(*G);
        hasRun = true;
        return;
    }
    auto totalTime = Aux::Timer();
    totalTime.start();
    do { // Leiden iteration
        INFO(numberOfIterations, "Leiden iteration(s) left");
        if (numberOfIterations > 0)
            --numberOfIterations;
        changed = false;
        const Graph *currentGraph = G;
        Graph coarse;
        Partition refined;
        calculateVolumes(*currentGraph);
        do {
            handler.assureRunning();
            parallelMove(*currentGraph);
            // If each community consists of exactly one node we're done, i.e. when |V(G)| = |P|
            if (currentGraph->numberOfNodes() == result.numberOfSubsets()) {
                break;
            }
            handler.assureRunning();
            refined = parallelRefine(*currentGraph);
            // Aggregation must contract; otherwise retain the locally moved partition.
            if (refined.numberOfSubsets() == currentGraph->numberOfNodes())
                break;
            handler.assureRunning();
            ParallelPartitionCoarsening ppc(*currentGraph, refined); // Aggregate graph
            ppc.run();
            auto temp = std::move(ppc.getCoarseGraph());
            auto map = std::move(ppc.getFineToCoarseNodeMapping());
            // Maintain Partition, add every coarse Node to the community its fine Nodes were in
            //  unlike in louvain, 2 coarse Nodes can belong to the same community
            Partition p(temp.upperNodeIdBound());
            p.setUpperBound(result.upperBound());
            currentGraph->forNodes([&](node u) { p[map[u]] = result[u]; });

            mappings.emplace_back(std::move(map));
            result = std::move(p);
            std::swap(temp, coarse);
            currentGraph = &coarse;
            calculateVolumes(*currentGraph);
        } while (true);
        flattenPartition();
        INFO("Leiden iteration done, took ", totalTime.elapsedTag(), "so far");
    } while (changed && numberOfIterations > 0);
    hasRun = true;
}

void ParallelLeiden::calculateVolumes(const Graph &graph) {
    auto timer = Aux::Timer();
    timer.start();
    // Check input weights only on the original graph. Aggregation preserves their total.
    if (!weightsValidated) {
        totalEdgeWeight = checkedTotalWeight(*G);
        weightsValidated = true;
    }
    const bool directed = graph.isDirected();
    communityVolumes.assign(result.upperBound() + VECTOR_OVERSIZE, 0);
    communityInVolumes.assign(directed ? communityVolumes.size() : 0, 0);
    nodeVolumes.assign(graph.upperNodeIdBound(), 0);
    nodeInVolumes.assign(directed ? graph.upperNodeIdBound() : 0, 0);
    if (totalEdgeWeight == 0)
        return;
    graph.parallelForNodes([&](node u) {
        double volume = 0;
        graph.forNeighborsOf(u, [&](node v, edgeweight weight) {
            const double mass = normalizedWeight(weight);
            volume += mass;
            if (!directed && u == v)
                volume += mass; // Undirected loops contribute twice to the degree.
        });
        nodeVolumes[u] = volume;
        atomicAdd(communityVolumes[result[u]], volume);
        if (directed) {
            double inVolume = 0;
            graph.forInNeighborsOf(
                u, [&](node, edgeweight weight) { inVolume += normalizedWeight(weight); });
            nodeInVolumes[u] = inVolume;
            atomicAdd(communityInVolumes[result[u]], inVolume);
        }
    });
    TRACE("Calculating Volumes took " + timer.elapsedTag());
}

void ParallelLeiden::flattenPartition() {
    auto timer = Aux::Timer();
    timer.start();
    if (mappings.empty()) {
        result.compact(true);
        return;
    }
    Partition flattenedPartition(G->upperNodeIdBound());
    flattenedPartition.setUpperBound(result.upperBound());
    std::vector<node> lower = std::move(mappings.back());
    for (size_t i = mappings.size() - 1; i > 0; --i) {
        auto &upper = mappings[i - 1];
        for (auto &idx : upper) {
            if (idx != none)
                idx = lower[idx];
        }
        lower = std::move(upper);
    }
    G->parallelForNodes([&](node u) { flattenedPartition[u] = result[lower[u]]; });
    flattenedPartition.compact(true);
    result = std::move(flattenedPartition);
    mappings.clear();
    TRACE("Flattening partition took " + timer.elapsedTag());
}

void ParallelLeiden::parallelMove(const Graph &graph) {
    DEBUG("Local Moving : ", graph.numberOfNodes(), " Nodes ");
    if (totalEdgeWeight == 0)
        return;
    const bool directed = graph.isDirected();
    std::vector<count> moved(omp_get_max_threads(), 0);
    std::vector<count> totalNodesPerThread(omp_get_max_threads(), 0);
    std::atomic_int singleton(0);
    //^^^ Debug stuff

    // Only insert nodes to the queue when they're not already in it.
    std::vector<std::atomic_bool> inQueue(graph.upperNodeIdBound());
    std::queue<std::vector<node>> queue;
    std::mutex qlock;                      // queue lock
    std::condition_variable workAvailable; // waiting/notifying for new Nodes

    std::atomic_bool resize(false);
    std::atomic_int waitingForResize(0);
    std::atomic_int waitingForNodes(0);

    std::vector<int> order;
    int tshare;
    int tcount;
    std::atomic_size_t vectorSize(communityVolumes.size());
    std::atomic_int upperBound(result.upperBound());
#pragma omp parallel
    {
#pragma omp single
        {
            tcount = omp_get_num_threads();
            order.resize(tcount);
            for (int i = 0; i < tcount; i++) {
                order[i] = i;
            }
            if (random)
                std::shuffle(order.begin(), order.end(), Aux::Random::getURNG());
            tshare = 1 + graph.upperNodeIdBound() / tcount;
        }
        auto &mt = Aux::Random::getURNG();
        std::vector<node> currentNodes;
        currentNodes.reserve(tshare);
        std::vector<node> newNodes;
        newNodes.reserve(WORKING_SIZE);
        // cutWeight[Community] returns cut of Node to Community
        std::vector<double> cutWeights(vectorSize.load());
        std::vector<index> pointers;
        int start = tshare * order[omp_get_thread_num()];
        int end = (1 + order[omp_get_thread_num()]) * tshare;

        for (int i = start; i < end; i++) {
            if (graph.hasNode(i)) {
                currentNodes.push_back(i);
                inQueue[i].store(true);
            }
        }
        if (random)
            std::shuffle(currentNodes.begin(), currentNodes.end(), mt);
#pragma omp barrier
        do {
            handler.assureRunning();
            for (node u : currentNodes) {
                // If a vector resize is needed, yield until done (This will probably never happen)
                // The causing thread will do so once waitingForResize == tcount (Amount of threads)
                if (resize) {
                    waitingForResize++;
                    while (resize) {
                        std::this_thread::yield();
                    }
                    waitingForResize--;
                }
                cutWeights.resize(vectorSize.load());
                assert(inQueue[u]);
                index currentCommunity = atomicRead(result[u]);
                long double maxDelta = std::numeric_limits<long double>::lowest();
                index bestCommunity = none;
                const double degree = nodeVolumes[u];
                const double inDegree = directed ? nodeInVolumes[u] : 0;
                for (auto z : pointers) {
                    // Reset the clearlist : Set all cutweights to 0 and clear the pointer vector
                    cutWeights[z] = 0;
                }
                pointers.clear();

                auto addCut = [&](node neighbor, edgeweight ew) {
                    if (u == neighbor || ew == 0)
                        return;
                    index neighborCommunity = atomicRead(result[neighbor]);
                    if (cutWeights[neighborCommunity] == 0) {
                        pointers.push_back(neighborCommunity);
                    }
                    cutWeights[neighborCommunity] += normalizedWeight(ew);
                };
                graph.forNeighborsOf(u, addCut);
                if (directed)
                    graph.forInNeighborsOf(u, addCut);

                // Determine Modularity delta for all neighbor communities
                for (auto community : pointers) {
                    // "Moving" a node to its current community is pointless
                    if (community != currentCommunity) {
                        const long double delta = modularityDelta(
                            cutWeights[community], degree, inDegree,
                            atomicRead(communityVolumes[community]),
                            directed ? atomicRead(communityInVolumes[community]) : 0);
                        if (delta > maxDelta) {
                            maxDelta = delta;
                            bestCommunity = community;
                        }
                    }
                }
                const long double modThreshold = modularityThreshold(
                    cutWeights[currentCommunity], degree, inDegree,
                    atomicRead(communityVolumes[currentCommunity]),
                    directed ? atomicRead(communityInVolumes[currentCommunity]) : 0);

                if (0 > modThreshold || maxDelta > modThreshold) {
                    moved[omp_get_thread_num()]++;
                    if (0 > maxDelta) { // move node to empty community
                        singleton++;
                        bestCommunity = upperBound++;
                        if (bestCommunity >= vectorSize.load()) {
                            // Wait until all other threads yielded, then increase vector size
                            // Chances are this will never happen. Ever. Seriously...
                            bool expected = false;
                            if (resize.compare_exchange_strong(expected, true)) {
                                while (waitingForResize < tcount - 1) {
                                    std::this_thread::yield();
                                }
                                // Include all singleton IDs reserved before the other threads
                                // yielded, even when VECTOR_OVERSIZE is smaller than tcount.
                                const size_t newSize = std::max<size_t>(
                                    vectorSize.load() + VECTOR_OVERSIZE, upperBound.load());
                                communityVolumes.resize(newSize);
                                if (directed)
                                    communityInVolumes.resize(newSize);
                                cutWeights.resize(newSize);
                                vectorSize.store(newSize);
                                expected = true;
                                resize.compare_exchange_strong(expected, false);
                            } else {
                                waitingForResize++;
                                while (resize) {
                                    std::this_thread::yield();
                                }
                                cutWeights.resize(vectorSize.load());
                                waitingForResize--;
                            }
                        }
                    }
                    atomicWrite(result[u], bestCommunity);
                    atomicAdd(communityVolumes[bestCommunity], degree);
                    atomicAdd(communityVolumes[currentCommunity], -degree);
                    if (directed) {
                        atomicAdd(communityInVolumes[bestCommunity], inDegree);
                        atomicAdd(communityInVolumes[currentCommunity], -inDegree);
                    }
                    bool expected = true;
                    inQueue[u].compare_exchange_strong(expected, false);
                    assert(expected);
                    auto invalidate = [&](node neighbor) {
                        // Only add the node to the queue if it's not already
                        // in it, and it's not the Node we're currently moving
                        if (atomicRead(result[neighbor]) != bestCommunity && neighbor != u) {
                            expected = false;
                            if (inQueue[neighbor].compare_exchange_strong(expected, true)) {
                                newNodes.push_back(neighbor);
                                // push new nodes to the queue in WORKING_SIZE steps
                                if (newNodes.size() == WORKING_SIZE) {
                                    qlock.lock();
                                    queue.emplace(std::move(newNodes));
                                    qlock.unlock();
                                    // Notify threads that new is available
                                    workAvailable.notify_all();
                                    newNodes.clear();
                                    newNodes.reserve(WORKING_SIZE);
                                }
                                assert(!expected);
                            }
                        }
                    };
                    graph.forNeighborsOf(u, invalidate);
                    if (directed)
                        graph.forInNeighborsOf(u, invalidate);
                } else {
                    // A later neighbor move must be able to reactivate an unchanged node too.
                    inQueue[u].store(false);
                }
            }

            // queue check/wait
            // 3 cases : newnodes not empty -> continue, newnodes empty & queue not empty ->  pop
            // queue, both empty -> increment waiting, if waiting < #threads wait, else done notify
            // all
            totalNodesPerThread[omp_get_thread_num()] += currentNodes.size();
            if (!newNodes.empty()) {
                std::swap(currentNodes, newNodes);
                newNodes.clear();
                continue;
            }

            std::unique_lock<std::mutex> uniqueLock(qlock);
            if (!queue.empty()) {
                std::swap(currentNodes, queue.front());
                queue.pop();
            } else { // queue empty && newNodes empty
                waitingForNodes++;
                if (waitingForNodes < tcount) { // Not all nodes are done yet, wait for new work
                    waitingForResize++;
                    while (queue.empty() && waitingForNodes < tcount) {
                        workAvailable.wait(uniqueLock);
                    }
                    if (waitingForNodes < tcount) {
                        // Notified and not all done means there's new work
                        std::swap(currentNodes, queue.front());
                        queue.pop();
                        waitingForNodes--;
                        waitingForResize--;
                        continue;
                    }
                }
                uniqueLock.unlock(); // Notified and all done, stop.
                workAvailable.notify_all();
                break;
            }
        } while (true);
        TRACE("Thread ", omp_get_thread_num(), " worked ",
              totalNodesPerThread[omp_get_thread_num()], "Nodes and moved ",
              moved[omp_get_thread_num()]);
    }
    result.setUpperBound(upperBound);
    changed = changed || std::any_of(moved.begin(), moved.end(), [](count n) { return n != 0; });
    assert(queue.empty());
    assert(waitingForNodes == tcount);
    if (Aux::Log::isLogLevelEnabled(Aux::Log::LogLevel::DEBUG)) {
        count totalMoved = std::accumulate(moved.begin(), moved.end(), (count)0);
        count totalWorked =
            std::accumulate(totalNodesPerThread.begin(), totalNodesPerThread.end(), (count)0);
        tlx::unused(totalMoved); // get around unused variable
        tlx::unused(totalWorked);
        DEBUG("Total worked: ", totalWorked, " Total moved: ", totalMoved,
              " moved to singleton community: ", singleton);
    }
}

Partition ParallelLeiden::parallelRefine(const Graph &graph) {
    Partition refined = singletons(graph);
    if (totalEdgeWeight == 0)
        return refined;
    const bool directed = graph.isDirected();
    DEBUG("Starting refinement with ", result.numberOfSubsets(), " partitions");
    std::vector<std::atomic_bool> singleton(refined.upperBound());
    std::vector<double> cutCtoSminusC(refined.upperBound());
    std::vector<double> refinedVolumes = nodeVolumes;
    std::vector<double> refinedInVolumes = nodeInVolumes;
    std::vector<std::mutex> locks(refined.upperBound());
    std::vector<node> nodes(graph.upperNodeIdBound(), none);
#pragma omp parallel
    {
        std::vector<index> neighComms;
        // Keep a clearlist of neighboring refined communities.
        std::vector<double> cutWeights(refined.upperBound());
        std::vector<node> criticalNodes;
        auto &mt = Aux::Random::getURNG();
#pragma omp for
        for (omp_index u = 0; u < static_cast<omp_index>(graph.upperNodeIdBound()); u++) {
            if (graph.hasNode(u)) {
                nodes[u] = u;
                singleton[u].store(true);
                auto addBoundary = [&](node neighbor, edgeweight weight) {
                    if (u != neighbor && result[neighbor] == result[u])
                        cutCtoSminusC[u] += normalizedWeight(weight);
                };
                graph.forNeighborsOf(u, addBoundary);
                if (directed)
                    graph.forInNeighborsOf(u, addBoundary);
            }
        }
        if (random) {
            const size_t share = nodes.size() / omp_get_num_threads();
            const size_t start = omp_get_thread_num() * share;
            const size_t end =
                omp_get_thread_num() == omp_get_num_threads() - 1 ? nodes.size() : start + share;
            std::shuffle(nodes.begin() + start, nodes.begin() + end, mt);
#pragma omp barrier
        }
        handler.assureRunning();
#pragma omp for schedule(dynamic, WORKING_SIZE)
        for (omp_index i = 0; i < static_cast<omp_index>(nodes.size()); i++) {
            const node u = nodes[i];
            if (u == none || !singleton[u].load())
                continue;
            const index S = result[u]; // The parent partition remains fixed during refinement.
            const double degree = nodeVolumes[u];
            const double inDegree = directed ? nodeInVolumes[u] : 0;
            const double parentVolume = communityVolumes[S];
            const double parentInVolume = directed ? communityInVolumes[S] : 0;
            if (modularityThreshold(atomicRead(cutCtoSminusC[u]), degree, inDegree, parentVolume,
                                    parentInVolume)
                < 0) // R-set condition
                continue;
            for (auto C : neighComms) {
                if (C != none)
                    cutWeights[C] = 0;
            }
            neighComms.clear();
            criticalNodes.clear();
            auto addCut = [&](node neighbor, edgeweight weight) {
                if (neighbor == u || result[neighbor] != S || weight == 0)
                    return;
                const index C = atomicRead(refined[neighbor]);
                if (C == neighbor)
                    criticalNodes.push_back(neighbor);
                if (cutWeights[C] == 0)
                    neighComms.push_back(C);
                cutWeights[C] += normalizedWeight(weight);
            };
            graph.forNeighborsOf(u, addCut);
            if (directed)
                graph.forInNeighborsOf(u, addCut);

            // Only singleton host nodes can change their refined community. Transfer
            // their incident cuts if they moved after this node scanned its neighbors.
            auto updateCut = [&] {
                for (node &neighbor : criticalNodes) {
                    if (neighbor == none)
                        continue;
                    const index C = atomicRead(refined[neighbor]);
                    if (C != neighbor) {
                        if (cutWeights[C] == 0)
                            neighComms.push_back(C);
                        cutWeights[C] += cutWeights[neighbor];
                        cutWeights[neighbor] = 0;
                        neighbor = none;
                    }
                }
            };
            auto wellConnected = [&](index C, double volume, double inVolume) {
                return modularityThreshold(atomicRead(cutCtoSminusC[C]), volume, inVolume,
                                           parentVolume, parentInVolume)
                       >= 0;
            };
            while (true) {
                updateCut();
                index bestC = none;
                long double bestDelta = std::numeric_limits<long double>::lowest();
                for (index C : neighComms) {
                    if (C == none || C == u || cutWeights[C] == 0 || atomicRead(refined[C]) != C)
                        continue;
                    const double volume = atomicRead(refinedVolumes[C]);
                    const double inVolume = directed ? atomicRead(refinedInVolumes[C]) : 0;
                    const long double delta =
                        modularityDelta(cutWeights[C], degree, inDegree, volume, inVolume);
                    if (delta >= 0 && (delta > bestDelta || (delta == bestDelta && C < bestC))
                        && wellConnected(C, volume, inVolume)) { // T-set condition
                        bestDelta = delta;
                        bestC = C;
                    }
                }
                if (bestC == none)
                    break;
                lockLowerFirst(u, bestC, locks);
                if (!singleton[u].load() || atomicRead(refined[u]) != u) {
                    locks[bestC].unlock();
                    locks[u].unlock();
                    break;
                }
                if (atomicRead(refined[bestC]) != bestC) {
                    locks[bestC].unlock();
                    locks[u].unlock();
                    continue;
                }
                updateCut();
                // Other singletons may have joined the target while we waited. Recheck
                // its current volume, boundary, and gain while both communities are locked.
                const double targetVolume = atomicRead(refinedVolumes[bestC]);
                const double targetInVolume = directed ? atomicRead(refinedInVolumes[bestC]) : 0;
                if (modularityDelta(cutWeights[bestC], degree, inDegree, targetVolume,
                                    targetInVolume)
                        < 0
                    || !wellConnected(bestC, targetVolume, targetInVolume)) {
                    locks[bestC].unlock();
                    locks[u].unlock();
                    // This target is no longer admissible for the current singleton.
                    for (auto &C : neighComms) {
                        if (C == bestC) {
                            cutWeights[C] = 0;
                            C = none;
                        }
                    }
                    continue;
                }
                singleton[bestC].store(false);
                singleton[u].store(false);
                atomicWrite(refined[u], bestC);
                atomicAdd(refinedVolumes[bestC], degree);
                if (directed) {
                    atomicAdd(refinedInVolumes[bestC], inDegree);
                }
                // Both old boundaries included the connection being made internal.
                const double boundary =
                    std::max(0.0, atomicRead(cutCtoSminusC[bestC]) - cutWeights[bestC])
                    + std::max(0.0, atomicRead(cutCtoSminusC[u]) - cutWeights[bestC]);
                atomicWrite(cutCtoSminusC[bestC], boundary);
                locks[bestC].unlock();
                locks[u].unlock();
                break;
            }
        }
    }
    DEBUG("Ending refinement with ", refined.numberOfSubsets(), " partitions");
    return refined;
}

} // namespace NetworKit
