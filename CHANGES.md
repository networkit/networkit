
# API Breaking Changes

API-breaking changes are extracted and filtered by using [ABI-compliance checker](https://lvc.github.io/abi-compliance-checker/) together with [ABI-dumper](https://github.com/lvc/abi-dumper) for C++ core-library and the Cython-interface. Native Python-code functions are covered by diffs.

## Unreleased

### Behavior changes

- Flow
  - `Dinic` throws `std::invalid_argument` (Python: `ValueError`) for invalid arguments instead of `std::runtime_error` (Python: `RuntimeError`). To migrate, catch `std::invalid_argument` or `ValueError` instead.
  - `Dinic::run()` throws `std::invalid_argument` if a capacity is infinite or NaN. Before, it accepted such capacities.
  - `Dinic` counts the capacity of each parallel edge. Before, it saw only one of the parallel edges between two nodes.
  - `SuccessiveShortestPathMinCostFlow::run()` ignores edges with capacity 0 when it looks for a negative-cost cycle. Before, it threw `std::runtime_error` for a negative-cost cycle that no flow can use.

- GML I/O
  - `GMLGraphReader` now reads edge `weight` attributes and returns a weighted graph when they are present. Previously all weights were dropped. Reading a GML file throws `std::runtime_error` if an edge `weight` is not a finite number: `nan`, `inf`, a value that does not parse (such as `abc`), or a value out of range (such as `1e400`).
  - `GMLGraphWriter` now writes edge `weight` attributes for weighted graphs.

- Community
  - `GraphClusteringTools::communicationGraph` no longer calls `compact()` on the partition of the caller and the parameter is now `const Partition &`. Node `s` of the result is subset `s` of the partition, so `zeta[u]` is still the node of `u`. Subsets without a node of the graph are removed nodes of the communication graph. The node ids are consecutive only if the subset ids are. Call `zeta.compact()` before `communicationGraph` if you need consecutive node ids.
  - `GraphClusteringTools::communicationGraph`, `weightedDegreeWithCluster` and `equalClusterings` throw `std::invalid_argument` if the partition does not assign all live nodes of the graph. `communicationGraph` ignores edges with an unassigned endpoint.
  - `GraphClusteringTools::isOneClustering` and `isSingletonClustering` only look at live nodes of the graph and return `false` if the partition does not assign all of them.
  - The Python functions of `GraphClusteringTools` raise `TypeError` if a graph or partition argument is `None`. The optional graph `G` of `getImbalance` can still be `None`.

## Changes in NetworKit 11.0

### Function/Class removed

- Components
  - `ParallelConnectededComponents::runSequential()`

- Distance
  - `BidirectionalBFS::getHops()`

- Dynamics
  - `GraphEvent::compare()`
  - `GraphEvent::equal()`

- Graph
  - `GraphBuilder::toGraph()`
  - `Sampling` (including all functions)

- Sparsification
  - `SimmelianScore::matchNeighbors()`

### Changes in Python interface

- The following modules are removed: `csbrige`, `dynamic`, `GEXFIO`, `GraphMLIO`, `partitioning`, `sampling`, `stopwatch`, `viztasks`, `workflows`

- Removed functions and classes from C++ are also removed in the Python interface

- graphtools
  - `subgraphFromNodes()` does not anymore support named parameters `includeOutNeighbors` and `includeInNeighbors`. Use `subgraphAndNeighborsFromNodes` instead for the same functionality.

- helpers
  - `sorted()` is removed. Use the native Python `sorted()` function instead

## Changes in NetworKit 9.0

### Namespace members removed
  - NetworKit
    - `localNodeCategories` is removed. This variable did not have any functionality.


## Changes in NetworKit 8.0

### Function/Class removed

- Aux
  - `Parrallelism::enableNestedParallelism()` 

- Centrality
  - Remark: The implementation of `TopHarmonicCloseness` was reworked entirely. In the new version all formerly `protected` functions are removed. The `public` API has not changed.
  - `TopHarmonicCloseness::BFSbound()`
  - `TopHarmonicCloseness::BFScut()`
  - `TopHarmonicCloseness::computeReachableNodesDirected()`
  - `TopHarmonicCloseness::computeReachableNodesUndirected()`
  - `TopHarmonicCloseness::init()`
  - `Centrality::scores( bool moveOut )`

- Components
  - Remark: The recursive version of `StronglyConnectedComponents` is removed. To call the algorithm use `StronglyConnectedComponents::run()`.
  - `StronglyConnectedComponents::runIteratively()`
  - `StronglyConnectedComponents::runRecursively()`
  - `StronglyConnectedComponents::StronglyConnectedComponents( Graph const& G, bool iterativeAlgo )`

- In class `Graph` quite some functions are removed with release of 8.0. They are now mostly available via `GraphTools`:
  - `Graph::append()`
  - `Graph::copyNodes()`
  - `Graph::density()`
  - `Graph::edges()`
  - `Graph::maxDegree()`
  - `Graph::maxDegreeIn()`
  - `Graph::maxWeightedDegree()`
  - `Graph::maxWeightedDegreeIn()`
  - `Graph::merge()`
  - `Graph::neighbors()`
  - `Graph::nodes()`
  - `Graph::randomEdge()`
  - `Graph::randomEdges()`
  - `Graph::randomNeighbor()`
  - `Graph::randomNode()`
  - `Graph::removeEdgesFromIsolatedSet()`
  - `Graph::size()`
  - `Graph::subgraphFromNodes()`
  - `Graph::toString()`
  - `Graph::toUndirected()`
  - `Graph::toUnweighted()`
  - `Graph::transpose()`
  - `Graph::typ()`
  - `Graph::volume()`


### Function/Class declaration changed

- Distances
  - `SSSP::getDistances( bool moveOut )` to `SSSP::getDistances()`
  - `SSSP::getNodesSortedByDistance( bool moveOut )` to `SSSP::getNodesSortedByDistance()`


### Function/Class now deprecated

- Randomization
  - `GlobalTradeSequence.hpp` is now deprecated

### Changes in Python interface

- components
  - `StronglyConnectedComponents` no longer supports recursive solving strategy.
- engineering
  - `enableNestedParallelism()` is no longer available
- graph
  - The following functions are removed from the `graph`-module. Most of them are available now from the `graphtools`-module:
  `append()`, `copyNodes()`, `density()`, `edges()`, `inNeighbors`, `maxDegree()`, `maxDegreeIn()`, `maxWeightedDegree()`, `maxWeightedDegreeIn()`, `merge()`, `neighbors()`, `randomEdge()`, `randomEdges()`, `randomNeighbor()`, `randomNode()`, `removeEdgesFromIsolatedSet()`, `size()`, `subgraphFromNodes()`, `toString()`, `toUndirected()`, `toUnweighted()`, `transpose()`, `typ()`, `volume()`


## Changes in NetworKit 7.0

### Function/Class removed

- Centrality
  - `ApproximatePageRank::push()`


### Function/Class declaration changed

- Distance
  - `SSSP::getPredecessors()` now returns `const std::vector<node>&` instead of `std::vector<node>`


### Changes in Python interface

- `runIteratively()` and `runRecursively()` are removed from `StronglyConnectedComponents`. The default option is now to run in iterative mode. If the (now deprecated) recursive algorithm should be used, the constructor can be called accordingly.
