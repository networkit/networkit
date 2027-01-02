
# API Breaking Changes

API-breaking changes are extracted and filtered by using [ABI-compliance checker](https://lvc.github.io/abi-compliance-checker/) together with [ABI-dumper](https://github.com/lvc/abi-dumper) for C++ core-library and the Cython-interface. Native Python-code functions are covered by diffs.

## Unreleased

### Behavior changes

- Centrality
  - `TopCloseness::run()` returns on graphs with deleted nodes with `first_heu = true`. Before, it did not return.
  - `TopCloseness` scales the scores with the number of nodes minus 1. Before, it used the upper bound of the node ids minus 1, which gives lower positive scores on graphs with deleted nodes.
  - `TopCloseness` with `sec_heu = false` no longer returns a node with a lower closeness if a lower bound of its farness is equal to the k-th farness. This also removes such nodes from the list with `includeTrail = true`. In rare cases, that list now lacks a node with the k-th closeness because of rounding errors. The first node of `GroupCloseness` with `H = 0` can change, because it is the first node that `TopCloseness` returns.
  - `KadabraBetweenness` no longer doubles the scores of undirected graphs, so they are about half of what they were. They now equal `(n - 2) / n` times the normalized scores of `Betweenness`, within the error bound. To migrate, multiply the scores by 2 if you need the old scale.
  - `KadabraBetweenness` samples shortest paths uniformly and no longer counts the samples of its calibration phase in the scores. Before, the errors could exceed the guaranteed bound.

- Flow
  - `Dinic` throws `std::invalid_argument` (Python: `ValueError`) for invalid arguments instead of `std::runtime_error` (Python: `RuntimeError`). To migrate, catch `std::invalid_argument` or `ValueError` instead.
  - `Dinic::run()` throws `std::invalid_argument` if a capacity is infinite or NaN. Before, it accepted such capacities.
  - `Dinic` counts the capacity of each parallel edge. Before, it saw only one of the parallel edges between two nodes.
  - `SuccessiveShortestPathMinCostFlow::run()` ignores edges with capacity 0 when it looks for a negative-cost cycle. Before, it threw `std::runtime_error` for a negative-cost cycle that no flow can use.

- Community
  - `kCoreCommunityDetection` runs on all nodes with core number at least `k`. Before, it left out the nodes with a core number above the number of distinct core numbers, so it returned a partition of only a part of the k-core or raised `RuntimeError` for a `k` that has a core.

- Distance
  - `Dijkstra` is now an alias of the class template `GenericDijkstra`, so the forward declaration `class Dijkstra;` no longer compiles. To migrate, include `networkit/distance/Dijkstra.hpp` instead.
  - `Dijkstra::getNodesSortedByDistance()` contains the target as its last element if a target is set and reached. Before, it left out the target.

- Graph
  - `removeAllEdges()` resets the self-loop count, so a subsequent `removeSelfLoops()` leaves the edge count at zero.

- GML I/O
  - `GMLGraphReader` now reads edge `weight` attributes and returns a weighted graph when they are present. Previously all weights were dropped. Reading a GML file throws `std::runtime_error` if an edge `weight` is not a finite number: `nan`, `inf`, a value that does not parse (such as `abc`), or a value out of range (such as `1e400`).
  - `GMLGraphWriter` now writes edge `weight` attributes for weighted graphs.

- I/O
  - `GEXFWriter.write` preserves node IDs on graphs with deleted nodes. Previously it could write the wrong nodes or raise `IndexError`. An optional `mapping` assigns IDs to the initial nodes in iteration order, then to distinct new or restored nodes in event order.
  - `PartitionReader::read` throws `std::runtime_error` for a cluster id that is not a number, is negative but not `-1`, or does not fit into `index`, and for an empty line. Before, it read such a line as `std::atoi` parsed it. A line `-1` still leaves its node unassigned.
  - `LineFileReader::read` no longer appends an empty line after the last line break of a file, and returns an empty list for an empty file. Blank lines inside the file are kept.
  - `readGraph`, `readGraphs` and `getReader` pass additional parameters such as `directed` to the readers for SNAP, LFR, KONECT and Thrill files. Before, they ignored them. A parameter that such a reader does not have raises `TypeError`. The other formats that are not edge lists still ignore additional parameters, now with a warning.
  - `readGraph` without a format reads a file that it guesses as SNAP with `Format.EdgeList` if it gets `separator`, also as the first positional parameter, or `firstNode`. Before, it ignored them and read a SNAP file. `Format.EdgeList` needs `separator`, and `firstNode` unless `continuous=False`; without them, `readGraph` raises `TypeError`.
  - `getReader` and `readGraph` accept the keyword `continuous=False` together with a positional `firstNode` for `Format.EdgeList`. Before, this raised `TypeError`.
  - `SNAPGraphWriter` numbers the nodes of a graph with deleted nodes consecutively from 0. Before, it wrote the node ids, which can exceed the number of nodes in the problem line.

- Profiling
  - `Stat` returns NaN as the interquartile mean of a sample that contains NaN. Before, the result depended on where sorting left the NaN values.

- Distance
  - `EffectiveDiameter` now throws `std::invalid_argument` (`ValueError` in Python) if `ratio` is not in (0, 1]. Previously such a ratio was accepted.
  - `EffectiveDiameter` now counts all nodes of a graph with deleted nodes. Previously it ignored the nodes whose ids are not below the number of nodes, so the result for such graphs changes.

- Link prediction
  - `ROCMetric.getCurve` and `PrecisionRecallMetric.getCurve` use exact integer ranks. Floating-point rounding could skip a score threshold and change the area under the curve.
  - `AlgebraicDistanceIndex` keeps the loads of isolated nodes. Before, they became NaN, so every distance to an isolated node was 0.

- Generators
  - `MocnikGenerator::generate()` throws `std::invalid_argument` (Python: `ValueError`) if there is no layer, if a layer has less than 2 nodes or a `k` that is not finite or not greater than 1, or if the numbers of layers, `k` values and relative weights differ. Before, debug builds aborted and release builds went on with these values.

- Numerics
  - `GaussSeidelRelaxation::relax()` throws `std::invalid_argument` if the matrix is not square, or if the right-hand side or the initial guess is transposed or does not have the dimension of the matrix. Before, it read out of bounds.
  - `GaussSeidelRelaxation::relax()` throws `std::runtime_error` if a row has a zero diagonal entry and a nonzero off-diagonal entry, or if a row is zero and its entry of the right-hand side is not. Before, it divided by zero and returned `inf` or `NaN`, and with the default `maxIterations` it could run without end. A zero row whose entry of the right-hand side is zero keeps the value of the initial guess; before, that entry of the result was `NaN`.
  - `GaussSeidelRelaxation::relax()` compares the absolute residual with the tolerance if the right-hand side is zero. Before, the relative residual was `inf` or `NaN`, so the solver ran until `maxIterations` or until the iterate was exactly zero.
  - `ConjugateGradient::solve()` stops before a zero or non-finite divisor or an unrepresentable step can corrupt the solution. Check `SolverStatus::converged` before using the returned iterate. A zero right-hand side with zero residual now reports convergence.

- Randomization
  - `Curveball` throws `std::invalid_argument` (Python: `ValueError`) for graphs with self-loops.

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
