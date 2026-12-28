
# API Breaking Changes

API-breaking changes are extracted and filtered by using [ABI-compliance checker](https://lvc.github.io/abi-compliance-checker/) together with [ABI-dumper](https://github.com/lvc/abi-dumper) for C++ core-library and the Cython-interface. Native Python-code functions are covered by diffs.

## Unreleased

### Function/Class removed

- Algebraic
  - `CSRGeneralMatrix::operator!=`, `DynamicMatrix::operator!=` and `Vector::operator!=`

- Aux
  - The header `TemplateUtils.hpp` with `AUX_REQUIRE`, `AUX_DUMMY_ARGUMENT`, `Aux::decay_t`, `Aux::boolToType`, `Aux::isSame` and `Aux::isBaseOrSame`. Use the standard type traits or concepts instead.
  - `AlignedAllocator::operator!=`

- Dynamics
  - `GraphEvent::operator!=`

- Graph
  - `operator!=` of the node, neighbor, edge and attribute iterators and of the `DHBGraph` neighbor iterators

- Viz
  - `Point::operator!=`

Remark: C++20 rewrites `a != b` as `!(a == b)`, so comparisons with `!=` still compile. Only explicit calls of `operator!=` break.

### Function/Class now deprecated

- Aux
  - `Aux::StringTools::starts_with` and `Aux::StringTools::ends_with`. Use `std::string_view::starts_with` and `std::string_view::ends_with` instead.

- Centrality (Python)
  - `SinkHandling.L2_NORM`. Use `SinkHandling.DISTRIBUTE_SINKS` instead.

### Behavior changes

- Algebraic
  - `DenseMatrix`, `DynamicMatrix`, `Vector`, `GraphBLAS::MxV`, `SparseAccumulator::scatter`, `AlgebraicTriangleCounting::score` and the `CSRGeneralMatrix` constructor from row vectors throw `std::invalid_argument` for mismatched dimensions or orientations and for out-of-range indices. Before, they checked these only with assertions, so release builds read or wrote out of bounds.
  - The constructors of `CSRGeneralMatrix`, `DenseMatrix` and `DynamicMatrix` from triplets throw `std::invalid_argument` for a triplet outside the matrix.
  - `MatrixTools::laplacianToGraph` throws `std::invalid_argument` for a matrix that is not a Laplacian, and `MatrixTools::isSymmetric` returns false for a matrix that is not square.
  - Python: `algebraic.laplacianEigenvector(G, i)` and `algebraic.adjacencyEigenvector(G, i)` return the `i`-th eigenpair, and raise `ValueError` for a negative `i`. Before, with `reverse=False` they returned the largest eigenpair for every `i`.
  - Python: `algebraic.PageRankMatrix` returns a matrix with a row and a column for each node id, as `G.upperNodeIdBound()`. The rows and columns of deleted nodes are zero.

- Centrality
  - `ApproxBetweenness` and `DynApproxBetweenness` throw `std::invalid_argument` unless `epsilon` and `universalConstant` are positive and `delta` lies in (0, 1). `EstimateBetweenness` throws for 0 samples, `ApproxCloseness` for 0 samples or a negative `epsilon`, and `ApproxElectricalCloseness` unless `epsilon` is positive and `kappa` lies in (0, 1). Before, `run()` looped forever or returned NaN scores.
  - `PageRank` throws `std::invalid_argument` if the damping factor is not in [0, 1) or the tolerance is not positive. Before, `run()` could loop forever.
  - `KPathCentrality` throws `std::invalid_argument` for an edge weight that is not positive.
  - `SpanningEdgeCentrality` throws `std::invalid_argument` for a directed graph or a graph whose node ids are not compact.
  - `DynKatzCentrality` throws `std::invalid_argument` if `k` is 0 or exceeds the number of nodes.
  - `GroupDegree` throws `std::runtime_error` if `k` exceeds the number of nodes. Before, on a graph with deleted nodes it accepted any `k` up to the upper bound of the node ids.
  - `TopCloseness` throws `std::runtime_error` if `k` is 0 or exceeds the number of nodes. If fewer than `k` nodes have outgoing edges, it fills the top-k list with the remaining nodes. Before, the missing entries were node 0 with score 0.
  - `TopCloseness::run()` returns on graphs with deleted nodes with `first_heu = true`. Before, it did not return.
  - `TopCloseness` scales the scores with the number of nodes minus 1. Before, it used the upper bound of the node ids minus 1, which gives lower positive scores on graphs with deleted nodes.
  - `TopCloseness` with `sec_heu = false` no longer returns a node with a lower closeness if a lower bound of its farness is equal to the k-th farness. This also removes such nodes from the list with `includeTrail = true`. In rare cases, that list now lacks a node with the k-th closeness because of rounding errors. The first node of `GroupCloseness` with `H = 0` can change, because it is the first node that `TopCloseness` returns.
  - `CoreDecomposition::getPartition` leaves deleted nodes unassigned. Before, each deleted node was in a singleton subset whose id could equal a core number.

- Coloring
  - Python: `SpectralColoring.run` raises `ValueError` for a graph with self-loops, and colors all nodes of a graph without edges with one color.

- Community
  - `Modularity::getQuality` uses the directed modularity of Leicht and Newman for directed graphs: the expected coverage of a community is the product of its out- and in-volume divided by the squared total edge weight. Before, it used the squared out-volume, so the values for directed graphs change. Undirected graphs are not affected.
  - `Coverage`, `Conductance`, `JaccardMeasure`, `NMIDistance`, `IntrapartitionDensity`, `NodeStructuralRandMeasure` and `AdjustedRandMeasure` throw `std::invalid_argument` for a partition that leaves a node of the graph unassigned. Before, they read or wrote out of bounds.
  - `Conductance::getQuality` accepts any two subset ids and throws `std::invalid_argument` unless the partition has exactly two non-empty subsets. Before, it worked only with the subset ids 0 and 1.
  - `NMIDistance::getDissimilarity` returns 0 for an empty graph. Before, it returned NaN.
  - `GraphClusteringTools::getImbalance` throws `std::runtime_error` for a partition without subsets. Before, it crashed.
  - `kCoreCommunityDetection` runs on all nodes with core number at least `k`. Before, it left out the nodes with a core number above the number of distinct core numbers, so it returned a partition of only a part of the k-core or raised `RuntimeError` for a `k` that has a core.

- Distance
  - `Dijkstra` is now an alias of the class template `GenericDijkstra`, so the forward declaration `class Dijkstra;` no longer compiles. To migrate, include `networkit/distance/Dijkstra.hpp` instead.
  - `Dijkstra::getNodesSortedByDistance()` contains the target as its last element if a target is set and reached. Before, it left out the target.
  - `STSP::setSource`, `STSP::setTarget` and `STSP::setTargets` throw `std::invalid_argument` for a node that is not in the graph. Before, they checked this only with assertions.
  - `Eccentricity::getValue` throws `std::invalid_argument` for a node that is not in the graph.

- Dynamics
  - `DGSStreamParser` and `DynamicDGSParser` skip blank lines, and throw `std::runtime_error` for a line that lacks a token or a weight value. Before, they read out of bounds.

- Embedding
  - `Node2Vec` throws `std::invalid_argument` if the walk length, the number of walks or the dimension is 0.

- Flow
  - `Dinic` throws `std::invalid_argument` (Python: `ValueError`) for invalid arguments instead of `std::runtime_error` (Python: `RuntimeError`). To migrate, catch `std::invalid_argument` or `ValueError` instead.
  - `Dinic::run()` throws `std::invalid_argument` if a capacity is infinite or NaN. Before, it accepted such capacities.
  - `Dinic` counts the capacity of each parallel edge. Before, it saw only one of the parallel edges between two nodes.
  - `SuccessiveShortestPathMinCostFlow::run()` ignores edges with capacity 0 when it looks for a negative-cost cycle. Before, it threw `std::runtime_error` for a negative-cost cycle that no flow can use.

- Generators
  - `ErdosRenyiGenerator` generates the same graph for a seed whatever the number of threads. The graphs that a seed generates differ from those of earlier versions.
  - Unweighted `RmatGenerator::generate()` throws `std::runtime_error` if the requested number of edges exceeds the number of distinct edges of the graph. Before, it looped forever.
  - `HyperbolicGenerator` and `DynamicHyperbolicGenerator` throw `std::runtime_error` if the requested average degree cannot be reached. Before, they looped forever.
  - `DynamicHyperbolicGenerator` finds the edges of all nodes. Before, release builds left the nodes with a radius above 1 out of the search, so their edges were missing.
  - `MocnikGenerator::generate()` throws `std::invalid_argument` (Python: `ValueError`) if there is no layer, if a layer has less than 2 nodes or a `k` that is not finite or not greater than 1, or if the numbers of layers, `k` values and relative weights differ. Before, debug builds aborted and release builds went on with these values.
  - `MocnikGeneratorBasic` throws `std::invalid_argument` if `dim` or `n` is 0 or `k` is at most 1.
  - `LFRGenerator::setDegreeSequence` throws `std::invalid_argument` for an empty sequence if the generator has no nodes. Before, it crashed.

- Graph
  - `Graph::removeNode` throws `std::invalid_argument` (Python: `ValueError`) for an out-of-range or deleted node, and `Graph::restoreNode` for an out-of-range or existing node. Before, release builds corrupted the node count. As a consequence, `GraphTools::subgraphFromNodes` without compaction throws for a node that is listed twice. `DHBGraph::removeNode` does not have this check.
  - `removeAllEdges()` resets the self-loop count, so a subsequent `removeSelfLoops()` leaves the edge count at zero.
  - `GraphTools::randomNodes` throws `std::invalid_argument` if more nodes are requested than the graph has. Before, it looped forever.
  - `GraphTools::getCompactedGraph` throws `std::invalid_argument` if `nodeIdMap` misses a node or maps a node outside [0, `nodeIdMap.size()`), and `GraphTools::invertContinuousNodeIds` if `nodeIdMap` does not have exactly one entry per node or maps a node outside [0, `numberOfNodes()`). Before, they checked this only with assertions.
  - `GraphBuilder::setInWeight` and `GraphBuilder::increaseInWeight` throw `std::invalid_argument` for a builder that is not weighted and directed. Before, they checked this only with assertions.
  - `Traversal::DijkstraFrom` throws `std::runtime_error` for a source that is not a node of the graph.

- GML I/O
  - `GMLGraphReader` now reads edge `weight` attributes and returns a weighted graph when they are present. Previously all weights were dropped. Reading a GML file throws `std::runtime_error` if an edge `weight` is not a finite number: `nan`, `inf`, a value that does not parse (such as `abc`), or a value out of range (such as `1e400`).
  - `GMLGraphWriter` now writes edge `weight` attributes for weighted graphs.

- I/O
  - `DotGraphWriter` is now an alias of the class template `GenericDotGraphWriter`, so the forward declaration `class DotGraphWriter;` no longer compiles. To migrate, include `networkit/io/DotGraphWriter.hpp` instead.
  - `GEXFWriter.write` preserves node IDs on graphs with deleted nodes. Previously it could write the wrong nodes or raise `IndexError`. An optional `mapping` assigns IDs to the initial nodes in iteration order, then to distinct new or restored nodes in event order.
  - `PartitionReader::read` throws `std::runtime_error` for a cluster id that is not a number, is negative but not `-1`, or does not fit into `index`, and for an empty line. Before, it read such a line as `std::atoi` parsed it. A line `-1` still leaves its node unassigned.
  - `LineFileReader::read` no longer appends an empty line after the last line break of a file, and returns an empty list for an empty file. Blank lines inside the file are kept.
  - `EdgeListReader` returns a weighted graph if any line has a weight, and gives weight 1 to the lines without one. Before, it looked only at the first edge line. It throws `std::runtime_error` for an edge line without a target, a node id below the first node, and a node id or node count that does not fit the node type, and `std::invalid_argument` for a negative first node.
  - `EdgeListPartitionReader` throws `std::runtime_error` for a malformed line and a node id below the first node. Before, it read out of bounds or looped forever.
  - Python: the default separator of `graphio.EdgeListPartitionReader` is a tab, as documented. Before, it was an apostrophe.
  - `NetworkitBinaryReader` throws `std::runtime_error` for truncated or inconsistent data, and for version 4 files in which deleted nodes have neighbors. Before, it read out of bounds or returned an incomplete graph. Graphs with edge ids that it reads have an `upperEdgeIdBound()` one past the largest edge id, as the written graph. Before, it was one less.
  - `SNAPGraphReader` throws `std::runtime_error` for a negative or out-of-range node id, `RBMatrixReader` for a malformed header, `DibapGraphReader` for a negative vertex count, and `METISGraphReader` for a header line with fewer than two numbers.
  - `MTXGraphReader` throws `std::runtime_error` for an edge line without two node ids, a node id 0 or above the matrix size, and an entry without a weight in a weighted file.
  - `ThrillGraphBinaryReader` reads an empty file as an empty graph, and throws `std::runtime_error` for a file that ends in the middle of a row. Before, both threw `std::ios_base::failure`.
  - Python: `graphio.readMat` returns a weighted graph with the stored weights if any of them differs from 1. Before, it dropped the weights. `MatWriter.write` uses the key given to the constructor when no key is passed. Before, it used `G`.
  - `readGraph`, `readGraphs` and `getReader` pass additional parameters such as `directed` to the readers for SNAP, LFR, KONECT and Thrill files. Before, they ignored them. A parameter that such a reader does not have raises `TypeError`. The other formats that are not edge lists still ignore additional parameters, now with a warning.
  - `readGraph` without a format reads a file that it guesses as SNAP with `Format.EdgeList` if it gets `separator`, also as the first positional parameter, or `firstNode`. Before, it ignored them and read a SNAP file. `Format.EdgeList` needs `separator`, and `firstNode` unless `continuous=False`; without them, `readGraph` raises `TypeError`.
  - `getReader` and `readGraph` accept the keyword `continuous=False` together with a positional `firstNode` for `Format.EdgeList`. Before, this raised `TypeError`.
  - `SNAPGraphWriter` numbers the nodes of a graph with deleted nodes consecutively from 0. Before, it wrote the node ids, which can exceed the number of nodes in the problem line.

- Link prediction
  - `ROCMetric` and `PrecisionRecallMetric` place thresholds only between predictions with different scores, so tied predictions count as a whole, and keep all points of the curve. The areas under the curves change: they no longer depend on node ids for tied scores, and the ROC area equals the Mann-Whitney statistic, as in `sklearn.metrics.roc_auc_score`.
  - `ROCMetric.getCurve` and `PrecisionRecallMetric.getCurve` use exact integer ranks. Floating-point rounding could skip a score threshold and change the area under the curve.
  - `AlgebraicDistanceIndex` keeps the loads of isolated nodes. Before, they became NaN, so every distance to an isolated node was 0.
  - `LinkPredictor::runOn` and `LinkPredictor::runAll` throw `std::logic_error` if no graph is set, and `std::invalid_argument` for a directed graph or a node pair with a node that is not in the graph. Before, the exception was thrown in a parallel region and terminated the program.

- Numerics
  - `DiagonalPreconditioner` throws `std::invalid_argument` for a matrix that is not square and for a right-hand side of the wrong dimension.
  - `GaussSeidelRelaxation::relax()` throws `std::invalid_argument` if the matrix is not square, or if the right-hand side or the initial guess is transposed or does not have the dimension of the matrix. Before, it read out of bounds.
  - `GaussSeidelRelaxation::relax()` throws `std::runtime_error` if a row has a zero diagonal entry and a nonzero off-diagonal entry, or if a row is zero and its entry of the right-hand side is not. Before, it divided by zero and returned `inf` or `NaN`, and with the default `maxIterations` it could run without end. A zero row whose entry of the right-hand side is zero keeps the value of the initial guess; before, that entry of the result was `NaN`.
  - `GaussSeidelRelaxation::relax()` compares the absolute residual with the tolerance if the right-hand side is zero. Before, the relative residual was `inf` or `NaN`, so the solver ran until `maxIterations` or until the iterate was exactly zero.
  - `ConjugateGradient::solve()` stops before a zero or non-finite divisor or an unrepresentable step can corrupt the solution. Check `SolverStatus::converged` before using the returned iterate. A zero right-hand side with zero residual now reports convergence.

- Profiling
  - `Stat` returns NaN as the interquartile mean of a sample that contains NaN. Before, the result depended on where sorting left the NaN values.
  - `Stat.run` raises `ValueError` for an empty sample. Before, it raised `IndexError`.

- Randomization
  - `Curveball` throws `std::invalid_argument` (Python: `ValueError`) for graphs with self-loops.
  - `DegreePreservingShuffle` keeps the deleted nodes of the input graph deleted in the result, and `getPermutation()` has an entry for each node id. Before, it had one entry per node and the result was wrong on graphs with deleted nodes.
  - `EdgeSwitching` and `EdgeSwitchingInPlace` switch the edges of all nodes on graphs with deleted nodes. Before, they never chose a node whose id was at least the number of nodes.

- SCD
  - `ApproximatePageRank` and the selective community detectors throw `std::invalid_argument` (Python: `ValueError`) for a seed that is not a node of the graph. Before, they had undefined behavior.
  - `SCDGroundTruthComparison` throws `std::invalid_argument` if the ground truth cover has fewer elements than the upper bound of the node ids, and `run()` for a found community whose seed is not below it.

- Simulation
  - `EpidemicSimulationSEIR::run()` throws `std::invalid_argument` for a start node that is not in the graph.
  - `EpidemicSimulationSEIR::run()` clears the statistics of an earlier run and, without a start node, picks a new random start node for each run. Before, a second run added to the statistics of the first and reused its start node.

- Stats
  - `stats.gini` returns 0.0 for empty or all-zero input, and raises `ValueError` for non-zero values that sum to zero. Before, both raised `ZeroDivisionError`.

- Viz
  - `MaxentStress` throws `std::invalid_argument` if the given coordinates have fewer points than the upper bound of the node ids, or a point has fewer than `dim` dimensions.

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
