"""
This module handles compatibility between NetworKit and NetworkX
"""
from __future__ import annotations

from typing import Union, Mapping

# local imports
from . import graph
from warnings import warn
from .support import MissingDependencyError

# non standard library modules / external
import numpy as np

try:
    import networkx as nx
except ImportError:
    have_nx = False
else:
    have_nx = True

########  CONVERSION ########


def _inferType(attr: object) -> Union[int, float, str, None]:
    """
    Infer the type of an attribute.
    Integer types are mapped to int,
    Floating point types are mapped to float,
    str is mapped to str,
    any other type is mapped to None.
    """
    if np.issubdtype(type(attr), np.integer):
        return int
    if np.issubdtype(type(attr), np.floating):
        return float
    if type(attr) == str:
        return str
    return None


def nx2nk(
    nxG: Union[nx.Graph, nx.DiGraph],
    weightAttr: Union[str, None] = None,
    data: bool = False,
    typeMap: Union[Mapping[str, type], None] = None,
) -> graph.Graph:
    """
    nx2nk(nxG, weightAttr=None, data=False, typeMap=None)

    Convert a networkx.Graph to a networkit.Graph.
    weightAttr names the edge attribute to use as the edge weight; it
    must exist on every edge (a missing attribute raises KeyError).
    If data is true, try to convert networkx.Graph data to networkit.Graph attributes.
    Note that there are limitations to this conversion: networkit only supports int, float, and str attribute types.
    Other types will be converted into their string representation.
    Attribute keys are always converted to strings.
    Optionally, a dictionary that maps attribute names to specific types can be supplied.
    Parallel edges of a networkx multigraph stay parallel edges,
    each with its own weight and attributes.

    Parameters
    ----------
    nxG : networkx.Graph
            The input networkx graph.
    weightAttr : str, optional
            The edge attribute which should be treated as the edge weight. Default: None
    data : bool, optional
            If true, convert networkx.Graph data into networkit.Graph attributes. Default: False
    typeMap : dict, optional
            Specifies the data type an attribute has. Missing attributes are inferred as described above. Default: None
    """

    if not have_nx:
        raise MissingDependencyError("networkx")
    # map networkx node ids to consecutive numerical node ids
    idmap = dict((id, u) for (id, u) in zip(nxG.nodes(), range(nxG.number_of_nodes())))
    z = nxG.number_of_nodes()

    nkG = graph.Graph(
        z,
        weighted=weightAttr is not None,
        directed=nxG.is_directed(),
        edgesIndexed=data,
    )
    # in a multigraph, nxG[u_][v_] holds all parallel edges,
    # so read the weight from each edge's own data
    edges = list(nxG.edges(data=True))  # one snapshot for both edge loops
    edgeIds = []
    for u_, v_, edgeData in edges:
        u, v = idmap[u_], idmap[v_]
        if weightAttr is not None:
            if weightAttr not in edgeData:
                raise KeyError(
                    f"nx2nk: edge attribute {weightAttr!r} (weightAttr) is missing "
                    f"on edge ({u_}, {v_}); weightAttr must exist on every edge"
                )
            nkG.addEdge(u, v, edgeData[weightAttr])
        else:
            nkG.addEdge(u, v)
        if data:
            edgeIds.append(nkG.upperEdgeIdBound() - 1)  # id of the edge just added

    assert nkG.numberOfNodes() == nxG.number_of_nodes()
    assert nkG.numberOfEdges() == nxG.number_of_edges()

    # convert data
    if data:
        # node attributes
        for node, attributes in nxG.nodes(data=True):
            # when we see a new attr, create/attach to graph. otherwise add to existing (get by name). if type is not compatible, raise exception. type is inferred from the first occurence.
            for key, value in attributes.items():
                valueType = (
                    typeMap.get(key, _inferType(value))
                    if typeMap
                    else _inferType(value)
                )
                try:
                    attribute = nkG.getNodeAttribute(str(key), valueType or str)
                except RuntimeError:  # attribute does not exist or is of different type
                    try:
                        attribute = nkG.attachNodeAttribute(str(key), valueType or str)
                        if valueType is None:
                            warn(
                                f"Info: the node attribute {key} has been converted to its string representation."
                            )
                    except (
                        RuntimeError
                    ):  # attribute exists (with different type because of previous logic)
                        raise RuntimeError(
                            f"Node attribute {key} has multiple data types which is not supported in networkit."
                        )

                if valueType is int:
                    attribute[idmap[node]] = int(value)
                elif valueType is float:
                    attribute[idmap[node]] = float(value)
                else:
                    attribute[idmap[node]] = str(value)

        # edge attributes; each edge uses the id it got from addEdge,
        # so parallel edges of a multigraph do not overwrite each other
        for eid, (_, _, attributes) in zip(edgeIds, edges):
            # when we see a new attr, create/attach to graph. otherwise add to existing (get by name). if type is not compatible, raise exception. type is inferred from the first occurence.
            for key, value in attributes.items():
                if key == weightAttr:
                    continue
                valueType = (
                    typeMap.get(key, _inferType(value))
                    if typeMap
                    else _inferType(value)
                )
                try:
                    attribute = nkG.getEdgeAttribute(str(key), valueType or str)
                except RuntimeError:  # attribute does not exist or is of different type
                    try:
                        attribute = nkG.attachEdgeAttribute(str(key), valueType or str)
                        if valueType is None:
                            warn(
                                f"Info: the edge attribute {key} has been converted to its string representation."
                            )
                    except (
                        RuntimeError
                    ):  # attribute exists (with different type because of previous logic)
                        raise RuntimeError(
                            f"Edge attribute {key} has multiple data types which is not supported in networkit."
                        )

                if valueType is int:
                    attribute[eid] = int(value)
                elif valueType is float:
                    attribute[eid] = float(value)
                else:
                    attribute[eid] = str(value)

    return nkG


def nk2nx(nkG):
	""" 
	nk2nx(nkG)

	Convert a networKit.Graph to a networkx.Graph.

	Parameters
	----------
	nkG : networkit.Graph
		The input NetworKit graph.
	"""

	if not have_nx:
		raise MissingDependencyError("networkx")

	if nkG.isDirected():
		nxG = nx.DiGraph()
	else:
		nxG = nx.Graph()
	nxG.add_nodes_from(nkG.iterNodes())
	if nkG.isWeighted():
		for u, v, w in nkG.iterEdgesWeights():
			nxG.add_edge(u, v, weight=w)
	else:
		nxG.add_edges_from(nkG.iterEdges())

	assert (nkG.numberOfNodes() == nxG.number_of_nodes())
	assert (nkG.numberOfEdges() == nxG.number_of_edges())
	return nxG
