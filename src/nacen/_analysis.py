"""Network statistics and drawing routines for residue contact graphs."""

from __future__ import annotations

from math import nan
from typing import TYPE_CHECKING

import networkx as nx
import pandas as pd

if TYPE_CHECKING:
    from matplotlib.axes import Axes


def normalize(values: pd.Series) -> pd.Series:
    """Apply NACEN min-max scaling across the selected residues.

    Args:
        values: Raw values indexed by residue.

    Returns:
        Scaled values with the same index. Missing entries contribute zero to
        the extrema and remain NaN in the output. A constant range yields NaN.
    """
    filled = values.fillna(0.0)
    return (values - filled.min()) / (filled.max() - filled.min())


def analyze(graph: nx.Graph) -> dict[str, pd.DataFrame]:
    """Compute unweighted topology and store the eight NACEN node metrics.

    Args:
        graph: Residue graph in PDB order with a node_weight on each node.

    Returns:
        The NetP residue table and the two-column Edgelist table.
    """
    nodes = list(graph)
    metrics = pd.DataFrame(index=nodes)
    metrics["K"] = pd.Series(dict(graph.degree()), dtype=int)
    metrics["B"] = pd.Series(
        nx.betweenness_centrality(graph, normalized=False, weight=None), dtype=float
    )

    # In publication-era igraph an unreachable vertex contributes N steps.
    closeness = {}
    for node, distances in nx.all_pairs_shortest_path_length(graph):
        total = sum(distances.values()) + len(nodes) * (len(nodes) - len(distances))
        closeness[node] = 1 / total if total else nan
    metrics["C"] = pd.Series(closeness, dtype=float)
    metrics["Tr"] = pd.Series(nx.clustering(graph, weight=None), dtype=float).where(
        metrics["K"] >= 2
    )

    weights = pd.Series(nx.get_node_attributes(graph, "node_weight"), dtype=float)
    for raw, weighted in (("K", "Kw"), ("B", "Bw"), ("C", "Cw")):
        metrics[weighted] = normalize(metrics[raw]) * weights
    metrics["Tw"] = (1 - normalize(metrics["Tr"])) * weights
    nx.set_node_attributes(graph, metrics.to_dict(orient="index"))

    info = pd.DataFrame(
        [node.split(":") for node in nodes], columns=["chain", "Resid", "Res"], index=nodes
    )
    info.insert(0, "ID", nodes)
    netp = info.join(metrics).reset_index(drop=True)
    order = {node: i for i, node in enumerate(nodes)}
    edges = sorted(graph.edges, key=lambda pair: (order[pair[0]], order[pair[1]]))
    return {"NetP": netp, "Edgelist": pd.DataFrame(edges, columns=["V1", "V2"])}


def plot_graph(graph: nx.Graph, *, ax: Axes | None = None, seed: int = 0) -> Axes | None:
    """Draw the graph with a Fruchterman-Reingold layout and weighted nodes.

    Args:
        graph: Residue graph in PDB order with a node_weight on each node.
        ax: Matplotlib axes to draw on. New axes are created when omitted.
        seed: Random seed for initial layout coordinates.

    Returns:
        The drawing axes, or None for graphs with at least 1,000 nodes.
    """
    if len(graph) >= 1000:
        return None

    from matplotlib import pyplot as plt

    if ax is None:
        _, ax = plt.subplots()
    ax.set_axis_off()
    if not graph:
        return ax

    first = next(iter(graph))
    pos = nx.spring_layout(
        graph,
        pos={first: (0.0, 0.0)},
        fixed=[first],
        weight=None,
        seed=seed,
        method="force",
        iterations=500,
    )
    # Matplotlib expects an area. igraph scales the linear size by weight.
    weights = pd.Series([graph.nodes[node]["node_weight"] for node in graph], dtype=float)
    areas = 200 * weights.where(weights >= 0).pow(2)
    nx.draw_networkx_edges(graph, pos, ax=ax, edge_color="gray", width=0.6)
    nx.draw_networkx_nodes(
        graph, pos, ax=ax, node_size=areas, node_color="red", edgecolors="none"
    )
    nx.draw_networkx_labels(graph, pos, ax=ax, font_size=3)
    ax.set_aspect("equal")
    return ax
