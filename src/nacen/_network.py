"""Construct NACEN residue graphs from DSSP annotations and the original potentials."""

from functools import lru_cache
from importlib.resources import files
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from Bio.PDB.kdtrees import KDTree
from Bio.PDB.Structure import Structure

from ._analysis import analyze, normalize, plot_graph
from ._structure import canonical_resname, residues_from_structure


@lru_cache(maxsize=None)
def _table(name):
    with files("nacen").joinpath("data", f"{name}.csv").open("rb") as stream:
        return pd.read_csv(stream, index_col=0)


def _node_weights(rows, weight_type, weight_file):
    if weight_type == "none":
        return np.ones(len(rows))
    if weight_type == "others":
        values = pd.read_csv(weight_file, sep="\t").iloc[:, 0]
        if len(values) != len(rows):
            raise ValueError("The weight file must contain one row per retained residue.")
        return pd.to_numeric(values, errors="coerce").to_numpy()

    indices = {
        "SAS": "CHOC760101",
        "Mass": "FASG760101",
        "Hydrophobicity": "SWER830101",
        "Polarity": "CHAM820101",
    }
    if weight_type not in indices:
        raise ValueError(f"Unknown weight type: {weight_type!r}")
    residues = pd.Series([canonical_resname(row["resid"]) for row in rows], dtype="object")
    values = residues.map(_table("aaindex")[indices[weight_type]])
    if weight_type == "SAS":
        area = pd.Series([row["ACC"] for row in rows], dtype=float)
        return 1 - normalize(area / values)
    return normalize(values)


def _energy(left, right):
    environments = {"H": "A", "E": "B"}
    first = environments.get(left["SS"], "C")
    second = environments.get(right["SS"], "C")
    if first > second:
        left, right = right, left
        first, second = second, first
    table = _table(first + second)
    if left["resid"] not in table.index or right["resid"] not in table.columns:
        return np.nan
    return table.at[left["resid"], right["resid"]]


def _contact_energy(rows, radius):
    columns = ["row", "col", "CE", "ResidueFrom", "ResidueTo", "Distance"]
    records = []
    if len(rows) > 1 and radius > 0:
        xyz = np.array([[row["x"], row["y"], row["z"]] for row in rows], dtype="d")
        for pair in KDTree(xyz).neighbor_search(radius):
            if pair.radius < radius:
                i, j = sorted((pair.index1, pair.index2))
                left, right = rows[i], rows[j]
                records.append(
                    (i + 1, j + 1, _energy(left, right), left["id"], right["id"], pair.radius)
                )
    result = pd.DataFrame.from_records(records, columns=columns)
    return result.sort_values(["col", "row"], ignore_index=True)


class NACEN:
    """A node-weighted amino acid contact energy network for one PDB model.

    Attributes:
        graph: Undirected residue graph, with the C-alpha and DSSP data on its nodes.
        contact_energy: ContactEnergy rows for all residue pairs inside the cutoff.
    """

    def __init__(
        self,
        pdb: Structure,
        *,
        residue_dis: float = 7.0,
        energy_threshold: float = 0.0,
        weight_type: str = "SAS",
        weight_file: str | Path | None = None,
        mkdssp: str = "mkdssp",
    ):
        """Annotate the first model and construct its contact and backbone edges.

        Args:
            pdb: A Biopython structure, for example the result of parsePDB().
            residue_dis: Exclusive C-alpha distance cutoff in angstroms.
            energy_threshold: Exclusive contact energy cutoff.
            weight_type: SAS, Mass, Hydrophobicity, Polarity, none, or others.
            weight_file: Tab-separated file with a header for the others mode.
            mkdssp: DSSP executable name or path.
        """
        rows = residues_from_structure(pdb, mkdssp)
        self.graph = nx.Graph()
        self.contact_energy = _contact_energy(rows, residue_dis)
        weights = _node_weights(rows, weight_type, weight_file)
        previous_by_chain = {}
        for row, weight in zip(rows, weights, strict=True):
            node, chain = row["id"], row["chain"]
            self.graph.add_node(node, **row, node_weight=float(weight))
            if chain in previous_by_chain:
                self.graph.add_edge(previous_by_chain[chain], node, backbone=True, contact=False)
            previous_by_chain[chain] = node

        selected = self.contact_energy[self.contact_energy["CE"] < energy_threshold]
        for pair in selected.itertuples(index=False):
            left, right = pair.ResidueFrom, pair.ResidueTo
            backbone = self.graph.has_edge(left, right)
            self.graph.add_edge(left, right, backbone=backbone, contact=True)

    def analysis(self):
        """Write eight metrics to the graph and return the NetP and Edgelist tables."""
        return analyze(self.graph)

    def plot(self, *, ax=None, seed=0):
        """Draw the Fruchterman-Reingold layout using residue weights for node size.

        Args:
            ax: Optional Matplotlib axes.
            seed: Random seed for layout initialization.

        Returns:
            The plot axes for graphs with fewer than 1,000 nodes, otherwise None.
        """
        return plot_graph(self.graph, ax=ax, seed=seed)
