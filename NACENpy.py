"""Build and analyze node-weighted amino acid contact energy networks."""

from __future__ import annotations

import string
import subprocess
from functools import lru_cache
from importlib.resources import files
from io import StringIO
from math import nan
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

import networkx as nx
import numpy as np
import pandas as pd
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.DSSP import make_dssp_dict
from Bio.PDB.kdtrees import KDTree
from Bio.PDB.Structure import Structure
from Bio.PDB.StructureBuilder import StructureBuilder

if TYPE_CHECKING:
    from matplotlib.axes import Axes

__all__ = ["NACEN", "parsePDB"]


# Bio3D's aa.table defines both the protein selection and the AAindex aliases.
_ALIASES = {
    "ABA": "UNK", "ASH": "ASP", "CIR": "ARG", "CME": "CYS", "CMT": "CYS",
    "CSD": "CYS", "CSO": "CYS", "CSW": "CYS", "CSX": "CYS", "CYM": "CYS",
    "CYX": "CYS", "DDE": "HIS", "GLH": "GLU", "HID": "HIS", "HIE": "HIS",
    "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "IAS": "ASP",
    "KCX": "LYS", "LYN": "LYS", "MHO": "MET", "MLY": "LYS", "MSE": "MET",
    "OCS": "CYS", "PFF": "PHE", "PTR": "TYR", "SEP": "SER", "TPO": "THR",
}
_PROTEIN_RESIDUES = set(protein_letters_3to1) | _ALIASES.keys()


def canonical_resname(resname):
    """Return the Bio3D residue name used for AAindex weights."""
    return _ALIASES.get(resname, resname)


class _PDBBuilder(StructureBuilder):
    """Preserve PDB fields that Biopython rounds, infers, or omits."""

    def __init__(self, lines):
        super().__init__()
        self.lines = lines

    def init_atom(self, name, coord, *args, **kwargs):
        line = self.lines[self.line_counter - 1]
        coord = np.array([line[30:38], line[38:46], line[46:54]], dtype=float)
        super().init_atom(name, coord, *args, **kwargs)
        if self.residue is not None and name == "CA":
            self.atom.xtra["pdb_charge"] = line[78:80].strip() or nan
            self.atom.xtra["pdb_element"] = line[76:78].strip() or nan
            if not line[60:66].strip():
                self.atom.xtra["pdb_missing_bfactor"] = True


def parsePDB(path: str | Path) -> Structure:
    """Read a local PDB coordinate file.

    Args:
        path: Path to a PDB file.

    Returns:
        A Biopython structure containing the original coordinates and chain IDs.
    """
    path = Path(path)
    lines = path.read_text(encoding="ascii", errors="replace").splitlines(True)
    parser = PDBParser(QUIET=True, structure_builder=_PDBBuilder(lines))
    return parser.get_structure(path.stem, StringIO("".join(lines)))


class _ProteinSelection(Select):
    """Apply Bio3D's insertion and alternate-location filters to one model."""

    def __init__(self, model):
        locations = (
            atom.altloc
            for chain in model
            for residue in chain.get_unpacked_list()
            for atom in residue.get_unpacked_list()
            if atom.altloc.strip()
        )
        self.altloc = min(locations, default=" ")

    def accept_residue(self, residue):
        return residue.id[2] == " " and residue.resname in _PROTEIN_RESIDUES

    def accept_atom(self, atom):
        if atom.altloc == " ":
            return True
        alternatives = atom.parent[atom.id]
        has_blank = alternatives.is_disordered() == 2 and alternatives.disordered_has_id(" ")
        return atom.altloc == self.altloc and not has_blank


def _annotations(model, selection, mkdssp):
    """Run mkdssp on a protein-only snapshot and return absolute accessibility."""
    writer = PDBIO()
    writer.set_structure(model)
    # Some mkdssp versions assign a new chain ID to an empty PDB chain.
    chains = next(writer.structure.get_models())
    blank_alias = None
    if " " in chains:
        symbols = string.ascii_uppercase + string.ascii_lowercase + string.digits
        blank_alias = next(symbol for symbol in symbols if symbol not in chains)
        chains[" "].id = blank_alias
    with TemporaryDirectory() as directory:
        coordinate_file = Path(directory, "protein.pdb")
        output_file = Path(directory, "protein.dssp")
        with coordinate_file.open("w", encoding="ascii") as handle:
            # mkdssp 4 uses HEADER to distinguish PDB coordinates from mmCIF.
            handle.write("HEADER    PROTEIN STRUCTURE                       01-JAN-00   0000\n")
            writer.save(handle, select=selection)
        subprocess.run(
            [str(mkdssp), str(coordinate_file), str(output_file)],
            check=True,
            capture_output=True,
        )
        records, _ = make_dssp_dict(str(output_file))
    return {
        (" " if chain == blank_alias else chain, residue_id): values
        for (chain, residue_id), values in records.items()
    }


def residues_from_structure(pdb: Structure, mkdssp: str | Path) -> list[dict]:
    """Build NACEN residue records from the first model of a structure.

    Args:
        pdb: A Biopython structure, including any in-memory edits.
        mkdssp: Executable name or path to the DSSP program.

    Returns:
        Residues in PDB chain order, with C-alpha and DSSP fields from PDBInform.
    """
    model = next(pdb.get_models(), None)
    if model is None:
        return []
    selection = _ProteinSelection(model)
    candidates = [
        (chain.id, residue, atom)
        for chain in model
        for residue in chain.get_unpacked_list()
        if residue.id[0] == " " and selection.accept_residue(residue)
        for atom in residue.get_unpacked_list()
        if atom.name == "CA" and selection.accept_atom(atom)
    ]
    if not candidates:
        return []
    annotations = _annotations(model, selection, mkdssp)
    rows = []
    for chain, residue, atom in candidates:
        key = (chain, residue.id)
        if key not in annotations:
            continue
        _, ss, acc, phi, psi = annotations[key][:5]
        resno = residue.id[1]
        rows.append({
            "id": f"{chain.strip() or 'NA'}:{resno}:{residue.resname}",
            "type": "ATOM",
            "eleno": atom.serial_number,
            "elety": atom.name,
            "alt": atom.altloc.strip() or nan,
            "resid": residue.resname,
            "chain": chain,
            "resno": resno,
            "insert": residue.id[2].strip() or nan,
            "x": float(atom.coord[0]),
            "y": float(atom.coord[1]),
            "z": float(atom.coord[2]),
            "o": nan if atom.occupancy is None else atom.occupancy,
            "b": nan if atom.xtra.get("pdb_missing_bfactor") else atom.bfactor,
            "segid": residue.segid.strip() or nan,
            "elesy": atom.xtra.get("pdb_element", atom.element or nan),
            "charge": atom.xtra.get("pdb_charge", nan),
            "SS": "X" if ss in (" ", "-") else ss,
            "ACC": acc,
            "Phi": nan if phi == 360 else phi,
            "PSi": nan if psi == 360 else psi,
            "chain.1": chain,
            "resno.1": str(resno),
        })
    return rows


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


def _plot_chains(graph, *, ax=None, seed=0, excluded_r_edge=None):
    """Draw a chain-colored residue network with its interchain contacts highlighted.

    Args:
        graph: NACEN graph with chain, node_weight, and backbone attributes.
        ax: Optional Matplotlib axes.
        seed: Random seed for the Fruchterman-Reingold layout.
        excluded_r_edge: Optional pair of residue IDs for a spurious R backbone edge.

    Returns:
        The drawing axes, or None for graphs with at least 1,000 nodes.
    """
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D

    if len(graph) >= 1000:
        return None
    if ax is None:
        _, ax = plt.subplots(figsize=(8.0, 5.6), layout="constrained")
    ax.set_axis_off()
    if not graph:
        return ax

    nodes = list(graph)
    pos = nx.spring_layout(
        graph, pos={nodes[0]: (0.0, 0.0)}, fixed=[nodes[0]], weight=None,
        seed=seed, method="force", iterations=500,
    )
    # Rotate the drawing along its long axis without changing the layout distances.
    xy = np.array([pos[node] for node in nodes])
    if len(nodes) > 1:
        _, _, axes = np.linalg.svd(xy - xy.mean(axis=0), full_matrices=False)
        xy = xy @ axes.T
        pos = dict(zip(nodes, xy))

    palette = ("#087F82", "#CA742D", "#48669B", "#8B5D8F", "#667F3D")
    chains = nx.get_node_attributes(graph, "chain")
    chain_ids = list(dict.fromkeys(chains.values()))
    colors = {chain: palette[i % len(palette)] for i, chain in enumerate(chain_ids)}
    internal, backbone, interface = [], [], []
    for u, v, data in graph.edges(data=True):
        if chains[u] != chains[v]:
            interface.append((u, v))
        elif data["backbone"]:
            backbone.append((u, v))
        else:
            internal.append((u, v))

    for edges, color, width, alpha in (
        (internal, "#A5AFB8", 0.65, 0.75),
        (backbone, "#546477", 0.85, 0.80),
        (interface, "#A92667", 1.55, 0.95),
    ):
        nx.draw_networkx_edges(graph, pos, ax=ax, edgelist=edges, edge_color=color,
                               width=width, alpha=alpha)

    weights = np.array([graph.nodes[node]["node_weight"] for node in nodes])
    areas = 200 * np.where(weights >= 0, weights, np.nan) ** 2
    nx.draw_networkx_nodes(graph, pos, nodelist=nodes, ax=ax, node_size=areas,
                           node_color=[colors[chains[node]] for node in nodes],
                           edgecolors="none")
    aim = {"color": "#263744", "fontsize": 12, "fontweight": "semibold"}
    ax.set_title(f"{len(nodes):,} residues  ·  {graph.number_of_edges():,} edges",
                 pad=12, **aim)
    handles = [
        Line2D([], [], marker="o", linestyle="none", markersize=7,
               color=colors[chain], label=f"Chain {chain.strip() or '(blank)'}")
        for chain in chain_ids
    ]
    handles.extend([
        Line2D([], [], color="#546477", lw=1.4, label="Backbone"),
        Line2D([], [], color="#A5AFB8", lw=1.2, label="Intrachain contact"),
    ])
    if interface:
        handles.append(Line2D([], [], color="#A92667", lw=2,
                              label=f"Interchain contact ({len(interface)})"))
    legend_columns = min(5, len(handles))
    if excluded_r_edge is not None:
        from matplotlib import patheffects
        from matplotlib.patches import FancyArrowPatch

        left, right = excluded_r_edge
        if graph.has_edge(left, right):
            raise ValueError("The R edge to annotate must be absent from the corrected graph.")
        ink = "#49347A"
        dash = (0, (5, 3))
        # Draw the comparison on the completed layout, independently of its edges.
        overlay = FancyArrowPatch(pos[left], pos[right], arrowstyle="-",
                                  connectionstyle="arc3,rad=-0.24", shrinkA=4, shrinkB=4,
                                  color=ink, linewidth=1.5, linestyle=dash, zorder=3)
        overlay.set_path_effects([patheffects.withStroke(linewidth=3, foreground="white")])
        ax.add_patch(overlay)
        center_x = (pos[left][0] + pos[right][0]) / 2
        for node in (left, right):
            x, y = pos[node]
            ax.scatter(x, y, s=210, facecolors="none", edgecolors=ink, linewidths=1.4, zorder=4)
            side = -1 if x < center_x else 1
            ax.annotate(node, (x, y), xytext=(11 * side, 12), textcoords="offset points",
                        ha="right" if side < 0 else "left", va="bottom", color=ink,
                        fontsize=9, fontweight="bold", zorder=5,
                        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none"))
        handles.append(Line2D([], [], color=ink, linewidth=1.5, linestyle=dash,
                              label=f"Spurious R backbone edge\n(excluded from {graph.number_of_edges():,} corrected edges)"))
        legend_columns = 3
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.01),
              ncol=legend_columns, frameon=False, fontsize=8,
              handlelength=3.2 if excluded_r_edge is not None else 1.5,
              columnspacing=1.6, labelcolor="#263744",
              title="Node diameter scales with residue weight", title_fontsize=8)
    ax.margins(0.06)
    ax.set_aspect("equal", adjustable="datalim")
    return ax


@lru_cache(maxsize=None)
def _table(name):
    with files("NACENpy_data").joinpath(f"{name}.csv").open("rb") as stream:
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

    def plot(self, *, ax=None, seed=0, color_by_chain=False, excluded_r_edge=None):
        """Draw the Fruchterman-Reingold layout using residue weights for node size.

        Args:
            ax: Optional Matplotlib axes.
            seed: Random seed for layout initialization.
            color_by_chain: Color residues by chain and highlight interchain contacts.
            excluded_r_edge: Optional pair of residue IDs joined only in the original
                R graph. Use the chain-colored layout and label this pair with a
                dashed comparison line.

        Returns:
            The plot axes for graphs with fewer than 1,000 nodes, otherwise None.
        """
        if color_by_chain or excluded_r_edge is not None:
            return _plot_chains(self.graph, ax=ax, seed=seed, excluded_r_edge=excluded_r_edge)
        return plot_graph(self.graph, ax=ax, seed=seed)
