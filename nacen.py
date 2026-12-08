"""Build and analyze node-weighted amino acid contact energy networks."""

import string as _string
import subprocess as _subprocess
from functools import lru_cache as _lru_cache
from io import StringIO as _StringIO
from itertools import pairwise as _pairwise
from math import nan as _nan
from pathlib import Path as _Path
from tempfile import TemporaryDirectory as _TemporaryDirectory

import networkx as _nx
import numpy as _np
import pandas as _pd
from Bio.Data.PDBData import protein_letters_3to1 as _protein_letters_3to1
from Bio.PDB import PDBIO as _PDBIO, PDBParser as _PDBParser, Select as _Select
from Bio.PDB.DSSP import make_dssp_dict as _make_dssp_dict
from Bio.PDB.kdtrees import KDTree as _KDTree
from Bio.PDB.Polypeptide import is_aa as _is_aa
from Bio.PDB.Structure import Structure as _Structure
from Bio.PDB.StructureBuilder import StructureBuilder as _StructureBuilder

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
_PROTEIN_RESIDUES = set(_protein_letters_3to1) | _ALIASES.keys()


def _canonical_resname(resname):
    """Return the Bio3D residue name used for AAindex weights."""
    return _ALIASES.get(resname, resname)


class _PDBBuilder(_StructureBuilder):
    """Preserve PDB fields that Biopython rounds, infers, or omits."""

    def __init__(self, lines):
        super().__init__()
        self.lines = lines
        self._segments = {}

    def set_line_counter(self, line_counter):
        super().set_line_counter(line_counter)
        # Biopython merges segments when a chain ID is reused after TER.
        if self.lines[line_counter - 1][:6].strip() == "TER" and self.chain is not None:
            chain = self.chain.id
            self._segments[chain] = self._segments.get(chain, 0) + 1

    def init_residue(self, resname, field, resseq, icode):
        super().init_residue(resname, field, resseq, icode)
        self.residue.xtra["pdb_segment"] = self._segments.get(self.chain.id, 0)

    def init_atom(self, name, coord, *args, **kwargs):
        line = self.lines[self.line_counter - 1]
        coord = _np.array([line[30:38], line[38:46], line[46:54]], dtype=float)
        super().init_atom(name, coord, *args, **kwargs)
        if self.residue is not None and name == "CA":
            self.atom.xtra["pdb_charge"] = line[78:80].strip() or _nan
            self.atom.xtra["pdb_element"] = line[76:78].strip() or _nan
            if not line[60:66].strip():
                self.atom.xtra["pdb_missing_bfactor"] = True


def parsePDB(path: str | _Path) -> _Structure:
    """Read a local PDB coordinate file.

    Args:
        path: Path to a PDB file.

    Returns:
        A Biopython structure containing the original coordinates and chain IDs.
    """
    path = _Path(path)
    lines = path.read_text(encoding="ascii", errors="replace").splitlines(True)
    # PDBParser omits blank coordinate lines from its builder line counter.
    lines = [line for line in lines if line.strip()] or lines
    parser = _PDBParser(QUIET=True, structure_builder=_PDBBuilder(lines))
    return parser.get_structure(path.stem, _StringIO("".join(lines)))


class _ProteinSelection(_Select):
    """Select one residue identity and alternate location per protein site."""

    def __init__(self, model):
        self._choices = {}
        for chain in model:
            for residue in chain.get_unpacked_list():
                if residue.resname not in _PROTEIN_RESIDUES:
                    continue
                labels = (a.altloc for a in residue.get_unpacked_list() if a.altloc.strip())
                choice = (min(labels, default=" "), residue.resname)
                key = (chain.id, residue.id)
                self._choices[key] = min(choice, self._choices.get(key, choice))

    def accept_residue(self, residue):
        choice = self._choices.get((residue.parent.id, residue.id))
        return choice is not None and residue.resname == choice[1]

    def accept_atom(self, atom):
        if atom.altloc == " ":
            return True
        residue = atom.parent
        label, _ = self._choices[residue.parent.id, residue.id]
        alternatives = residue[atom.id]
        has_blank = alternatives.is_disordered() == 2 and alternatives.disordered_has_id(" ")
        return atom.altloc == label and not has_blank

    def _selected_atom(self, residue, name):
        """Return the atom with the named ID in the conformer written to DSSP."""
        atoms = (a for a in residue.get_unpacked_list() if a.id == name and self.accept_atom(a))
        return next(atoms, None)


def _dssp_snapshot(model, selection):
    """Give each protein segment a chain ID for DSSP and record its original ID."""
    builder = _StructureBuilder()
    builder.init_structure("dssp")
    builder.init_model(model.id)
    symbols = _string.ascii_uppercase + _string.ascii_lowercase + _string.digits
    available = (symbol for symbol in symbols if symbol not in model)
    original_ids = {}
    for chain in model:
        segments = {}
        for residue in chain.get_unpacked_list():
            if not selection.accept_residue(residue):
                continue
            segment = residue.xtra.get("pdb_segment", 0)
            if segment not in segments:
                chain_id = chain.id if not segments and chain.id != " " else next(available, None)
                if chain_id is None:
                    raise ValueError("No unused PDB chain ID for a DSSP segment")
                builder.init_chain(chain_id)
                segments[segment] = builder.chain
                original_ids[chain_id] = chain.id
            segments[segment].add(residue.copy())
    return builder.get_structure(), original_ids


def _annotations(model, selection, mkdssp):
    """Run mkdssp on a protein-only snapshot and return absolute accessibility."""
    snapshot, original_ids = _dssp_snapshot(model, selection)
    writer = _PDBIO()
    writer.set_structure(snapshot)
    with _TemporaryDirectory() as directory:
        coordinate_file = _Path(directory, "protein.pdb")
        output_file = _Path(directory, "protein.dssp")
        with coordinate_file.open("w", encoding="ascii") as handle:
            # mkdssp 4 uses HEADER to distinguish PDB coordinates from mmCIF.
            handle.write("HEADER    PROTEIN STRUCTURE                       01-JAN-00   0000\n")
            # The snapshot has its own chain IDs after splitting at TER.
            writer.save(handle, select=_ProteinSelection(next(snapshot.get_models())))
        _subprocess.run(
            [str(mkdssp), str(coordinate_file), str(output_file)],
            check=True,
            capture_output=True,
        )
        records, _ = _make_dssp_dict(str(output_file))
    return {
        (original_ids[chain], residue_id): values
        for (chain, residue_id), values in records.items()
    }


def _peptide_edges(model, retained, selection):
    """Yield peptide bonds between consecutive polymer sites in coordinate order."""
    for chain in model:
        # A polymer residue omitted from the graph still occupies its position.
        sites = (
            retained.get((chain.id, residue.id))
            for residue in chain
            if residue.id[0] == " " or residue.resname in _PROTEIN_RESIDUES or _is_aa(residue)
        )
        for left, right in _pairwise(sites):
            if left is None or right is None:
                continue
            left_node, left_residue = left
            right_node, right_residue = right
            if left_residue.xtra.get("pdb_segment", 0) != right_residue.xtra.get("pdb_segment", 0):
                continue
            carbon = selection._selected_atom(left_residue, "C")
            nitrogen = selection._selected_atom(right_residue, "N")
            if carbon is not None and nitrogen is not None and 0 < carbon - nitrogen < 1.8:
                yield left_node, right_node


def _residues_and_backbone(pdb: _Structure, mkdssp: str | _Path):
    """Build the residue records and backbone edges of the first model.

    Args:
        pdb: A Biopython structure, including any in-memory edits.
        mkdssp: Executable name or path to the DSSP program.

    Returns:
        Residues in PDB chain order, with C-alpha and DSSP fields, and backbone edges.
    """
    model = next(pdb.get_models(), None)
    if model is None:
        return [], []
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
        return [], []
    annotations = _annotations(model, selection, mkdssp)
    rows = []
    retained = {}
    for chain, residue, atom in candidates:
        key = (chain, residue.id)
        if key not in annotations:
            continue
        _, ss, acc, phi, psi = annotations[key][:5]
        resno = residue.id[1]
        residue_number = f"{resno}{residue.id[2].strip()}"
        node = f"{chain.strip() or 'NA'}:{residue_number}:{residue.resname}"
        retained[key] = (node, residue)
        rows.append({
            "id": node,
            "type": "ATOM",
            "eleno": atom.serial_number,
            "elety": atom.name,
            "alt": atom.altloc.strip() or _nan,
            "resid": residue.resname,
            "chain": chain,
            "resno": resno,
            "insert": residue.id[2].strip() or _nan,
            "x": float(atom.coord[0]),
            "y": float(atom.coord[1]),
            "z": float(atom.coord[2]),
            "o": _nan if atom.occupancy is None else atom.occupancy,
            "b": _nan if atom.xtra.get("pdb_missing_bfactor") else atom.bfactor,
            "segid": residue.segid.strip() or _nan,
            "elesy": atom.xtra.get("pdb_element", atom.element or _nan),
            "charge": atom.xtra.get("pdb_charge", _nan),
            "SS": "X" if ss in (" ", "-") else ss,
            "ACC": acc,
            "Phi": _nan if phi == 360 else phi,
            "PSi": _nan if psi == 360 else psi,
            "chain.1": chain,
            "resno.1": residue_number,
        })
    return rows, list(_peptide_edges(model, retained, selection))


def _normalize(values: _pd.Series) -> _pd.Series:
    """Apply NACEN min-max scaling across the selected residues.

    Args:
        values: Raw values indexed by residue.

    Returns:
        Scaled values with the same index. Missing entries contribute zero to
        the extrema and remain NaN in the output. A constant range yields NaN.
    """
    filled = values.fillna(0.0)
    return (values - filled.min()) / (filled.max() - filled.min())


@_lru_cache(maxsize=None)
def _table(name):
    return _pd.read_csv(_Path(__file__).with_name("data") / f"{name}.csv", index_col=0)


def _node_weights(rows, weight_type, weight_file):
    if weight_type == "none":
        return _np.ones(len(rows))
    if weight_type == "others":
        values = _pd.read_csv(weight_file, sep="\t").iloc[:, 0]
        if len(values) != len(rows):
            raise ValueError("The weight file must contain one row per retained residue.")
        return _pd.to_numeric(values, errors="coerce").to_numpy()

    indices = {
        "SAS": "CHOC760101",
        "Mass": "FASG760101",
        "Hydrophobicity": "SWER830101",
        "Polarity": "CHAM820101",
    }
    if weight_type not in indices:
        raise ValueError(f"Unknown weight type: {weight_type!r}")
    residues = _pd.Series([_canonical_resname(row["resid"]) for row in rows], dtype="object")
    values = residues.map(_table("aaindex")[indices[weight_type]])
    if weight_type == "SAS":
        area = _pd.Series([row["ACC"] for row in rows], dtype=float)
        return 1 - _normalize(area / values)
    return _normalize(values)


def _energy(left, right):
    environments = {"H": "A", "E": "B"}
    first = environments.get(left["SS"], "C")
    second = environments.get(right["SS"], "C")
    if first > second:
        left, right = right, left
        first, second = second, first
    table = _table(first + second)
    if left["resid"] not in table.index or right["resid"] not in table.columns:
        return _np.nan
    return table.at[left["resid"], right["resid"]]


def _contact_energy(rows, radius):
    columns = ["row", "col", "CE", "ResidueFrom", "ResidueTo", "Distance"]
    records = []
    if len(rows) > 1 and radius > 0:
        xyz = _np.array([[row["x"], row["y"], row["z"]] for row in rows], dtype="d")
        for pair in _KDTree(xyz).neighbor_search(radius):
            if pair.radius < radius:
                i, j = sorted((pair.index1, pair.index2))
                left, right = rows[i], rows[j]
                records.append(
                    (i + 1, j + 1, _energy(left, right), left["id"], right["id"], pair.radius)
                )
    result = _pd.DataFrame.from_records(records, columns=columns)
    return result.sort_values(["col", "row"], ignore_index=True)


class NACEN:
    """A node-weighted amino acid contact energy network for one PDB model.

    Attributes:
        graph: Undirected residue graph, with the C-alpha and DSSP data on its nodes.
        contact_energy: ContactEnergy rows for all residue pairs inside the cutoff.
    """

    def __init__(
        self,
        pdb: str | _Path | _Structure,
        *,
        residue_dis: float = 7.0,
        energy_threshold: float = 0.0,
        weight_type: str = "SAS",
        weight_file: str | _Path | None = None,
        mkdssp: str = "mkdssp",
    ):
        """Annotate the first model and construct its contact and backbone edges.

        Args:
            pdb: Path to a local PDB file or a Biopython structure.
            residue_dis: Exclusive C-alpha distance cutoff in angstroms.
            energy_threshold: Exclusive contact energy cutoff.
            weight_type: SAS, Mass, Hydrophobicity, Polarity, none, or others.
            weight_file: Tab-separated file with a header for the others mode.
            mkdssp: DSSP executable name or path.
        """
        if isinstance(pdb, (str, _Path)):
            pdb = parsePDB(pdb)
        rows, backbone_edges = _residues_and_backbone(pdb, mkdssp)
        self.graph = _nx.Graph()
        self.contact_energy = _contact_energy(rows, residue_dis)
        weights = _node_weights(rows, weight_type, weight_file)
        for row, weight in zip(rows, weights, strict=True):
            self.graph.add_node(row["id"], **row, node_weight=float(weight))
        self.graph.add_edges_from(backbone_edges, backbone=True, contact=False)

        selected = self.contact_energy[self.contact_energy["CE"] < energy_threshold]
        for pair in selected.itertuples(index=False):
            left, right = pair.ResidueFrom, pair.ResidueTo
            backbone = self.graph.has_edge(left, right)
            self.graph.add_edge(left, right, backbone=backbone, contact=True)

    def analyze(self) -> dict[str, _pd.DataFrame]:
        """Write the eight NACEN metrics to the graph's nodes.

        Returns:
            The NetP residue table and the two-column Edgelist table.
        """
        graph = self.graph
        nodes = list(graph)
        metrics = _pd.DataFrame(index=nodes)
        metrics["K"] = _pd.Series(dict(graph.degree()), dtype=int)
        metrics["B"] = _pd.Series(
            _nx.betweenness_centrality(graph, normalized=False, weight=None), dtype=float
        )

        # In publication-era igraph an unreachable vertex contributes N steps.
        closeness = {}
        for node, distances in _nx.all_pairs_shortest_path_length(graph):
            total = sum(distances.values()) + len(nodes) * (len(nodes) - len(distances))
            closeness[node] = 1 / total if total else _nan
        metrics["C"] = _pd.Series(closeness, dtype=float)
        metrics["Tr"] = _pd.Series(_nx.clustering(graph, weight=None), dtype=float).where(
            metrics["K"] >= 2
        )

        weights = _pd.Series(_nx.get_node_attributes(graph, "node_weight"), dtype=float)
        for raw, weighted in (("K", "Kw"), ("B", "Bw"), ("C", "Cw")):
            metrics[weighted] = _normalize(metrics[raw]) * weights
        metrics["Tw"] = (1 - _normalize(metrics["Tr"])) * weights
        _nx.set_node_attributes(graph, metrics.to_dict(orient="index"))

        info = _pd.DataFrame(
            [node.split(":") for node in nodes], columns=["chain", "Resid", "Res"], index=nodes
        )
        info.insert(0, "ID", nodes)
        netp = info.join(metrics).reset_index(drop=True)
        order = {node: i for i, node in enumerate(nodes)}
        edges = sorted(graph.edges, key=lambda pair: (order[pair[0]], order[pair[1]]))
        return {"NetP": netp, "Edgelist": _pd.DataFrame(edges, columns=["V1", "V2"])}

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
        graph = self.graph
        if len(graph) >= 1000:
            return None

        from matplotlib import pyplot as plt

        chain_view = color_by_chain or excluded_r_edge is not None
        if ax is None:
            if chain_view:
                _, ax = plt.subplots(figsize=(8.0, 5.6), layout="constrained")
            else:
                _, ax = plt.subplots()
        ax.set_axis_off()
        if not graph:
            return ax

        first = next(iter(graph))
        pos = _nx.spring_layout(
            graph,
            pos={first: (0.0, 0.0)},
            fixed=[first],
            weight=None,
            seed=seed,
            method="force",
            iterations=500,
        )
        if chain_view:
            return self._draw_chains(ax, pos, excluded_r_edge)

        # Matplotlib expects an area. igraph scales the linear size by weight.
        weights = _pd.Series([graph.nodes[node]["node_weight"] for node in graph], dtype=float)
        areas = 200 * weights.where(weights >= 0).pow(2)
        _nx.draw_networkx_edges(graph, pos, ax=ax, edge_color="gray", width=0.6)
        _nx.draw_networkx_nodes(
            graph, pos, ax=ax, node_size=areas, node_color="red", edgecolors="none"
        )
        _nx.draw_networkx_labels(graph, pos, ax=ax, font_size=3)
        ax.set_aspect("equal")
        return ax

    def _draw_chains(self, ax, pos, excluded_r_edge):
        """Draw chain-colored residues and an optional excluded R edge on the layout."""
        from matplotlib.lines import Line2D

        graph = self.graph
        nodes = list(graph)
        # Rotate the drawing along its long axis without changing the layout distances.
        xy = _np.array([pos[node] for node in nodes])
        if len(nodes) > 1:
            _, _, axes = _np.linalg.svd(xy - xy.mean(axis=0), full_matrices=False)
            xy = xy @ axes.T
            pos = dict(zip(nodes, xy))

        palette = ("#087F82", "#CA742D", "#48669B", "#8B5D8F", "#667F3D")
        chains = _nx.get_node_attributes(graph, "chain")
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
            _nx.draw_networkx_edges(graph, pos, ax=ax, edgelist=edges, edge_color=color,
                                   width=width, alpha=alpha)

        weights = _np.array([graph.nodes[node]["node_weight"] for node in nodes])
        areas = 200 * _np.where(weights >= 0, weights, _np.nan) ** 2
        _nx.draw_networkx_nodes(graph, pos, nodelist=nodes, ax=ax, node_size=areas,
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
