"""Read PDB coordinates and join mkdssp annotations by residue identity."""

from io import StringIO
from math import nan
from pathlib import Path
import string
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.DSSP import make_dssp_dict
from Bio.PDB.Structure import Structure
from Bio.PDB.StructureBuilder import StructureBuilder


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
