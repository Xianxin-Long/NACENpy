"""Calculate residue metrics for the human ubiquitin monomer (PDB 1UBQ)."""

import argparse
from pathlib import Path

from nacen import NACEN, parsePDB


def main():
    """Analyze chain A and print the metrics for Lys48."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mkdssp", default="mkdssp", help="Path to the mkdssp executable.")
    parser.add_argument("--plot", type=Path, help="Optional destination for the network figure.")
    args = parser.parse_args()

    pdb = parsePDB(Path(__file__).resolve().parent / "data" / "1UBQ.pdb")
    net = NACEN(pdb, weight_type="Polarity", mkdssp=args.mkdssp)
    metrics = net.analysis()["NetP"].set_index("ID")

    print(f"1UBQ: {len(net.graph)} residues, {net.graph.number_of_edges()} edges, "
          f"{len(net.contact_energy)} distance candidates")
    columns = ["K", "B", "C", "Tr", "Kw", "Bw", "Cw", "Tw"]
    print(metrics.loc[["A:48:LYS"], columns].to_string())
    if args.plot:
        net.plot(seed=0).figure.savefig(args.plot, bbox_inches="tight")


if __name__ == "__main__":
    main()
