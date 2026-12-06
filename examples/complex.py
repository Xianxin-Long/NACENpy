"""Find the interface of the trypsin–inhibitor complex (PDB 2PTC)."""

import argparse
from pathlib import Path

from nacen import NACEN, parsePDB


def main():
    """Report the E/I interface and test the chain boundary for a contact."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mkdssp", default="mkdssp", help="Path to the mkdssp executable.")
    parser.add_argument("--plot", type=Path, help="Optional destination for the network figure.")
    args = parser.parse_args()

    pdb = parsePDB(Path(__file__).resolve().parent / "data" / "2PTC.pdb")
    net = NACEN(pdb, weight_type="Polarity", mkdssp=args.mkdssp)
    edges = net.analysis()["Edgelist"]
    chains = {residue: data["chain"] for residue, data in net.graph.nodes(data=True)}
    interface = edges[edges["V1"].map(chains) != edges["V2"].map(chains)]

    print(f"2PTC: {len(net.graph)} residues, {len(edges)} edges, "
          f"{len(net.contact_energy)} distance candidates")
    print(f"Interchain edges: {len(interface)}")
    print(interface.to_string(index=False))
    print("E:245:ASN to I:1:ARG:", net.graph.has_edge("E:245:ASN", "I:1:ARG"))
    if args.plot:
        net.plot(seed=0).figure.savefig(args.plot, bbox_inches="tight")


if __name__ == "__main__":
    main()
