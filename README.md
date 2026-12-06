# NACENpy

NACENpy builds residue networks from protein structures using the **node-weighted amino acid contact energy network (NACEN)** method. Each node represents a residue. Edges represent backbone connections or spatial contacts. [Yan et al. (2018), DOI 10.1021/acs.jcim.8b00146](https://doi.org/10.1021/acs.jcim.8b00146)

NACENpy fixes a problem in the original R package that could join the end of one chain to the start of another. It checks backbone continuity within each chain, keeps residues with insertion codes, and corrects 15 contact-energy entries using the values published by Zhang and Kim. [Zhang and Kim (2000)](https://doi.org/10.1073/pnas.040573597)

## Installation

```sh
git clone https://github.com/Xianxin-Long/NACENpy.git
cd NACENpy
conda create -n nacenpy -c conda-forge python=3.12 dssp pip
conda activate nacenpy
python -m pip install .
```

## Examples

Both examples use polarity weights and a Fruchterman–Reingold layout. Larger nodes have higher residue weights, and node colors identify chains.

### Monomer · ubiquitin (1UBQ)

```python
from urllib.request import urlretrieve
from nacen import NACEN, parsePDB

urlretrieve("https://files.rcsb.org/download/1UBQ.pdb", "1UBQ.pdb")
net = NACEN(parsePDB("1UBQ.pdb"), weight_type="Polarity")
metrics = net.analyze()["NetP"].set_index("ID")
print(metrics.loc["A:48:LYS", ["K", "B", "C", "Tr", "Kw", "Bw", "Cw", "Tw"]])

ax = net.plot(color_by_chain=True, seed=0)
ax.figure.savefig("1UBQ.png", dpi=180)
```

![Ubiquitin residue network with 76 nodes and 175 edges.](figures/1UBQ.png)

### Complex · trypsin and its inhibitor (2PTC)

```python
from urllib.request import urlretrieve
from nacen import NACEN, parsePDB

urlretrieve("https://files.rcsb.org/download/2PTC.pdb", "2PTC.pdb")
net = NACEN(parsePDB("2PTC.pdb"), weight_type="Polarity")
edges = net.analyze()["Edgelist"]
print(len(net.graph), len(edges))  # 281 residues, 760 edges

r_edge = ("E:245:ASN", "I:1:ARG")
ax = net.plot(color_by_chain=True, seed=0, excluded_r_edge=r_edge)
ax.figure.savefig("2PTC.png", dpi=180)
```

![Trypsin–inhibitor network showing 12 interchain contacts and the excluded R edge.](figures/2PTC.png)

The magenta edges show the 12 interchain contacts found by both implementations. The dashed arc marks the backbone edge that the original R package added between `E:245:ASN` and `I:1:ARG`. Their Cα atoms are 45.7 Å apart. The arc is excluded from NACENpy’s 760 edges and all metrics.

## Outputs and options

- `net.graph` is a NetworkX graph. `net.contact_energy` lists residue pairs within the distance cutoff and their energies. By default, a spatial contact requires a Cα distance below 7 Å (`residue_dis`) and energy below 0 RT (`energy_threshold`).
- `net.analyze()` returns the residue table (`NetP`) and edge list (`Edgelist`). The metrics are degree (`K`), betweenness (`B`), closeness (`C`), local clustering (`Tr`), and their node-weighted measures (`Kw`, `Bw`, `Cw`, `Tw`). `Tw` weights the complement of normalized clustering.
- `weight_type` accepts `"SAS"` (default, based on solvent accessibility), `"Mass"`, `"Hydrophobicity"`, `"Polarity"`, `"none"` (unit weights), or `"others"`. For custom weights, pass `weight_type="others", weight_file="weights.tsv"`. Use a header and put one weight per row in the first column, in `list(net.graph)` order.

## Comparison with the original NACEN R package

| Structure | R edges | NACENpy edges | Shared edges | Median runtime (R / NACENpy) |
| --- | ---: | ---: | ---: | ---: |
| 1UBQ | 175 | 175 | 175 | 1.88 s / 1.74 s |
| 2PTC | 748 | 760 | 745 | 2.08 s / 1.94 s |

For 1UBQ, all eight metrics agreed within 2.3 × 10⁻¹³ wherever both implementations returned a number. At terminal Gly76, R returned zero for `Tw` and NACENpy returned `NaN`. For 2PTC, retaining three insertion-coded residues and correcting backbone edges and contact energies changed the network.

Times are medians of 12 runs per structure and implementation on one workstation, from local PDB input to the edge list and metrics, using mkdssp 4.6.1 and polarity weights. [Full comparison](https://github.com/Xianxin-Long/NACENpy/blob/c01161cdd4c82a818ee9f8030e4556f38c1c1ab5/README.md#comparison-with-the-original-nacen-r-package) · [Metric definitions](https://github.com/Xianxin-Long/NACENpy/blob/c01161cdd4c82a818ee9f8030e4556f38c1c1ab5/README.md#residue-metrics)

[GNU General Public License v2.0 or later](LICENSE)
