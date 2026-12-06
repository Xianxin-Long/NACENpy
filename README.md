# NACENpy

NACENpy builds a node-weighted residue contact network from a protein structure using Biopython, mkdssp, and NetworkX. Each node is a residue. Call `analysis()` to get the residue metrics and edge list, or `plot()` to draw the network.

## The chain-boundary fix

The original R package adds a backbone edge between each pair of consecutive rows in its residue table. In a complex, the last row of one chain can sit immediately before the first row of another. For the trypsin–inhibitor complex **2PTC**, this connects `E:245:ASN` to `I:1:ARG` even though their Cα atoms are **45.669 Å apart**.

NACENpy adds backbone edges **within each chain**. It checks every pair of chains for spatial contacts using the same defaults as R: a Cα distance below 7 Å and a contact energy below zero. On 2PTC, this removes exactly one edge (748 → 747) and **retains all 12 interchain contacts**. After deleting that one edge in R and rerunning its analyzer, the largest absolute difference across mutually defined residue metrics was `9.10e-13`. The only missing-value difference was `Tw` for `E:245:ASN`, which has one neighbor in the corrected graph. [2PTC structure](https://www.rcsb.org/structure/2PTC)

## Installation

```sh
git clone https://github.com/Xianxin-Long/NACENpy.git
cd NACENpy
conda create -n nacenpy -c conda-forge python=3.12 dssp pip
conda activate nacenpy
python -m pip install .
```

Both examples download the deposited coordinates from RCSB and use polarity as the node weight. The figures use a Fruchterman–Reingold layout. Node diameter scales with residue weight, and color identifies the chain.

## Monomer example · ubiquitin (1UBQ)

```python
from urllib.request import urlretrieve
from NACENpy import NACEN, parsePDB

urlretrieve("https://files.rcsb.org/download/1UBQ.pdb", "1UBQ.pdb")
net = NACEN(parsePDB("1UBQ.pdb"), weight_type="Polarity")
metrics = net.analysis()["NetP"].set_index("ID")

print(metrics.loc["A:48:LYS", ["K", "B", "C", "Tr", "Kw", "Bw", "Cw", "Tw"]])
ax = net.plot(color_by_chain=True, seed=0)
ax.figure.savefig("1UBQ.png", dpi=180)
```

![1UBQ ubiquitin network with 76 residues and 175 edges.](figures/1UBQ.png)

**Agreement with R on the monomer.** Using the same 1UBQ coordinates and mkdssp 4.6.1, both implementations produced the same **76 residues, 175 edges, and 290 distance-qualified pairs**. Every candidate distance, contact energy, and node weight matched. After aligning all eight metrics by residue ID, the largest absolute difference across the 606 values defined in both implementations was **2.274 × 10⁻¹³**. The only missing-value difference was the terminal `A:76:GLY`. With one neighbor, its local clustering coefficient (`Tr`) is undefined in both implementations. R reports its weighted value (`Tw`) as zero, while Python preserves `NaN`. [1UBQ structure](https://www.rcsb.org/structure/1UBQ)

## Complex example · trypsin and its inhibitor (2PTC)

```python
from urllib.request import urlretrieve
from NACENpy import NACEN, parsePDB

urlretrieve("https://files.rcsb.org/download/2PTC.pdb", "2PTC.pdb")
net = NACEN(parsePDB("2PTC.pdb"), weight_type="Polarity")
edges = net.analysis()["Edgelist"]
chains = {node: attrs["chain"] for node, attrs in net.graph.nodes(data=True)}
interface = edges[edges["V1"].map(chains) != edges["V2"].map(chains)]

spurious_r_edge = ("E:245:ASN", "I:1:ARG")
print(len(net.graph), len(edges), len(interface))  # 278 residues, 747 edges, 12 interface contacts
print(net.graph.has_edge(*spurious_r_edge))       # False
print(interface.to_string(index=False))
ax = net.plot(color_by_chain=True, seed=0, excluded_r_edge=spurious_r_edge)
ax.figure.savefig("2PTC.png", dpi=180)
```

![2PTC network with 747 edges. Solid magenta lines mark 12 interchain contacts. A dashed purple line between the labeled E:245:ASN and I:1:ARG marks the spurious R backbone edge, excluded from the corrected network.](figures/2PTC.png)

NACENpy is distributed under GPL-2.0-or-later. The six contact-energy matrices come from Wenying Yan and Bairong Shen’s original NACEN R package. [License](LICENSE) · [NACEN paper](https://doi.org/10.1021/acs.jcim.8b00146) · [AAindex residue properties](https://www.genome.jp/aaindex/)
