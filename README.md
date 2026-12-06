# NACENpy

NACENpy is a reimplementation of the **node-weighted amino acid contact energy network (NACEN)** method introduced by Yan et al. (2018) in *Node-Weighted Amino Acid Network Strategy for Characterization and Identification of Protein Functional Residues*. [DOI: 10.1021/acs.jcim.8b00146](https://doi.org/10.1021/acs.jcim.8b00146). **NACENpy prevents spurious backbone edges between chains and corrects 15 contact energy entries in the original R package to match the values published by Zhang and Kim.**

Import `parsePDB` and `NACEN` from `nacen`. Use `parsePDB` to read a structure with Biopython and `NACEN` to build its residue network using mkdssp and NetworkX. On that instance, call `analyze()` to compute the residue metrics and return them with the edge list, or `plot()` to draw the network.

NACENpy is distributed under GPL-2.0-or-later. Its six contact-energy tables use the values published by Zhang and Kim in Figure 1. Yan and Shen's original NACEN R package supplied the starting tables. AAindex supplies the residue properties used for node weights. [Zhang and Kim (2000)](https://doi.org/10.1073/pnas.040573597) · [AAindex](https://www.genome.jp/aaindex/) · [License](LICENSE)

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
from nacen import NACEN, parsePDB

urlretrieve("https://files.rcsb.org/download/1UBQ.pdb", "1UBQ.pdb")
net = NACEN(parsePDB("1UBQ.pdb"), weight_type="Polarity")
metrics = net.analyze()["NetP"].set_index("ID")

print(metrics.loc["A:48:LYS", ["K", "B", "C", "Tr", "Kw", "Bw", "Cw", "Tw"]])
ax = net.plot(color_by_chain=True, seed=0)
ax.figure.savefig("1UBQ.png", dpi=180)
```

![1UBQ ubiquitin network with 76 residues and 175 edges.](figures/1UBQ.png)

**Agreement with R on the monomer.** Using the same 1UBQ coordinates and mkdssp 4.6.1, both implementations produced the same **76 residues, 175 edges, and 290 distance-qualified pairs**. Every candidate distance, contact energy, and node weight matched. After aligning all eight metrics by residue ID, the largest absolute difference across the 606 values defined in both implementations was **2.274 × 10⁻¹³**. The only missing-value difference was the terminal `A:76:GLY`. With one neighbor, its local clustering coefficient (`Tr`) is undefined in both implementations. R reports its weighted value (`Tw`) as zero, while Python preserves `NaN`. [1UBQ structure](https://www.rcsb.org/structure/1UBQ)

## Complex example · trypsin and its inhibitor (2PTC)

```python
from urllib.request import urlretrieve
from nacen import NACEN, parsePDB

urlretrieve("https://files.rcsb.org/download/2PTC.pdb", "2PTC.pdb")
net = NACEN(parsePDB("2PTC.pdb"), weight_type="Polarity")
edges = net.analyze()["Edgelist"]
chains = {node: attrs["chain"] for node, attrs in net.graph.nodes(data=True)}
interface = edges[edges["V1"].map(chains) != edges["V2"].map(chains)]

spurious_r_edge = ("E:245:ASN", "I:1:ARG")
print(len(net.graph), len(edges), len(interface))  # 278 residues, 748 edges, 12 interface contacts
print(net.graph.has_edge(*spurious_r_edge))        # False
print(net.graph.has_edge("E:198:PRO", "E:212:ILE"))  # True
print(interface.to_string(index=False))
ax = net.plot(color_by_chain=True, seed=0, excluded_r_edge=spurious_r_edge)
ax.figure.savefig("2PTC.png", dpi=180)
```

![2PTC network with 748 edges. Solid magenta lines mark 12 interchain contacts. The dashed purple arc between E:245:ASN and I:1:ARG marks the spurious R backbone edge and is excluded from the count.](figures/2PTC.png)

Both networks have **748 edges** and share **747**. The dashed line marks the spurious `E:245:ASN`–`I:1:ARG` backbone edge in the original R graph. NACENpy also recovers the intrachain `E:198:PRO`–`E:212:ILE` contact.

**Seven of the 1,140 candidate energies differ from the original R package** in 2PTC. All seven are within a chain. Only `E:198:PRO`–`E:212:ILE` crosses zero and adds a contact.

| Residue ID pairs | Original R (RT) | Zhang–Kim (RT) |
| --- | ---: | ---: |
| `E:51:TRP`–`E:105:LEU` and `E:51:TRP`–`E:108:LEU` | −2.93 | −2.83 |
| `E:180:MET`–`E:229:THR` | −1.04 | −1.40 |
| `E:198:PRO`–`E:212:ILE` | +1.59 | −1.59 |
| `E:128:CYS`–`E:232:CYS`, `E:191:CYS`–`E:220:CYS`, and `I:14:CYS`–`I:38:CYS` | −2.47 | −2.42 |

Compared with NACENpy 0.4.1, only those three CYS–CYS energies changed in 2PTC. All 290 energies in 1UBQ agree with both 0.4.1 and the original R package. Rerunning both examples with the Figure 1 tables reproduced the 0.4.1 edge lists, all eight per-residue metrics, and both PNGs exactly.

**Agreement with R after applying both fixes.** We reran the R implementation using the Figure 1 matrices, within-chain backbone edges, mkdssp 4.6.1, and polarity weights. R and Python agreed on every candidate energy and every edge in both structures. For 2PTC, the largest absolute difference among the 2,222 residue metric values defined in both implementations was **9.10 × 10⁻¹³**. At the degree-one residue `E:245:ASN`, both report undefined `Tr`. Python also returns `NaN` for `Tw`, while R returns 0.327628.

## The chain-boundary fix

The original R package adds a backbone edge between each pair of consecutive rows in its residue table. In a complex, the last row of one chain can sit immediately before the first row of another. For the trypsin–inhibitor complex **2PTC**, this connects `E:245:ASN` to `I:1:ARG` even though their Cα atoms are **45.669 Å apart**.

NACENpy adds backbone edges **within each chain** and tests residues across chains for spatial contacts. The default cutoffs are a Cα distance below 7 Å and a contact energy below zero. The chain-boundary fix alone removes the spurious edge and gives 747 edges in 2PTC. Correcting the β–β energy for PRO–ILE also restores one contact **within chain E**, between `E:198:PRO` and `E:212:ILE` (5.173 Å). The original R graph and the current NACENpy graph each have **748 edges**, with **747 in common**. All **12 interchain contacts** are preserved. [2PTC structure](https://www.rcsb.org/structure/2PTC)

## Contact energies from Zhang–Kim Figure 1

Zhang and Kim derived environment-dependent residue contact energies from 407 protein domains. Their Figure 1 gives energies in units of RT for helix (A), β-strand (B), and coil (C). We transcribed all **1,830 printed values** and checked them against the R package's `EnergyParameters.rda`. Each same-environment triangle supplies 210 values including its diagonal, and each mixed-environment table supplies 400. Expanding the triangles gives the six 20 × 20 CSVs used by NACENpy. [Original paper](https://doi.org/10.1073/pnas.040573597) · [Figure 1 scan](https://figures.semanticscholar.org/8affde2d116a537b6c03682b5587f74cf1083af8/3-Figure1-1.png)

The table lists **all 15 cells** where the original NACEN R package (0.1.0) differs from the figure. In AA and BB, the reverse entry in R already held the printed value. Version 0.4.1 corrected those nine cells. Version 0.4.2 corrects the six entries in AB, BC, and CC. All 400 cells in AC agree with the paper.

| Matrix (row, column environment) | Row residue | Column residue | Original R | Zhang–Kim / NACENpy (RT) |
| --- | --- | --- | ---: | ---: |
| AA (helix, helix) | ARG | PHE | −0.29 | −0.39 |
| AA | ASN | PRO | +0.39 | +0.59 |
| AA | GLU | TYR | −0.21 | −0.12 |
| AA | GLY | CYS | −2.53 | −2.35 |
| AA | GLY | ILE | −2.51 | −2.15 |
| AA | PHE | VAL | −2.93 | −2.39 |
| AB (helix, strand) | ALA | MET | −0.91 | −0.90 |
| AB | ALA | THR | −0.40 | −0.04 |
| AB | GLY | ALA | −0.42 | −0.40 |
| BB (strand, strand) | MET | THR | −1.04 | −1.40 |
| BB | PRO | ILE | +1.59 | −1.59 |
| BB | TRP | LEU | −2.93 | −2.83 |
| BC (strand, coil) | ALA | VAL | −1.15 | −1.55 |
| BC | MET | LEU | −1.22 | −1.12 |
| CC (coil, coil) | CYS | CYS | −2.47 | −2.42 |

The mixed tables preserve the environment of each residue. For example, helical ALA with strand ARG gives +1.26, and helical ARG with strand ALA gives +0.56. Swapping two complete residue records gives the same energy across all six tables. Only the BB PRO–ILE correction changes the sign at the default threshold. In a two-chain test at a Cα distance of 5 Å, β-PRO and β-ILE now give −1.59 and one edge in either input order.

Figure 1 also resolves differences with the AAindex3 transcription. It gives −0.49 for AB[HIS, TRP] and −1.93 for AA[TRP, VAL]. AAindex3 lists −49.00 and −1.82, respectively. For AB[GLY, LYS], a dotted β label overlaps the last digit. Comparison with clear 8 and 9 glyphs elsewhere in the same panel supports the reading **+1.59**, which is the value used here. [Figure 1 scan](https://figures.semanticscholar.org/8affde2d116a537b6c03682b5587f74cf1083af8/3-Figure1-1.png) · [AAindex3 entries ZHAC000101–ZHAC000106](https://www.genome.jp/ftp/db/community/aaindex/aaindex3)

## NACEN constructor

Pass the structure as the first argument and the remaining parameters by keyword.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `pdb` | Required | A Biopython `Structure`, such as the object returned by `parsePDB(path)`. NACEN uses its first model. |
| `residue_dis` | `7.0` | Exclusive Cα distance cutoff in ångströms. Residue pairs closer than this cutoff appear in `contact_energy`. |
| `energy_threshold` | `0.0` | A distance-qualified pair becomes a contact edge when its contact energy is strictly below this value. Same-chain backbone edges are added independently. |
| `weight_type` | `"SAS"` | Selects how to compute each residue's `node_weight`. The six case-sensitive choices are listed below. |
| `weight_file` | `None` | Path to a tab-separated weight file with a header. Required for `"others"` and used only in that mode. |
| `mkdssp` | `"mkdssp"` | Executable name resolved on `PATH`, or the path to a DSSP executable. |

### Residue weight options

The choice of `weight_type` affects the four weighted metrics and node sizes. All modes use the same graph topology. Built-in property scores are min–max scaled over the retained residues of the whole structure, including all chains.

| `weight_type` | How the residue weight is calculated |
| --- | --- |
| `"SAS"` | Divide the absolute DSSP solvent-accessible area (Å²) by the amino acid's reference area from `CHOC760101`. The weight is one minus the min–max scaled ratio, so more buried residues receive higher weights. |
| `"Mass"` | Min–max scaled amino acid molecular weight from `FASG760101`. |
| `"Hydrophobicity"` | Min–max scaled hydrophobicity from `SWER830101`. |
| `"Polarity"` | Min–max scaled polarizability from `CHAM820101`. Both network figures use this option. |
| `"none"` | Assigns every residue a weight of 1. |
| `"others"` | Uses the numeric values from `weight_file` directly, without rescaling. |

### Custom residue weights

With `weight_type="others"`, the **first TSV column must contain the weights**, one data row per retained residue in `list(net.graph)` order. The loader matches rows by position and ignores additional columns. An optional second column can hold residue IDs for checking. A missing or nonnumeric weight becomes `NaN`. A row-count mismatch raises `ValueError`.

This example uses the `1UBQ.pdb` file downloaded above. It assigns Lys48 a weight of 0.8 and all other residues 0.2. For your own measurements, align the scores to the IDs from `template.graph` before writing the file.

```python
import pandas as pd
from nacen import NACEN, parsePDB

pdb = parsePDB("1UBQ.pdb")
template = NACEN(pdb, weight_type="none")
weights = pd.DataFrame({"weight": 0.2, "ID": list(template.graph)})
weights.loc[weights["ID"] == "A:48:LYS", "weight"] = 0.8
weights.to_csv("weights.tsv", sep="\t", index=False, na_rep="NaN")

net = NACEN(pdb, weight_type="others", weight_file="weights.tsv")
print(net.graph.nodes["A:48:LYS"]["node_weight"])  # 0.8
```

## Residue metrics

`net.analyze()["NetP"]` contains one row per residue. The same eight values are available on each graph node, for example `net.graph.nodes["A:48:LYS"]["B"]` for Lys48 in 1UBQ. Each edge counts as one step. Let $n$ be the total number of residues, $R_i$ the connected component containing $i$, $d_{ij}$ the shortest-path distance, and $t_i$ the number of triangles containing $i$. Let $P_i$ contain each unordered pair of mutually reachable residues other than $i$, once. For a pair $(s,t)$, $\sigma_{st}$ counts its shortest paths and $\sigma_{st}(i)$ counts those passing through $i$.

For the weighted metrics, $w_i$ is the node weight and $S(x)_i=(x_i-\min_j\tilde{x}_j)/(\max_j\tilde{x}_j-\min_j\tilde{x}_j)$. Here $\tilde{x}$ is a copy of $x$ with missing entries set to zero for the extrema. The scaling range spans the entire graph. A missing numerator or zero denominator gives `NaN`.

| Output | Name | Definition for residue  `i` |
| --- | --- | --- |
| `K` | Degree | Number of distinct residues directly connected to  `i`. |
| `B` | Betweenness centrality | $B_i=\displaystyle\sum_{(s,t)\in P_i}\frac{\sigma_{st}(i)}{\sigma_{st}}$ |
| `C` | Closeness centrality | $C_i=\displaystyle\frac{1}{\sum_{j\in R_i}d_{ij}+n(n-\lvert R_i\rvert)}$ |
| `Tr` | Local clustering coefficient | $\mathrm{Tr}_i=\displaystyle\frac{2t_i}{K_i(K_i-1)}$ |
| `Kw` | Node-weighted degree | $K_{w,i}=w_i\,S(K)_i$ |
| `Bw` | Node-weighted betweenness centrality | $B_{w,i}=w_i\,S(B)_i$ |
| `Cw` | Node-weighted closeness centrality | $C_{w,i}=w_i\,S(C)_i$ |
| `Tw` | Node-weighted complement of local clustering | $T_{w,i}=w_i\,[1-S(\mathrm{Tr})_i]$ |

In the closeness formula, each unreachable residue contributes $n$ steps to the denominator. Terminal Gly76 in 1UBQ has only one neighbor, so both its `Tr` and its `Tw` are `NaN`.

## Figure settings

| Setting | Values used in the two examples |
| --- | --- |
| Layout | NetworkX Fruchterman–Reingold in 2D, with `method="force"`, `weight=None`, `seed=0`, and up to 500 iterations. The first residue is fixed at the origin. The final drawing is rotated to align its long axis horizontally. Distances on the page reflect this layout. Physical distances are measured from the PDB coordinates. |
| Node size and color | `weight_type="Polarity"` min–max scales the AAindex polarizability values (`CHAM820101`) across the structure. Marker area is `200 × wᵢ²` in points², so diameter scales linearly with the residue weight. With `color_by_chain=True`, chain A in 1UBQ and chain E in 2PTC are teal, and chain I in 2PTC is orange. |
| Network edges | Backbone edges are slate (`#546477`, 0.85 pt). Other intrachain contacts are light gray (`#A5AFB8`, 0.65 pt). Interchain contacts are solid magenta (`#A92667`, 1.55 pt). An edge qualifying as both a backbone edge and a contact is drawn once in the backbone style. |
| 2PTC comparison overlay | `excluded_r_edge=("E:245:ASN", "I:1:ARG")` labels both residues and draws a dashed purple arc. It is drawn after layout and excluded from all metrics and the count of 748 edges. |
| Export | Matplotlib canvas of 8 × 5.6 inches, equal axis scaling, PNG at 180 dpi. The two exported images are 1440 × 1007 pixels. |
