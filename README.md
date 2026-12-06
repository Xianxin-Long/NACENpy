# NACENpy

NACENpy implements the **node-weighted amino acid contact energy network (NACEN)** method introduced by Yan et al. (2018) in *Node-Weighted Amino Acid Network Strategy for Characterization and Identification of Protein Functional Residues*. [DOI: 10.1021/acs.jcim.8b00146](https://doi.org/10.1021/acs.jcim.8b00146)

Import `parsePDB` and `NACEN` from `nacen`. Use `parsePDB` to read a structure with Biopython and `NACEN` to build its residue network using mkdssp and NetworkX. On that instance, call `analyze()` to compute the residue metrics and return them with the edge list, or `plot()` to draw the network.

NACENpy is distributed under GPL-2.0-or-later. The six contact-energy matrices come from Wenying Yan and Bairong Shen’s original NACEN R package. [License](LICENSE) · [AAindex residue properties](https://www.genome.jp/aaindex/)

## The chain-boundary fix

The original R package adds a backbone edge between each pair of consecutive rows in its residue table. In a complex, the last row of one chain can sit immediately before the first row of another. For the trypsin–inhibitor complex **2PTC**, this connects `E:245:ASN` to `I:1:ARG` even though their Cα atoms are **45.669 Å apart**.

NACENpy adds backbone edges **within each chain** and tests residues across chains for spatial contacts. The default cutoffs are a Cα distance below 7 Å and a contact energy below zero. The chain-boundary fix alone removes the spurious edge and gives 747 edges in 2PTC. Correcting the β–β energy for PRO–ILE also restores one contact **within chain E**, between `E:198:PRO` and `E:212:ILE` (5.173 Å). The original R graph and the current NACENpy graph each have **748 edges**, with **747 in common**. All **12 interchain contacts** are preserved. [2PTC structure](https://www.rcsb.org/structure/2PTC)

## Contact-energy matrix corrections

Exchanging the two residues in a contact must give the same energy when each residue keeps its secondary structure. We checked all six 20 × 20 tables from the R package. Nine pairs depended on input order in the original tables, six in helix–helix (`AA`) and three in strand–strand (`BB`). Coil–coil (`CC`) was already symmetric. The table lists the cell changed in each pair. Both directions now give the corrected value, in units of RT. [Zhang and Kim (2000), Figure 1](https://doi.org/10.1073/pnas.040573597)

| Matrix | Row | Column | Original R value | Corrected value | AAindex3 value |
| --- | --- | --- | ---: | ---: | ---: |
| AA | ARG | PHE | −0.29 | −0.39 | −0.39 |
| AA | ASN | PRO | +0.39 | +0.59 | +0.59 |
| AA | GLY | CYS | −2.53 | −2.35 | −2.35 |
| AA | GLU | TYR | −0.21 | −0.12 | −0.12 |
| AA | GLY | ILE | −2.51 | −2.15 | −2.15 |
| AA | PHE | VAL | −2.93 | −2.39 | −2.39 |
| BB | PRO | ILE | +1.59 | −1.59 | −1.6 |
| BB | TRP | LEU | −2.93 | −2.83 | −2.8 |
| BB | MET | THR | −1.04 | −1.40 | −1.40 |

For each pair, we retained the original two-decimal value from the direction that agrees with AAindex3 (`ZHAC000101` for AA and `ZHAC000104` for BB). AAindex gives one decimal for β–β PRO–ILE and TRP–LEU. Only PRO–ILE changes sign. In a two-chain test with one β-strand residue per chain and a Cα distance of 5 Å, either input order now gives −1.59 and one contact at the default threshold. [AAindex3 contact potentials](https://www.genome.jp/ftp/db/community/aaindex/aaindex3)

In the mixed tables (`AB`, `AC`, `BC`), the row and column specify different environments. For example, helical ALA with strand ARG has energy +1.26, and helical ARG with strand ALA has energy +0.56. NACENpy uses the helical residue as the row in either input order for this table. Swapping the two complete residue records now gives the same energy for every entry in all six tables. [Zhang and Kim (2000), Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC15966/)

The R tables also differ from AAindex at some entries where input order has no effect. For example, coil–coil CYS–CYS is −2.47 in R and NACENpy, and −2.42 in AAindex (`ZHAC000106`). The nine corrections above address order-dependent energies. [AAindex3 contact potentials](https://www.genome.jp/ftp/db/community/aaindex/aaindex3)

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

Four of the 1,140 distance-qualified pairs changed energy, all within chain E. TRP51–LEU105 and TRP51–LEU108 each changed from −2.93 to −2.83, MET180–THR229 from −1.04 to −1.40, and PRO198–ILE212 from +1.59 to −1.59. Only PRO198–ILE212 crossed the default threshold and changed the network. All 290 candidate energies in the 1UBQ example above were unchanged.

**Agreement with R on the same graph.** After removing the spurious backbone edge and adding PRO198–ILE212 in the R graph, we reran the original R analyzer with polarity weights. Across 278 residues and eight metrics, the largest absolute difference among the 2,222 values defined in both implementations was **9.10 × 10⁻¹³**. At the degree-one residue `E:245:ASN`, both report undefined `Tr`. Python also returns `NaN` for `Tw`, while R returns 0.327628.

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
