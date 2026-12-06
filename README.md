# NACENpy

NACENpy is a reimplementation of the **node-weighted amino acid contact energy network (NACEN)** method introduced by Yan et al. (2018) in *Node-Weighted Amino Acid Network Strategy for Characterization and Identification of Protein Functional Residues*. **NACENpy retains insertion codes and prevents spurious backbone edges across chains or skipped polymer residues. It also corrects 15 entries in the original R package's contact energy matrices to match Zhang and Kim's published values.** [NACEN paper](https://doi.org/10.1021/acs.jcim.8b00146)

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

Both examples download the deposited coordinates from RCSB and use `weight_type="Polarity"`. The figures use a Fruchterman–Reingold layout. Node diameter scales with residue weight, and color identifies the chain.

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
print(len(net.graph), len(edges), len(interface))  # 281 residues, 760 edges, 12 interface contacts
print(net.graph.has_edge(*spurious_r_edge))        # False
print(net.graph.has_edge("E:198:PRO", "E:212:ILE"))  # True
segment = ["E:183:ALA", "E:184A:GLY", "E:184:TYR"]
print([net.graph.edges[u, v]["backbone"] for u, v in zip(segment, segment[1:])])  # [True, True]
print(net.graph.has_edge(segment[0], segment[-1]))  # False
print(interface.to_string(index=False))
ax = net.plot(color_by_chain=True, seed=0, excluded_r_edge=spurious_r_edge)
ax.figure.savefig("2PTC.png", dpi=180)
```

![2PTC network with 281 residues and 760 edges. Magenta lines mark the 12 interchain contacts. The dashed purple arc between E:245:ASN and I:1:ARG is excluded from the count.](figures/2PTC.png)

The dashed arc marks the spurious `E:245:ASN`–`I:1:ARG` backbone edge in the original R graph. Their Cα atoms are **45.669 Å apart**. The arc is excluded from the 760 edges in the NACENpy graph. The 12 solid interchain contacts each pass the spatial and energy cutoffs. Within chain E, the backbone follows the deposited order **ALA183 → GLY184A → TYR184**. The successive C–N distances are 1.293 and 1.328 Å. A direct jump from ALA183 to TYR184 would span 4.472 Å between C and N. [2PTC structure](https://www.rcsb.org/structure/2PTC)

## Backbone and contact rules

Node IDs include the PDB insertion code when present. For example, `E:184A:GLY` and `E:184:TYR` are distinct nodes in the graph, edge list, residue metrics, and contact energy table. NACENpy passes insertion-coded residues to mkdssp. A graph node requires a selected protein Cα atom and a DSSP record.

NACENpy selects alternate locations (`altLoc`) independently at each protein residue site. It uses the lexicographically smallest nonblank label and keeps shared atoms with a blank label. If an atom name has both blank and labeled coordinates, the blank coordinates take precedence. At a site with alternate residue identities, NACENpy selects one identity by label, breaking ties by residue name. DSSP, backbone bonds, and Cα contacts use the same selection.

In a 1UBQ check, Gly10 had identical coordinates at labels B and C. Gly10 used B whether a water molecule had a blank label or label A. Both runs gave identical DSSP input, 76 nodes, 175 edges, the same energies for all 290 candidate pairs, and the same eight metrics at every residue.

Backbone edges join consecutive polymer positions in the original chain segment when the first residue's carbonyl C and the next residue's N are both present and **0 < C–N distance < 1.8 Å**. An intervening polymer residue filtered from the graph interrupts this adjacency. `parsePDB()` preserves explicit PDB `TER` breaks, including when a chain ID is reused. If another parser has discarded those records, NACENpy can use only the chain order and coordinates it receives. Author residue numbers may skip or decrease. In 2PTC, the C–N distance from ASN34 to SER37 is **1.282 Å**, consistent with a direct peptide link. [Biopython's peptide distance criterion](https://biopython.org/docs/latest/api/Bio.PDB.Polypeptide.html#Bio.PDB.Polypeptide.PPBuilder) · [wwPDB coordinate format](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html)

When a chain ID is reused after `TER`, NACENpy assigns unused single-letter or digit IDs to the additional segments in the temporary DSSP input. It maps the annotations back to the original chain ID, residue number, and insertion code. These identifiers must distinguish residues across segments of the same chain.

We inserted a `TER` between Val26 and Lys27 in 1UBQ and kept all coordinates fixed. Naming both segments A or naming the second segment B gave the same **168 edges**. After aligning residue IDs, the DSSP annotations, distances and energies for all 290 candidate pairs, and all eight residue metrics matched exactly. In both cases mkdssp 4.6.1 left Val26 and Lys27 unassigned (`SS="X"` in NACENpy), and their contact energy was +0.81 RT. The deposited 1UBQ structure has 175 edges.

Spatial contacts are tested independently within and across chains. At the default cutoffs a pair with Cα distance below 7 Å and contact energy below zero has `contact=True`. Either or both edge flags can be true. In 2PTC, `E:220:CYS` and `E:221:GLN` qualify as a spatial contact. Their backbone passes through `E:221A:ALA`, so the direct CYS–GLN edge has `backbone=False, contact=True`.

## Comparison with the original NACEN R package

We ran NACENpy and the authors' unmodified NACEN R package (0.1.0) on the same deposited PDB files with mkdssp 4.6.1, polarity weights, a Cα distance cutoff of 7 Å, and a contact energy cutoff of 0 RT. The R run used R 4.5.1, bio3d 2.4.5, and igraph 2.1.4. We matched undirected edges by their two residue IDs and aligned the eight metrics by chain, residue number, insertion code, and residue name. [NACEN paper and R package tutorial](https://doi.org/10.1021/acs.jcim.8b00146)

| Structure | Residues (R / NACENpy) | Edges (R / NACENpy) | Shared edges | R only | NACENpy only |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1UBQ | 76 / 76 | 175 / 175 | 175 | 0 | 0 |
| 2PTC | 278 / 281 | 748 / 760 | 745 | 3 | 15 |

**2PTC edges.** The three R-only edges are the chain-boundary link `E:245:ASN`–`I:1:ARG` and two links in chain E that skip inserted residues, `E:183:ALA`–`E:184:TYR` and `E:187:GLY`–`E:188:LYS`. Both graphs contain the same 12 interchain spatial contacts. The spurious backbone link gives the R graph 13 interchain edges in total.

Of the 15 edges unique to NACENpy, 10 involve the three residues with insertion codes that R discarded before DSSP (`E:184A:GLY`, `E:188A:GLY`, and `E:221A:ALA`). Four arise between shared residues whose contact energies cross the threshold after DSSP assigns a different secondary structure. The remaining edge, `E:198:PRO`–`E:212:ILE`, is a β–β contact at 5.173 Å. Its energy is +1.59 RT in R and −1.59 RT in NACENpy.

**2PTC contact energies.** NACENpy retained all 1,140 R candidates and found 28 additional pairs. The 1,140 shared pairs had identical Cα distances. Of these, 25 had different contact energies and six crossed the threshold. Five crossings added an edge. The sixth pair, `E:225:PRO`–`E:226:GLY`, was already connected by a backbone edge.

**Residue metrics.** The table counts shared residues where both values were finite and the absolute difference exceeded `1e-12`. The maximum is taken over all values finite in both implementations. The 278 shared 2PTC residues had identical polarity weights.

| Metric | 1UBQ residues above tolerance | 2PTC residues above tolerance | 2PTC max. absolute difference |
| --- | ---: | ---: | ---: |
| K | 0 | 14 | 3 |
| B | 0 | 238 | 1,074.502 |
| C | 0 | 278 | 9.4914 × 10⁻⁵ |
| Tr | 0 | 21 | 0.666667 |
| Kw | 0 | 247 | 0.067707 |
| Bw | 0 | 232 | 0.084766 |
| Cw | 0 | 248 | 0.073335 |
| Tw | 0 | 17 | 0.474328 |

The largest betweenness difference occurred at `E:226:GLY` (240.001 in R and 1,314.503 in NACENpy). The change in minimum degree from 2 to 1 affects the graph-wide scaling of `Kw`, so weighted degree can change even at residues whose degree and polarity weight agree.

In 2PTC, removing the spurious interchain edge leaves `E:245:ASN` with one neighbor. R gives this residue `Tr = 0` and `Tw = 0.327628`, and NACENpy gives `NaN` for both. This leaves 277 shared 2PTC residues with paired finite values for `Tr` and `Tw`, and 278 for each other metric.

### Runtime on 1UBQ and 2PTC

We measured wall time from reading the local PDB through DSSP, graph construction, and return of the edge list and all eight residue metrics. NACENpy ran `NACEN(parsePDB(path), weight_type="Polarity").analyze()`. R ran `NACENConstructor()` with polarity weights and plotting disabled, followed by `NACENAnalyzer()`. Interpreter startup, package imports, PDB downloads, and figure generation were outside the timed interval.

| Structure | NACENpy median [Q1–Q3], s | Original R median [Q1–Q3], s | Ratio of medians (R / NACENpy) |
| --- | ---: | ---: | ---: |
| 1UBQ | 1.740 [1.736–1.746] | 1.881 [1.861–1.898] | 1.08× |
| 2PTC | 1.936 [1.920–1.945] | 2.078 [2.065–2.087] | 1.07× |

Each median and quartile uses 12 timed runs on an Intel Core i5-13600KF workstation running Windows build 26200. We ran four sessions sequentially (Python, R, R, Python). Each session warmed up once per structure, then timed six runs per structure, alternating which PDB ran first. NACENpy 0.6.0 used Python 3.13.0, Biopython 1.85, and NetworkX 3.6.1. Both implementations used mkdssp 4.6.1. The R timing includes the Windows adapter that adds a PDB header and requests DSSP text output for bio3d.

## Contact energies from Zhang–Kim Figure 1

Zhang and Kim derived environment-dependent residue contact energies from 407 protein domains. Their Figure 1 gives energies in units of RT for helix (A), β-strand (B), and coil (C). We transcribed all **1,830 printed values** and checked them against the R package's `EnergyParameters.rda`. Each same-environment triangle supplies 210 values including its diagonal, and each mixed-environment table supplies 400. Expanding the triangles gives the six 20 × 20 CSVs used by NACENpy. [Original paper](https://doi.org/10.1073/pnas.040573597) · [Figure 1 scan](https://figures.semanticscholar.org/8affde2d116a537b6c03682b5587f74cf1083af8/3-Figure1-1.png)

The table lists **all 15 cells** where the original NACEN R package (0.1.0) differs from Figure 1. In each of the nine affected AA and BB cells, the reverse entry in R already held the printed value. The other six discrepancies occur in AB, BC, and CC. All 400 cells in AC agree with the paper.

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

For AB[GLY, LYS], a dotted β label overlaps the last digit in Figure 1. Comparison with clear 8 and 9 glyphs in the same panel supports the reading **+1.59** used in NACENpy. [Figure 1 scan](https://figures.semanticscholar.org/8affde2d116a537b6c03682b5587f74cf1083af8/3-Figure1-1.png)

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

The choice of `weight_type` affects the four weighted metrics and node sizes. All six weight choices give the same graph topology. Built-in property scores are min–max scaled over the retained residues of the whole structure, including all chains.

| `weight_type` | How the residue weight is calculated |
| --- | --- |
| `"SAS"` | Divide the absolute DSSP solvent-accessible area (Å²) by the amino acid's reference area from `CHOC760101`. The weight is one minus the min–max scaled ratio, so more buried residues receive higher weights. |
| `"Mass"` | Min–max scaled amino acid molecular weight from `FASG760101`. |
| `"Hydrophobicity"` | Min–max scaled hydrophobicity from `SWER830101`. |
| `"Polarity"` | Min–max scaled polarizability from `CHAM820101`. Both network figures use this option. |
| `"none"` | Assigns every residue a weight of 1. |
| `"others"` | Uses the numeric values from `weight_file` directly, without rescaling. |

### Custom residue weights

With `weight_type="others"`, the **first TSV column must contain the weights**, one data row per retained residue in `list(net.graph)` order. The loader matches rows by position and ignores additional columns. An optional second column can hold residue IDs for checking. Include a weight for every retained insertion-coded residue. A missing or nonnumeric weight becomes `NaN`. A row-count mismatch raises `ValueError`.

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
| 2PTC comparison overlay | `excluded_r_edge=("E:245:ASN", "I:1:ARG")` labels both residues and draws a dashed purple arc. It is drawn after layout and excluded from all metrics and the graph's 760 edges. |
| Export | Matplotlib canvas of 8 × 5.6 inches, equal axis scaling, PNG at 180 dpi. The two exported images are 1440 × 1007 pixels. |
