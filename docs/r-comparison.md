# Comparison with the original NACEN R package

We ran NACENpy and the authors’ unmodified NACEN R package (0.1.0) on the same deposited structures, ubiquitin (1UBQ) and the trypsin–inhibitor complex (2PTC). Both runs used mkdssp 4.6.1, polarity weights, and spatial contacts with Cα distance below 7 Å and contact energy below 0 RT. The R run used R 4.5.1, bio3d 2.4.5, and igraph 2.1.4. [NACEN paper and R tutorial](https://doi.org/10.1021/acs.jcim.8b00146) · [1UBQ](https://www.rcsb.org/structure/1UBQ) · [2PTC](https://www.rcsb.org/structure/2PTC)

## Full comparison tables

- [Residues and eight metrics](residue-comparison.csv) includes every residue from either implementation. Rows are matched by structure, chain, author residue number, insertion code, and residue name. Each row contains both node weights, DSSP secondary structure and accessibility, and all eight metrics. The `present` flags distinguish an absent residue (empty fields) from an undefined metric at a retained residue (`NaN`). [Metric definitions](metrics.md)
- [Residue pairs, energies, and edges](pair-comparison.csv) includes every distance-qualified candidate or graph edge from either implementation. Each undirected pair appears once per structure. The `r_` and `nacenpy_` columns report distance in ångströms, energy in RT, and 0/1 flags for candidate, edge, backbone, and contact. Energy is empty outside the candidate set. A distance is included whenever both residues have coordinates. R backbone and contact flags were reconstructed from consecutive rows in its residue table and from negative candidate energies. Their union matches the edge list returned by R.

## Network topology

| Structure | Residues (R / NACENpy) | Candidate pairs (R / NACENpy) | Edges (R / NACENpy) | Shared edges | R only | NACENpy only |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1UBQ | 76 / 76 | 290 / 290 | 175 / 175 | 175 | 0 | 0 |
| 2PTC | 278 / 281 | 1,140 / 1,168 | 748 / 760 | 745 | 3 | 15 |

**1UBQ.** The 175 edges are identical, as are all 290 candidate distances and energies and all 76 node weights. Both implementations find 75 backbone edges and 130 spatial contacts. An edge can satisfy both criteria.

**2PTC.** R finds 277 backbone edges and 602 spatial contacts. NACENpy finds 279 backbone edges and 614 spatial contacts. Both graphs contain the same 12 interchain spatial contacts. R also connects `E:245:ASN` to `I:1:ARG` as a backbone edge, although their Cα atoms are 45.669 Å apart.

| Where an edge occurs | Edges | Explanation |
| --- | ---: | --- |
| R only | 1 | The backbone link between chains E and I. |
| R only | 2 | ALA183–TYR184 and GLY187–LYS188 in chain E skip residues with insertion codes. |
| NACENpy only | 10 | These edges involve at least one of `E:184A:GLY`, `E:188A:GLY`, and `E:221A:ALA`, which R discards before running DSSP. |
| NACENpy only | 4 | Different DSSP assignments bring four pairs below the energy cutoff in chain E: PRO161–ALA183, ALA183–PRO225, ALA183–GLY226, and GLY216–GLY226. |
| NACENpy only | 1 | The corrected β–β potential restores the PRO198–ILE212 contact in chain E at 5.173 Å (+1.59 RT in R, −1.59 RT in NACENpy). |

All 1,140 R candidate pairs in 2PTC have identical Cα distances in NACENpy, which also includes 28 additional pairs. Five shared residues change DSSP secondary structure and 14 change accessibility. Of the shared candidate pairs, 25 change contact energy and six cross the zero threshold. Five of those crossings add an edge. The sixth, PRO225–GLY226 in chain E, is already a backbone edge in both graphs.

## Residue metrics

A residue counts as different when both values are finite and their absolute difference exceeds `1e-12`. Each maximum below is taken over the paired finite values for that metric. All shared residues have identical polarity weights.

| Metric | 1UBQ above tolerance | 1UBQ max. absolute difference | 2PTC above tolerance | 2PTC max. absolute difference |
| --- | ---: | ---: | ---: | ---: |
| K | 0 | 0 | 14 | 3 |
| B | 0 | 2.274 × 10⁻¹³ | 238 | 1,074.502 |
| C | 0 | 0 | 278 | 9.4914 × 10⁻⁵ |
| Tr | 0 | 1.110 × 10⁻¹⁶ | 21 | 0.666667 |
| Kw | 0 | 0 | 247 | 0.067707 |
| Bw | 0 | 1.110 × 10⁻¹⁶ | 232 | 0.084766 |
| Cw | 0 | 0 | 248 | 0.073335 |
| Tw | 0 | 5.551 × 10⁻¹⁷ | 17 | 0.474328 |

For **1UBQ**, 606 metric values are finite in both implementations. At the degree-one residue `A:76:GLY`, both report undefined `Tr`. R returns zero for `Tw` and NACENpy returns `NaN`. This leaves 75 paired finite values each for `Tr` and `Tw`, and 76 for each other metric.

For **2PTC**, removing the spurious interchain edge leaves `E:245:ASN` with one neighbor. R gives it `Tr = 0` and `Tw = 0.327628`. NACENpy gives `NaN` for both. Among the 278 shared residues, 277 have paired finite values for `Tr` and `Tw`, and all 278 have them for the other six metrics. The largest betweenness change occurs at `E:226:GLY` (240.001 in R, 1,314.503 in NACENpy). The minimum degree changes from 2 to 1, which changes the graph-wide scaling of `Kw` even for some residues whose own degree is unchanged.

## Contact-energy tables

NACENpy uses the six environment-dependent tables in Zhang and Kim’s Figure 1 (1,830 printed values). A denotes helix, B strand, and C coil. The table below lists every cell where the original R package’s `EnergyParameters.rda` differs from the published figure. In AA and BB the reverse entry in R already has the printed value. The mixed tables retain the environment of each residue. All 400 cells in AC agree with the figure. [Zhang and Kim (2000)](https://doi.org/10.1073/pnas.040573597) · [NACENpy energy tables](../data/)

| Matrix | Row residue | Column residue | Original R (RT) | Zhang–Kim / NACENpy (RT) |
| --- | --- | --- | ---: | ---: |
| AA | ARG | PHE | −0.29 | −0.39 |
| AA | ASN | PRO | +0.39 | +0.59 |
| AA | GLU | TYR | −0.21 | −0.12 |
| AA | GLY | CYS | −2.53 | −2.35 |
| AA | GLY | ILE | −2.51 | −2.15 |
| AA | PHE | VAL | −2.93 | −2.39 |
| AB | ALA | MET | −0.91 | −0.90 |
| AB | ALA | THR | −0.40 | −0.04 |
| AB | GLY | ALA | −0.42 | −0.40 |
| BB | MET | THR | −1.04 | −1.40 |
| BB | PRO | ILE | +1.59 | −1.59 |
| BB | TRP | LEU | −2.93 | −2.83 |
| BC | ALA | VAL | −1.15 | −1.55 |
| BC | MET | LEU | −1.22 | −1.12 |
| CC | CYS | CYS | −2.47 | −2.42 |

Of these 15 corrections, only BB[PRO, ILE] changes sign. In a two-chain check with β-PRO and β-ILE 5 Å apart, NACENpy gives −1.59 RT and one contact in either input order.

## Runtime

We measured wall time from reading the local PDB through DSSP and graph construction to return of the edge list and all eight metrics. The equivalent call in the current NACENpy API is `NACEN(path, weight_type="Polarity").analyze()`. R ran `NACENConstructor()` with polarity weights and plotting disabled, followed by `NACENAnalyzer()`. The interval excludes interpreter startup, package imports, downloads, and plotting.

| Structure | NACENpy median [Q1–Q3], s | Original R median [Q1–Q3], s | Ratio of medians (R / NACENpy) |
| --- | ---: | ---: | ---: |
| 1UBQ | 1.740 [1.736–1.746] | 1.881 [1.861–1.898] | 1.08× |
| 2PTC | 1.936 [1.920–1.945] | 2.078 [2.065–2.087] | 1.07× |

The timings are from 12 measured runs per structure and implementation on an Intel Core i5-13600KF workstation running Windows build 26200. Four sessions ran sequentially (Python, R, R, Python). Each warmed up once per structure, then timed six runs per structure, alternating which PDB ran first. The benchmark used NACENpy 0.6.0 with Python 3.13.0, Biopython 1.85, and NetworkX 3.6.1. The R timing includes the Windows adapter that supplies a PDB header and requests DSSP text output for bio3d.
