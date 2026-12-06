# Residue metric definitions

`net.analyze()["NetP"]` returns one row per residue and writes the same eight metrics to `net.graph.nodes[residue_id]`. For example, `net.graph.nodes["A:48:LYS"]["B"]` gives the betweenness of Lys48 in chain A after analysis.

## Network metrics

The graph is undirected. Each backbone or contact edge counts as one step, including when an edge has both flags. For residue $i$, let $N_i$ be its set of neighbors, $t_i$ the number of triangles containing it, and $R_i$ its connected component. Let $n$ be the total number of residues and $d_{ij}$ the shortest-path length between two connected residues.

For betweenness, $P_i$ contains each unordered pair of mutually reachable residues $s,t$ other than $i$ once. The count $\sigma_{st}$ includes all shortest paths between $s$ and $t$, and $\sigma_{st}(i)$ counts those that pass through $i$.

| Output | Name | Definition for residue $i$ |
| --- | --- | --- |
| `K` | Degree | $K_i=\lvert N_i\rvert$ |
| `B` | Betweenness centrality | $B_i=\displaystyle\sum_{(s,t)\in P_i}\frac{\sigma_{st}(i)}{\sigma_{st}}$ |
| `C` | Closeness centrality | $C_i=\displaystyle\frac{1}{\sum_{j\in R_i}d_{ij}+n(n-\lvert R_i\rvert)}$ |
| `Tr` | Local clustering coefficient | $\mathrm{Tr}_i=\displaystyle\frac{2t_i}{K_i(K_i-1)}$ for $K_i\ge 2$ |

Betweenness is the unnormalized count of shortest-path fractions. In the closeness denominator, each unreachable residue contributes $n$ steps. A single-node graph has `C = NaN`. Residues with fewer than two neighbors have `Tr = NaN`.

## Node-weighted metrics

Let $w_i$ be the residue's `node_weight`. For any raw metric $x$, min–max scaling uses all retained residues across all chains. Let $\tilde{x}_j$ equal $x_j$ at observed values and zero at missing values.

$$
S(x)_i=\frac{x_i-\min_j\tilde{x}_j}{\max_j\tilde{x}_j-\min_j\tilde{x}_j}
$$

The numerator uses the original $x_i$. A missing value stays `NaN` at that residue. If the denominator is zero, every scaled value is `NaN`.

| Output | Name | Definition for residue $i$ |
| --- | --- | --- |
| `Kw` | Node-weighted degree | $K_{w,i}=w_i\,S(K)_i$ |
| `Bw` | Node-weighted betweenness | $B_{w,i}=w_i\,S(B)_i$ |
| `Cw` | Node-weighted closeness | $C_{w,i}=w_i\,S(C)_i$ |
| `Tw` | Node-weighted complement of local clustering | $T_{w,i}=w_i\,[1-S(\mathrm{Tr})_i]$ |

For `Tw`, the complement is taken after scaling. At a given weight, a less clustered neighborhood therefore gives a higher `Tw` when both values are defined. In 1UBQ, terminal Gly76 has one neighbor, so `Tr` and `Tw` are both `NaN`.

## Residue weights

| `weight_type` | Value of $w_i$ |
| --- | --- |
| `"SAS"` (default) | $1-S(a)_i$, where $a_i$ is the DSSP solvent-accessible area divided by the reference area for that amino acid (`CHOC760101`). |
| `"Mass"` | Scaled molecular weight (`FASG760101`). |
| `"Hydrophobicity"` | Scaled hydrophobicity (`SWER830101`). |
| `"Polarity"` | Scaled polarizability (`CHAM820101`). |
| `"none"` | $1$ for every residue. |
| `"others"` | The value in the first column of `weight_file`, a TSV with a header and one row per residue in `list(net.graph)` order. Custom weights are used directly. |

The three scaled amino acid properties use the same $S$ defined above. A missing node weight propagates to that residue's four weighted metrics. [Property tables](../data/aaindex.csv) · [Implementation](../nacen.py)
