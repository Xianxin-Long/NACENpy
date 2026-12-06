# NACENpy

用 Biopython、mkdssp 和 NetworkX 从蛋白质 PDB 结构构建残基接触能网络。每个节点代表一个残基，边来自有利的空间接触或同链骨架。**复合物按整体计算 DSSP 和空间接触，按链补骨架。** 因此 A 链末端与 B 链起点只有在满足接触规则时才会相连。

## 安装

需要 Python 3.11+ 和可执行的 `mkdssp`。以下命令克隆仓库、用 Conda 安装 DSSP 及其化学组分字典，再用 pip 安装 Python 包。发行名为 `NACENpy`，Python 导入名为 `nacen`。[DSSP 项目](https://github.com/PDB-REDO/dssp)

```sh
git clone https://github.com/Xianxin-Long/NACENpy.git
cd NACENpy
conda create -n nacen -c conda-forge python=3.12 dssp pip
conda activate nacen
python -m pip install .
mkdssp --version
```

## 运行示例

两份原始 PDB 坐标均随仓库提供。下面的结果使用 mkdssp 4.6.1、`Polarity` 节点权重和默认建图阈值。两个示例都支持 `--mkdssp` 指定可执行文件，以及 `--plot` 指定要保存的网络图。

| 示例 | 从仓库根目录运行 | 实测结果 |
| --- | --- | --- |
| 泛素单体 [1UBQ](https://www.rcsb.org/structure/1UBQ) | `python examples/monomer.py` | 76 个残基，290 对距离候选，175 条边。脚本打印 Lys48 的八项指标，其中 `K=4`、`Tr=5/6`。 |
| 胰蛋白酶–抑制剂复合物 [2PTC](https://www.rcsb.org/structure/2PTC) | `python examples/complex.py` | 278 个残基，1,140 对距离候选，747 条边。脚本列出 E、I 两链之间的全部 12 条接触，并检查链边界。 |

例如，运行 `python examples/complex.py --plot 2PTC.png` 会同时保存网络图。[单体脚本](examples/monomer.py) · [复合物脚本](examples/complex.py) · [示例坐标](examples/data/)

## 在 Python 中使用

```python
from nacen import NACEN, parsePDB

pdb = parsePDB("examples/data/2PTC.pdb")
net = NACEN(pdb, weight_type="Polarity")
results = net.analysis()

print(net.graph.number_of_nodes(), net.graph.number_of_edges())  # 278 747
print(net.graph.has_edge("E:245:ASN", "I:1:ARG"))  # False
print(net.contact_energy.head())
results["NetP"].to_csv("NetP.tsv", sep="\t", index=False, na_rep="NaN")
results["Edgelist"].to_csv("Edgelist.tsv", sep="\t", index=False)
```

`parsePDB(path)` 返回 `Bio.PDB.Structure.Structure`。也可传入已有的 Biopython 结构，包括内存中已修改的坐标。构造接口为 `NACEN(pdb, *, residue_dis=7.0, energy_threshold=0.0, weight_type="SAS", weight_file=None, mkdssp="mkdssp")`。非 PATH 安装可通过 `mkdssp` 传入程序路径。构造完成即可访问 `graph` 和 `contact_energy`，调用 `analysis()` 后八个指标写入同一张图。

## 论文、补充材料与原包

| 依据 | 在复现中解决的问题 |
| --- | --- |
| [Yan 等，2018，正文](https://doi.org/10.1021/acs.jcim.8b00146)，§2.2、表 2、§3.1 | ERCE 以残基类型和二级结构共同决定接触能，默认保留负能量接触。先计算无权拓扑，再在蛋白内做 min–max 归一化并乘残基权重。论文的六种权重包括溶剂可及性、质量、疏水性、极性、柔性和序列保守性。 |
| [补充材料](https://doi.org/10.1021/acs.jcim.8b00146.s001)，第 9–13 页 | 以 DSSP 3.0 和 1VIE 演示构造、节点权重、残基信息、网络指标及边表。1VIE 的 60 个残基和示例行可直接用于回归。 |
| [构造器](NACEN/R/NACENConstructor.R)、[接触能与归一化](NACEN/R/OtherFunction.R) | R 包 0.1.0 给出了正文之外的可执行细节，包括严格的 Cα 距离门槛、六张表的行列方向、骨架补边和 AAindex 编号。 |
| [分析与绘图](NACEN/R/NACEN_Analysis.R) | 原包还输出局部聚类系数 `Tr` 及其反向加权指标 `Tw`。这里以该函数的八项输出复现网络分析。论文中的功能残基分类是下游任务。 |

## 建图流程

1. **按残基身份对齐结构与 DSSP。** 取第一个模型，按 Bio3D 蛋白残基集合筛选，排除插入码残基，处理备用构象。普通 altloc 保留，非空 altloc 取原模型中排序最前的标识。将筛选后的蛋白快照交给 mkdssp，按链号和残基 ID 匹配 DSSP。节点要求有 ATOM Cα 和 DSSP 记录。来自不同链的相同残基号各有独立节点。
2. **列出所有距离候选。** 按保留残基的结构顺序编号，对每个无序对取一次欧氏 Cα 距离。严格要求 `Distance < residue_dis`，恰好 7 Å 在默认设置下被排除。对同链和跨链使用相同的距离规则。
3. **按环境查原表。** DSSP 的 `H → A`、`E → B`，其余状态均归 `C`，包括 `G/I/B/T/S` 和代表空白的 `X`。异类环境按 `A < B < C` 排列，先者占矩阵行，后者占列。相同环境按结构顺序取行、列。例如 `BB[PRO,ILE]=+1.59`，`BB[ILE,PRO]=−1.59`，反查会改变是否成边。残基名无对应单元时，候选的 `CE` 为 `NaN`。
4. **合并接触边和骨架边。** 在 `networkx.Graph` 中先添加全部节点。候选对满足 `CE < energy_threshold` 时得到接触边，等于阈值时不入选。再取各链在保留残基表中的相邻项作为骨架边；同链内部沿用 R 的顺序，即使编号跳号也补边。两条规则同时命中时只有一条无向边，可通过边属性 `contact` 和 `backbone` 区分来源。远距离的骨架对可以只出现在图中。

原程序通过全局行号执行 `AM[i,i+1] <- 1`，拼接 A、B 的行时产生假边。Python 将这项操作限制在各链内部。直接删除所有跨链边，或删除所有“链末—链首”对，会一并删掉符合能量标准的界面接触。

### 数据与节点权重

两个 [R 数据文件](NACEN/data/) 序列化了相同的 `EnergyParameters` 对象。[Python 数据目录](src/nacen/data/) 中的 `AA, AB, AC, BB, BC, CC.csv` 分别对应螺旋–螺旋、螺旋–折叠、螺旋–其他、折叠–折叠、折叠–其他、其他–其他。每表 20 × 20，首列为矩阵行的三字母残基名，其余列名为列残基。已用 R 回读六张 CSV，逐格核对全部 2,400 个值及行列标签。原包 `Data.R` 将 BC 的说明误写为 beta-alpha，构造器实际按 beta-coil 查表。[数据说明](NACEN/R/Data.R)

令 `N(v) = (v − min(v)) / (max(v) − min(v))`，范围取本次建图的全部保留残基。复合物在整个图上归一化。以下模式都写入节点属性 `node_weight`。

| `weight_type` | 残基权重 |
| --- | --- |
| `SAS`（默认） | `1 − N(ACC / CHOC760101)`。ACC 为 DSSP 的绝对溶剂可及面积（Å²），再按残基类型取三肽参考面积。 |
| `Mass` | `N(FASG760101)` |
| `Hydrophobicity` | `N(SWER830101)` |
| `Polarity` | `N(CHAM820101)`，对应原包所选的极化率标度。 |
| `none` | 每个节点取 1。 |
| `others` | `weight_file` 为带表头的 TSV。第一列为权重，每个保留节点一行，顺序与图一致，直接使用数值。论文的柔性或 JSD 保守性可通过此入口传入预计算权重。 |

四组常数随包提供；SAS 使用经典 DSSP 输出中的绝对 ACC。Biopython 高层 DSSP 元组的第 3 下标已经是相对 ASA，重复除以参考面积会改变结果。[AAindex 原始记录](https://www.genome.jp/ftp/db/community/aaindex/aaindex1) · [Biopython DSSP 字段](https://biopython.org/docs/latest/api/Bio.PDB.DSSP.html)

### 输出字段

| 对象 | 内容 |
| --- | --- |
| `net.graph` | 无向简单图。键为 `chain:resno:resid`，如 `A:19:PRO`；空链的字符串键使用 `NA`。每个节点带 `node_weight`。 |
| 原 `PDBInform` 属性 | Cα 记录保留 `type, eleno, elety, alt, resid, chain, resno, insert, x, y, z, o, b, segid, elesy, charge`。DSSP 记录保留 `SS, ACC, Phi, PSi, chain.1, resno.1`。坐标用 Å，角度用度。 |
| `net.contact_energy` | pandas 表，列为 `row, col, CE, ResidueFrom, ResidueTo, Distance`。索引列 `row, col` 从 1 起且 `row < col`，按 `col, row` 排列，与 R 的上三角遍历一致。通过距离筛选的正能量、零能量与负能量行均可出现。 |
| `analysis()["NetP"]` | 每个节点一行，依次为 `ID, chain, Resid, Res, K, B, C, Tr, Kw, Bw, Cw, Tw`。`Resid` 是残基序号字符串，`Res` 是三字母残基名。 |
| `analysis()["Edgelist"]` | 实际图的边表，每条边一行，`V1, V2` 为两端节点 ID。 |

可用 `nx.to_numpy_array(net.graph, nodelist=list(net.graph), weight=None, dtype=int)` 获得与 R 的 `AM` 对应的 0/1 矩阵，其中 `nx` 为 `networkx`。

## 指标与绘图

所有最短路以边数为长度。原始指标保留原量纲。节点权重仅参与最后一列的计算。

| 指标 | 定义 | 对应的加权指标 |
| --- | --- | --- |
| `K` | 邻居数 | `Kw = N(K) × node_weight` |
| `B` | 经该节点的最短路份额，按无序端点对求和，排除端点；使用未经尺度归一化的介数 | `Bw = N(B) × node_weight` |
| `C` | 到其余节点的最短路长度总和的倒数 | `Cw = N(C) × node_weight` |
| `Tr` | 邻居之间的实际边数除以 `K(K−1)/2` | `Tw = (1 − N(Tr)) × node_weight` |

跨链修复可能产生多个连通分量。原 R 函数调用 `igraph::closeness(G)`，未固定依赖版本。这里采用论文发表时期的定义，每个不可达节点对距离和贡献全图节点数。igraph 1.3 起只计可达节点；连通图上两种定义一致。在断连图上对照新版 R 时，应显式使用历史公式。[历史 igraph 定义](https://igraph.org/r/html/1.2.5/closeness.html) · [igraph 1.3 变更](https://igraph.org/2022/04/14/igraph-1.3.0-r.html)

无法计算的数值统一用 `NaN`。这包括 DSSP 的 360° 未定义二面角、度小于 2 的 `Tr`、相应的 `Tw` 和归一化分母为零的列。为保留 R 对其他行的缩放结果，缺失项以 0 参与取极值，输出时该项仍为 `NaN`。这解释了 1VIE 的两个端点为何在 Python 中得到 `Tw=NaN`，而 R 会给出有限值。

`plot()` 对少于 1,000 个节点的图运行 Fruchterman–Reingold 布局，固定首节点在原点。红色节点的直径正比于 `node_weight`；Matplotlib 的面积参数相应按权重平方缩放。`seed` 控制初始位置，返回的 Axes 可显示或保存。达到 1,000 个节点时沿用 R 的规模限制，返回 `None`。[NetworkX 布局定义](https://networkx.org/documentation/stable/reference/generated/networkx.drawing.layout.spring_layout.html)

## 可复查的验收结果

**真实复合物 2PTC。** 两版的 278 个残基、1,140 对候选及接触能逐项相同。原 R 包得到 748 条边，唯一多出的边连接相距 45.669 Å 的 `E:245:ASN` 和 `I:1:ARG`。在 R 图上只删除此边后，747 条边完全一致，八项指标在双方都有定义处的最大绝对差为 `9.10e-13`。仅 `E:245:ASN` 的 `Tw` 因缺失值策略不同：R 为 0.32762836，Python 为 `NaN`。[逐边对照](results/2PTC/edges.tsv) · [按残基 ID 对齐的八项指标](results/2PTC/residue_metrics.tsv)

用同一份 1VIE 坐标、mkdssp 4.6.1 和 `Polarity` 对照原 R 0.1.0（bio3d 2.4-5、igraph 2.1.4）。以下拆链样例只改链标识或指定坐标，均重新计算 DSSP。R 侧运行新版 mkdssp 时，为 bio3d 导出的蛋白临时文件补 PDB HEADER，并指定经典 DSSP 输出格式。[1VIE 坐标](https://www.rcsb.org/structure/1VIE)

| 输入 | 节点 | 距离候选 | 原 R 边数 → Python 边数 | 核验对象 |
| --- | ---: | ---: | ---: | --- |
| 原始 1VIE | 60 | 212 | 151 → 151 | 边集合相同，候选逐项相同。 |
| 复制 A 链为 B，沿 x 平移 100 Å | 120 | 424 | 303 → 302 | 移除 A:78:ASN–B:19:PRO，得到两个连通分量。 |
| 从残基 49 起改为 B 链 | 60 | 212 | 151 → 150 | A:48:THR–B:49:ASN 相距 3.739 Å，CE 为 +0.54，移除该边并保留 38 条真实跨链接触。 |
| 从残基 43 起改为 B 链 | 60 | 212 | 145 → 145 | A:42:ILE–B:43:VAL 相距 3.824 Å，CE 为 −0.90，保留为接触边。 |

1VIE 的 `A:24:PHE` 得到 `K=3`、`B=270`、`C=0.004048583`、`Bw=0.39083170`，可与补充材料第 11–12 页直接核对。五种内置权重在全部 60 个残基上与 R 的绝对差均小于 `1e-12`。八项指标在可计算位置的绝对差也小于 `1e-12`。

从项目根目录运行 `python -m unittest discover -s tests -v`。四个基础用例覆盖跨链误连、同链编号跳号、严格阈值、非对称矩阵、断连图指标与缺失值。要同时执行三个使用真实 mkdssp 的论文回归用例，可在 PowerShell 中下载补充材料采用的 1VIE，并执行以下命令。

```powershell
python -c "from urllib.request import urlretrieve; urlretrieve('https://files.rcsb.org/download/1VIE.pdb', '1VIE.pdb')"
$env:NACEN_TEST_1VIE = (Resolve-Path 1VIE.pdb).Path
$env:MKDSSP = (Get-Command mkdssp).Source
python -m unittest discover -s tests -v
```

用 R 的基础函数即可逐项复核能量表。两个源文件的格式不同，比较应在反序列化后进行。

```r
a <- new.env()
b <- new.env()
load("NACEN/data/EnergyParameters.rda", a)
load("NACEN/data/EnergyParameters.RData", b)
stopifnot(identical(a$EnergyParameters, b$EnergyParameters))
for (key in names(a$EnergyParameters)) {
  csv <- file.path("src/nacen/data", paste0(key, ".csv"))
  value <- as.matrix(read.csv(csv, row.names = 1, check.names = FALSE))
  stopifnot(identical(value, a$EnergyParameters[[key]]))
}
```

## 许可与署名

NACENpy 采用 **GNU GPL v2 或更高版本**（`GPL-2.0-or-later`）。原 NACEN 0.1.0 的作者为 Wenying Yan 和 Bairong Shen；本仓库提供原始 R 源和六张能量矩阵以供核对。引用 NACEN 方法时请引用 Yan 等发表于 *Journal of Chemical Information and Modeling* 的原论文（2018，58，2024–2032）。[许可证全文](LICENSE) · [原包元数据](NACEN/DESCRIPTION) · [原论文](https://doi.org/10.1021/acs.jcim.8b00146)

示例坐标来自 wwPDB 档案，按 wwPDB 的 CC0 条款提供。复用结构时可引用对应的 PDB 条目。[wwPDB 数据使用条款](https://www.wwpdb.org/about/usage-policies) · [1UBQ](https://doi.org/10.2210/pdb1UBQ/pdb) · [2PTC](https://doi.org/10.2210/pdb2PTC/pdb)
