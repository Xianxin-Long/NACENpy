# NACENpy 维护约定

## 仓库与依据

[README.md](README.md) 给出了安装方法、数学定义、字段和实测对照。[NACEN/](NACEN/) 是原 R 包 0.1.0，作为行为和数据基准。Python 实现在 [src/nacen/](src/nacen/)，避免 Windows 将仓库根目录的 `nacen` 和 `NACEN` 视为同一目录。

| 修改内容 | 首先检查 |
| --- | --- |
| 坐标、DSSP、节点元数据 | `src/nacen/_structure.py`、`NACEN/R/NACENConstructor.R`、补充材料第 10 页 |
| 候选、环境选择、骨架、节点权重 | `src/nacen/_network.py`、`NACEN/R/OtherFunction.R`、`NACEN/R/NACENConstructor.R` |
| 八项指标、边表、绘图 | `src/nacen/_analysis.py`、`NACEN/R/NACEN_Analysis.R`、正文表 2 |
| 六张接触能矩阵 | `NACEN/data/EnergyParameters.rda` 与 `EnergyParameters.RData` 中名为 `EnergyParameters` 的对象 |

优先用本地 R 函数确认阈值、矩阵行列和输出顺序。正文解释科学定义，补充材料提供已发表的示例值。修改表或查表逻辑后，执行 README 的 R 校验，再测有方向差异的残基对。

## 接口与实现

- 保持 `from nacen import parsePDB, NACEN`。`parsePDB(path)` 返回 Biopython Structure；`NACEN(pdb, ...)` 使用传入对象当前的第一模型。构造完成后即可访问 `graph: networkx.Graph` 和 `contact_energy: pandas.DataFrame`。
- 节点键沿用 `chain:resno:resid`。先添加包括孤立残基在内的全部保留节点，再建立边。节点保存 `node_weight` 和 README 列出的全部 22 个 `PDBInform` 字段，保留 `PSi` 的大小写及 `chain.1/resno.1`。
- 将整个模型交给 mkdssp，用链号和完整残基 ID 连接 Cα 与 DSSP 记录。从经典 DSSP 字段读取绝对 ACC。Cα 或 DSSP 行缺失时沿用原构造器的选点条件；已保留行内无法计算的数值填 `NaN`。
- 接触候选跨越所有链。每对仅计算一次，严格比较 `Distance < residue_dis` 与 `CE < energy_threshold`。残基对输出保留所有距离候选和 1 起始索引。接触能矩阵按原标签和方向查询，异环境按 A、B、C 排序，同环境按结构顺序。
- 骨架邻接只取**同一条链**的前一保留残基。链内编号有缺口时仍遵循原包的保留顺序。跨链对由接触规则独立决定，链首或链末也可以参与。保留 `backbone/contact` 两个布尔量，重叠的边只计一次。
- `analysis()` 对当前图重新计算，通过节点属性写回 `K, B, C, Tr, Kw, Bw, Cw, Tw`，并输出 `NetP` 与 `Edgelist`。所有中心性使用无权拓扑，B 为原始介数，C 采用 README 的历史 igraph 距离和，Tw 对归一化聚类系数取补。归一化范围为整张图。
- `plot()` 使用 Fruchterman–Reingold 布局、固定首节点、可重现的 seed 及与权重成比例的节点直径。显式指定力导向方法，以覆盖 NetworkX 对较大图切换布局算法的默认行为。
- Python 注释和 docstring 使用英文。公开接口采用 Google 风格，按需使用 `Args:`、`Returns:` 与 `Attributes:`。注释解释坐标精度、原表方向或 R 兼容约定；简单赋值可直接阅读代码。减少防御性分支，按数值约定填 `NaN`，避免新增原因字段或逐残基日志。文件路径或外部程序启动错误由相应调用报告。

## 回归检查

安装项目后，在仓库根目录运行 `python -m unittest discover -s tests -v`。修改解析或 DSSP 调用时，按 README 设置 `NACEN_TEST_1VIE`、`MKDSSP`，运行包含真实坐标的端到端用例。

1. **单链对照。** 1VIE、`Polarity`、7 Å、能量阈值 0 应得到 60 节点、212 候选、151 边。按残基 ID 核对元数据、节点权重和指标。按有序候选键及无序图边键分别核对两张表，检查可计算项误差和 `NaN` 位置。
2. **复合物边界。** 保留编号重叠的两条远链，没有跨链边。另测有利的界面接触、不利但相距小于 7 Å 的链末–链首对，以及链末–链首恰好构成有利接触的情形。README 给出三个基于 1VIE 的样例及预期。
3. **数值边界。** 距离或能量恰等于阈值的对不产生接触边。`BB[PRO,ILE]` 和 `BB[ILE,PRO]` 应有相反符号。常量列的归一化结果为 `NaN`；度为 0 或 1 时 `Tr/Tw` 均为 `NaN`。断连图的 C 应包含每个不可达节点的距离贡献。
