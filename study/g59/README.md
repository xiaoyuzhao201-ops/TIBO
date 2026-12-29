# G59 · 旧版相同四叶的变化来自哪一步

2026-12-27 UTC · `g20261227.59` · [事前方案](../../docs/research/186-old-kew-protocol.md) · [G58](../g58/README.md) · [逐号判读](results/grades.tsv)

**在两份 *Maundia* 和两个 Kew 版次都能比较的 135 个四叶中，4 个在跨版时改变方向。同树换样时 135 个方向都保持。** 其中两个跨版变化落在同一编号。四叶共享材料和树，不能把 135 当成独立重复数。2.1 缺少原参照，无法把两份材料在两版上的效应分开估计。

## 三个相互关联的条件

按 G58 的 `i10-n00092/I`，依次取 L、R、e、C。A 表示 L 与 R 成对，B 表示 L 与 e 成对，C 表示 L 与第四臂成对，U 保留未解。`e` 在这里专指 `tbm014287`，只按 OneKP 的 BYQM 代码相接。Z24、Chen 的原待测运行没有在旧清单上复现。样本、运行、代码三者分开登记。

- x2 为 Kew 2.1 的 ERR4180185，x3 为 Kew 3.0 的同一运行。
- s3 为 Kew 3.0 的 SRR18139173。两份材料的登记出处见 [G32 的来源核查](../maundia/README.md)。
- R 限 G10 原有 44–67 中经两版共同登记的 48、50、51、52，C 限 37–42 中的 41。原 Kew 1.1 的 x1 只有 41，整侧 R 缺席。`-` 表示缺臂，`.` 表示对应版本未有这棵树的文件。共 353 个原编号，另以位置 −1 单列总树。[登记与树](counts/locations.tsv.gz)给出文件摘要和四叶投影前的保留叶，投影代号见[原末端](counts/occurrences.tsv.gz)。
- 零起偶、奇按 [G36 原编号顺序](../maundia/loci.tsv)区分，按 Gene_ID 联结。每号的分母含 U，先取本号方向份额，再对可测编号等权平均。全表和两半都要求至少两个编号，任撤一号后同一方向仍严格过半才通过。精确值见[均值和最小值](results/details.tsv.gz)。

| 要求同时实见 | 编号数 | 四叶数 | 不同方向 | 分半判读 |
|---|---:|---:|---:|---|
| x1 | 0 | 0 | 无比较 | 缺测 |
| x2 | 44 | 163 | 无比较 | C |
| x3 | 42 | 155 | 无比较 | C |
| s3 | 134 | 498 | 无比较 | C |
| x2、x3 | 37 | 135 | 4 | 两列均 C |
| x3、s3 | 42 | 155 | 0 | 两列均 C |
| x2、s3 | 43 | 158 | 8 | 两列均 C |
| x2、x3、s3 | 37 | 135 | 4 | 三列均 C |

在三列共同实见范围内，三列的 C 均值恰为 143/148，任撤一号的最小均值均为 139/144。偶半 20 号、奇半 17 号的对应最小均值分别是 75/76、15/16。**均值相同仍有具体四叶不同**。按 x2、x3、s3 排列，CCC 129，BBB 2，BAA 2，BCC 和 CBB 各 1。其余 59 项均为 0。[逐号表](counts/ledger.tsv.gz)中 5958 的 48 为 CBB，6498 的 51、52 各为 BAA，6532 的 50 为 BCC。未见变化后又回到原方向的情形。三版总树另列，x2、x3、s3 的 4 项均为 CCC。详见[全体联合表](results/joint.tsv.gz)和[逐项非零表](results/transitions.tsv.gz)。

去掉任一 R 仍有 37 号可测，分别剩 103、101、101、100 个四叶，跨版变化各剩 3 个，三列仍过 C。**单撤 41 即失去整道题**。G58 的 Kew 3.0 宽域四叶来自 10 份 R、3 份 C，原范围较宽，两次分析的计数不能相加。另两道题 `00114/I`、`00124/O` 都需要 G10 的 59–67，1.1、2.1 全缺。即使单列 2.1 的 *Phyllospadix iwatensis* ERR2109151，该缺口仍在。[直接查全 G28 单位的来源](counts/scope.tsv.gz)也未找到缺臂。同名 *Stuckenia pectinata* 的 ERR7599787、*Potamogeton wrightii* 的 ERR4180210 均不能补入。见[逐号可测性](results/arm_check.tsv.gz)。

## 原件与版次

原树和登记来自 Royal Botanic Gardens, Kew，CC BY 4.0。[Kew 版次说明](https://treeoflife.kew.org/release-history)指明 1.1 更新 1.0 的基因名，2.1 更新 2.0 的元数据等。1.0 与 1.1 的运行表、总树相同，0.1 只查登记，2.0 只核更新关系。这里按版号写 2.1、3.0，官网日期分别为 2023 年 5 月、4 月。方向差异不表示生物演变的时间先后。2.1 更正的 41 项中，37 项接入 G36，均不进入本题的 R、C 或新增材料，排除前后各格完全相同。

旧表中 ERR2109151 的[3.0 删除表](https://sftp.kew.org/pub/paftol/releases/3.0/deleted_sequences.txt)去表头第 518 行将原因记作 `Overrepresented_genus`，[4.0 删除表](https://sftp.kew.org/pub/paftol/releases/4.0/deleted_sequences.txt)第 2758 行为 `Other`。两份均将删除版记作 3.0。保留[两次原载](counts/deletions.tsv.gz)，不推定确切的材料替换动机。

## 复算

`D` 放 [25 个原件](counts/files.tsv.gz)，按 path 命名。[早期逐号清单](../g36/originals.tsv)列出 698 个文件和摘要，放在 `O`，命名如 `2.1-4471.tree`。独立程序另读 Kew 3.0 原树目录 `K`，参照[逐号摘要与相对路径](../kew3/numeric/ledger.tsv)。默认只核对已有快照，生成另本可传新目录 `--out`。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.historical --scope triple --locus 6498
"$P" -SB -m tibo.historical --scope release --drop 41
"$P" -SB -m tibo.historical --identifier ERR2109151
"$P" -SB -m tibo.historical --verify
"$P" -SB -m tibo.historical_counts --records "$D" --early "$O"
"$P" -SB -m tibo.historical_results
"$P" -ISB study/g59/independent/check.py --records "$D" --early "$O" --kew3 "$K"
"$P" -SB -m unittest tests.test_historical
```

主程序按无根边分割判读，以 G32 数字树重核 G58 的 354 行。独立程序按完整原树的祖先路径比较四点距离和，逐一去掉每个可测编号重算。1,054 棵已有文件的树、8,100 条目标末端检查、1,416 行四列、78 组判读、234 组精确份额、3,072 个联合格、2,009 个逐号非零格均核同。未下载序列，未改动 G10、G36、G54、G57、G58 的判读。
