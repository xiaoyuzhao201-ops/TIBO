# G106　同一块内换四份兰科材料，哪一票发生了变化

2026-12-29 UTC · g20261229.106 · [登记](../../docs/research/238-conflict-orchid-protocol.md) · [G85 原取样](../g85/README.md) · [G103 方案](../g103/README.md)

**四种处理、两个节点、三份替换材料，共 24 对同参照比较，改变的三票组合均为零。** 原来各自取可测范围时，08415 只有 tbm008561 的 I 稳健为 C。把四份材料都限到共同的 36 个编号，四份都过 C。观察范围足以造成这处判读差异。共享树和参照使它们不能作为四次独立复现。

## 有几份不同来源的材料

按 [G67](../g67/counts/materials.tsv) 原运行号在 ENA 核对运行、实验、样本和项目，[登记摘录](evidence/materials.tsv) 的 sample 为档案样本号，G67 同名字段为 Z24 表内代码。四个 BioSample、四个种、三个项目。未见这四个样本的属性名包含 voucher，不能核到四张具体标本。项目不同也不能保证操作、实验室或统计独立。

| 记录 | 物种 | 档案样本 | 项目 |
|---|---|---|---|
| tbm008561 | *Neottia nidus-avis* | [SAMN14944128](https://www.ebi.ac.uk/ena/browser/view/SRS6673357) | PRJNA633477 |
| tbm006320 | *Cephalanthera damasonium* | [SAMN08949884](https://www.ebi.ac.uk/ena/browser/view/SRS3192771) | PRJNA450088 |
| tbm006383 | *Epipactis purpurata* | [SAMN08949894](https://www.ebi.ac.uk/ena/browser/view/SRS3192764) | PRJNA450088 |
| tbm006456 | *Limodorum abortivum* | [SAMN16486136](https://www.ebi.ac.uk/ena/browser/view/SRS7542706) | PRJNA670210 |

中间两份的采集日期分别为 2016-06-06 和 2016-08-04，归在[同一项目](https://www.ebi.ac.uk/ena/browser/view/PRJNA450088)，项目关联[同一论文](https://pubmed.ncbi.nlm.nih.gov/30735596/)。四份在本题中都来自 Z24 树的重分析。08258 只有 L 8110、C 8113，08415 只有 L 8082、C 8083，无法在同一节点组成两套不复用参照的五叶观测。[参照编号](counts/arms.tsv)

## 换样和换范围分开看

下表取 Z24 原处理。每次保持节点、编号、L、R、C 与外侧 d 不变，只换 e。配对均为 tbm008561 与表中记录。I、左 O、右 O 按 G85 原序分半及全体任撤一号后严格过半判读，未解计入分母，点为未过。三个字母表示三道题各自结果。所有下列比较的同一五叶联合 BCC、CCC 都未过线。

| 节点 | 共同范围 | 可测编号 | 同参照次数 | 换前、换后各题 |
|---|---|---:|---:|---|
| 08258 | tbm006320 | 37 | 551,524 | · C C |
| 08258 | tbm006383 | 36 | 533,696 | · C C |
| 08258 | tbm006456 | 40 | 594,474 | B C C |
| 08258 | 四份同时 | 20 | 291,666 | · · C |
| 08415 | tbm006320 | 56 | 419,108 | C C C |
| 08415 | tbm006383 | 59 | 441,412 | C C C |
| 08415 | tbm006456 | 73 | 539,629 | C C C |
| 08415 | 四份同时 | 36 | 270,430 | C C C |

见[逐题表](results/profiles.tsv.gz)，native 为各自范围，pair 限两份，four 限四份。G85 原 O 合并内侧，original_O 不能替代分开的 left、right。08258 四份共同的 I 方向 B 下界恰为 1/2，左 O 的 C 约 42.61%。08415 四份共同的 I 下界为 10/17，但同五叶联合 CCC 仅约 47.18%。[逐对变动](results/changes.tsv) 的 cells 由前后三票拼成。四份范围与两份范围重叠，同树不同 d 也可能共用内部边。

## 直接投票与登记绑定

保持 [G88](../g88/README.md) 共同要求，单独考查该块参与相撞的 13 条要求。只留 tbm008561 的这些直接票，两个节点都同时有纳入和排除，仍冲突。去掉它，保留其余三份或其中任一份，均余 11 条相容要求，两处都只要求排除，与 G103 的 OO 相容。见[条件表](results/conditions.tsv)，IO 在 at_08258 或 at_08415 单列里指同处兼有两种要求，compatible 按两个节点顺序写。该检验以原有极大方案和登记绑定为前提。不能用其他种替 *Neottia* 判断真实位置，不能据此判定应删哪一份。

## 复算

T 指 [G24 数字树](../topologies/README.md) data 目录。E 存放[来源表](evidence/sources.tsv) 15 份响应，各以 accession.xml 命名。只用 ENA 登记元数据，不含原响应、坐标或联系方式。遵循 [EMBL-EBI 条款](https://www.ebi.ac.uk/about/terms-of-use/)和[原项目说明](../../NOTICE.md)。第三、五、六条命令可只用仓库。独立图距离核对了 14,141,740 个参照组合，含各版本复用及只有部分 e 可测的组合。

```sh
.venv/bin/python -SB -m tibo.orchid_evidence --ena "$E"
.venv/bin/python -SB -m tibo.orchid_counts --trees "$T"
.venv/bin/python -SB -m tibo.orchid_comparison
.venv/bin/python -SB -m study.g106.independent.trees --trees "$T"
.venv/bin/python -SB -m study.g106.independent.check
.venv/bin/python -SB -m unittest tests.test_orchid_comparison
```

[原计数](counts/observed.tsv.gz) 按节点与面板、position、R 查。counts 依次为 tbm008561、tbm006320、tbm006383、tbm006456 的三票，--- 为缺测，U 为未解，等号后是该组 d 数。共同范围的零变化来自全票逐项核对，不能视为缺测。
