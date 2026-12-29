# G39 · 泽泻目这 301 个锚点可以和哪些材料一起成组

2026-12-27 UTC　`g20261227.39`　[登记方案 161](../../docs/research/161-optional-members-protocol.md) · [结果与推导](../../docs/research/163-optional-results.md) · [逐份证据](results/members.tsv) · [独立复核](independent/README.md)

**[G29](../g29/README.md) 所用的 362 个单位仍然可选。两层都还允许其他成员组合。** 对 [G37](../g37/README.md) 保留的 `i10-n00065` 单独检查，低界是 301 个锚点连同已固定的 61 个补入单位，合计 576 条原始记录。在 [G28](../g28/README.md) 的 18 树共同约束上加核位点条件，原来的两条高界各自缩小。这里的单位可能连接不同研究的记录，不能按物种数或独立取样数解释。

| 层次 | G28 单位范围 | 直接排除 | 仅随块排除 | 剩余可选单位 / 块 | 新单位范围 | 组合数 |
| --- | --- | ---: | ---: | --- | --- | ---: |
| 工作 | 362–453 | 85 | 0 | 6 / 6 | 362–368 | 64 |
| 严格 | 362–510 | 137 | 1 | 10 / 9 | 362–372 | 512 |

[八组边界](results/bounds.tsv)均未遇到强制纳入或块内冲突。只用全体稳健、暂缓冲突两种条件均未改变主判。以上是单组结果，**能否与其他组的要求同时成立须另查 G40**。不改写 G29 的性状、祖先或历史数值。

## 复查两份不同的材料

```sh
python3 -SB -m tibo.optional_query
python3 -SB -m tibo.optional_query tbm008243 --panel z24-loci --locus 5428
python3 -SB -m tibo.optional_query tbm014650 --panel onekp-loci --question I
```

- `tbm008243` 是 Z24 主 O 中唯一未定的单位。157 个有值编号中，B 的等权均值约 48.87%，去掉 B 占比最高的 5428 后约 48.54%。偶数半过线，奇数半没有过线。不能把 B、C 的票合起来排除它。
- `tbm014650` 是 OneKP 549 号。原 I 缺 R，O 有 323 个可测编号但未定。它只出现在严格层的可选集合内，与另三个有 Z24 直接排除依据的单位同属不可拆块 `ba35584fd9836dd577c30`。由此随块排除。查询结果里的 `direct` 与 `block_status` 可分别核对。
- 传入 `tbm` 或 `tbu` 可查同一单位。加 `--window joint` 限于 O、I 同时可测的编号，`--subset even` 或 `--subset odd` 只读一半。按单个位点查整数时用原范围和该研究自己的编号。研究内无此单位为 `not_registered`，有单位但无可测编号为 `missing`。实测四叶未解的 U 保留在分母。

## 边界依据和对照

[四区和近外侧](counts/zones.tsv.gz)取自 G10 原子支与 G27 的登记。O 检验纳入所需的分割，I 检验排除所需的分割。O 的 B 或 C 可提出排除要求，I 的 B 或 C 可提出纳入要求。A 只与相应必要条件相符。各研究分开计，每编号先归一、再等权。全体和两个原序分半均至少有两个编号，任撤一个仍严格过半且三次都指向同一方向，才产生主要求。

- Z24 主 O 的 138 份中，84 份 B、53 份 C、1 份未定。I 的 138 份均 A。把 D 限在最近可用外侧、只比完整运行集合相同的锚点、限在 O 与 I 都能测的编号或切换另三种 Z24 处理，原 O 全体判读均未改变。
- OneKP 主 O 共 24 份，均未定。仅留 579、仅留 584 或改近外侧仍均未定。原 I 都缺 R，原 O 与 I 的共同编号为空。以 579、584 替代原两子侧的投影 I 仅作对照。Chen 的 91 份登记均已在低界内，没有一份可选单位供检验。
- [3,772 行对照](results/contrasts.tsv.gz)按造成硬要求的单位列全其他问题和处理。没有一个实测方向构成相反的纳入要求。Z24 与 OneKP 重叠 14 份，未折叠 OneKP 的 O 在这些单位上也全为 C。各项对照复用编号、树和记录，不能相加当作独立证据。

### 事后检查 · OneKP 为什么都未定

[410 对树](onekp/splits.tsv)的叶号逐一相同，主树的全部非平凡无根分割都在未折叠树中。合计少 133,919 次分割出现，未见新增。[7,384 对有票记录](onekp/changes.tsv.gz)中 4,901 对 U 增多。[24 份材料](onekp/limits.tsv)的主 O 未解等权比例均超过一半。即使把所有已解方向合计作为任一方向的上界，任撤一后的最小值也仅为 26.19%–48.65%。所以本面板的分辨率已经不足以满足门槛，无须假定实测方向彼此对立。

未折叠处理 O 有 4 份 B、20 份 C，均通过全体与两个分半。若[只替换 OneKP 的处理](onekp/sensitivity.tsv)，两层分别都剩 362–363 份、2 种表达。这项事后条件不进入主结果，也不能据此判定哪种处理更符合真实历史。

## 复算及资料

用 Python 3.11 或以上和 C++17，从仓库根目录执行。T 指向 [G24 数字树包](../topologies/README.md) 的 data 目录。默认核查已有文件，`--out` 仅允许创建新目录。只校验内置整数及其投影时第一条可省略 `--trees "$T"`。不带树路径的复核不能检验原树拓扑。

```sh
python3 -SB -m tibo.optional_counts --trees "$T"
python3 -SB -m tibo.optional_scores
python3 -SB -m tibo.optional_contractions --trees "$T"
python3 -SB -m unittest discover -s tests -p 'test_optional_members.py' -v
```

[主程序](../../tools/optional_counts.cpp)给每条边双向传递三色计数。[独立中位点法](independent/README.md)从三叶交点求和。两者对 [848,790 行](independent/cells.tsv.gz)的节点、研究、题目、单位、取样、编号、四区覆盖及四方向整数逐行相同。另核对 3,834 组判读的 11,502 个全体与分半结果、478 行成员记录及 8 行边界。[主面整数](counts/primary.tsv.gz)共 117,108 行，[主面摘要](counts/ledger.tsv)包括 Chen 两个空串。[全部处理摘要](counts/all.tsv)、[原编号顺序](counts/markers.tsv.gz)、[归一与任撤一下界](results/profiles.tsv.gz)支持复查具体判读。

来源、归档成员路径、原始方法、许可与保留范围沿用 [G24 固定输入](../topologies/README.md)和 [NOTICE](../../NOTICE.md)。包括 Board of Trustees of the Royal Botanic Gardens, Kew 的 PAFTOL 4.0、[Zuntini 等](https://doi.org/10.5281/zenodo.10778207)、[One Thousand Plant Transcriptomes Initiative](https://doi.org/10.25739/8m7t-4e85)、[Chen 等](https://doi.org/10.6084/m9.figshare.16967767.v9)。只从数值树和登记重新计算，不新增取样、不用名称补边，不核定标本和上游同源性。程序为 TIBO 原创软件，MIT。研究判读经机器交叉复核，尚待研究者审核。
