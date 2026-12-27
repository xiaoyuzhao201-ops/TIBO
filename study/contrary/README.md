# 同一运行号下，为何两套核位点树还能指向不同的分组？

2026-12-27 UTC · [检验计划与事后补充](protocol.md) · [13 项总表](cases.tsv) · [各条件的结果](panels.tsv) · [原始计数查询](contrary.py)

**五项中，有一项能把变化定位到同一份材料在两个位点上的可见性。** 另外四项在 Z24 的四种树处理中都保持反向。把候选周围的对照材料限于最近的一支时，四项可以再测，其中三项在 Z24 端、一项在 Kew 端失去稳健多数。余下一项缺少合格近邻。可测的四项均未转为双方稳健同向。

本次沿用 G22 在共同登记上找出的 13 个分歧，检验的是 G10 中相邻四侧的关系。[G23](../g23/) 另将候选与发表分组相交来划定四区。两项设计都用遗传证据，但分区不同。这里的 13 项和 G23 的 13 项直接比较未决组分属不同名单。以下是看过旧结果后的探索，未调整原候选、通过门槛或发表树。

## 怎样判定反向

A、B 是 G10 候选的两个子支，C 是其姊妹支，D 是余下能配对的被子植物。先取两边一一对应的材料，再在每个位点取两边都可见的材料。从每侧各选一个末端，按 AB 对 CD、AC 对 BD、BC 对 AD 或未解分类。AB 支持候选。这里只比较无根四叶关系，D 不承担定根功能。

可测位点须四侧都有材料。四侧各自可见的末端数之积是该位点的分母，未解留在其中。每个位点的方向比例各占一票。至少两个可测位点，且任撤一个后同一方向的平均比例仍严格过半，才记为稳健。两研究各自稳健且方向不同称为反向。计算时对每个方向撤掉其占比最高的一个位点，用有理数判定，表中小数仅供阅读。

在 8,123 对扩展登记材料上，有 13 项得到 Kew 4.0（K4）稳健 AB、Zuntini 等 2024（Z24）稳健 AC 或 BC。收紧到 7,272 对完整运行号集合完全相同且两边均唯一的材料，五项仍可测。两边复用登记与运行，不能按独立的采集或实验计数。

| G10 编号 | 同运行 A/B/C 份数 | 可测位点 | K4 的 AB | Z24 的方向和均值 | 保持反向的半集数 | 最近 D 可用份数／限制后仍稳健的一方 |
|---|---:|---:|---:|---|---:|---|
| i10-n02083 | 11/23/1 | 22 | 0.5528 | BC 0.5307 | 0/2 | 27／Z24 |
| i10-n05702 | 1/2/2 | 293 | 0.5375 | AC 0.5047 | 1/2 | 1／K4 |
| i10-n11365 | 1/5/26 | 167 | 0.5145 | BC 0.5107 | 0/2 | 11／K4 |
| i10-n15953 | 1/1/1 | 53 | 0.6792 | AC 0.6450 | 2/2 | 0／不可测 |
| i10-n22079 | 1/1/1 | 60 | 0.5831 | BC 0.5168 | 1/2 | 1／K4 |

分半按原 353 项的行序交替取项，各半重做任撤一个的检验。未把分半当作独立的树重建。缩小 D 只取 G10 中 ABC 整组的直接姊妹支，[原来的近邻](near.tsv)有 99、2、25、1、1 份。每一项都先用**相同一批仍可测位点**保留完整 D 重算。四项能比较的结果仍全部反向，故光是删去缺少近邻的位点不足以解释变化。近邻范围同时改变 D 的身份和数量，此对照没有分开二者。每次都保留全部可选组合，D 缩到一份时尤其容易受单个记录影响。

## 分歧落在哪些材料上

### i10-n02083 的两个新增位点

在 Z24 主处理的 22 个可测位点中，BC 均值 0.530734，撤一最低 0.508388。固定可见材料，改读更早、没有折叠弱枝的树，BC 仍为 0.534678。换用早期处理的全部可见材料后，BC 降到 0.497397。只把 D 扩回仍为 0.534678。**只恢复 C 在早期树上可见的材料**就降到 0.497398。只放回叶、保留折叠的条件也失去反向。

C 仅有 *Arthrochilus lavarackianus*，K4 1099，来源表第 1660 行，对应 Z24 s29219，第 9101 行，均为 [ERR7599312](https://www.ebi.ac.uk/ena/browser/view/ERR7599312)。在位点 6295 和 6883，主处理都缺这一端。早期树上这两项才能凑齐四侧。6295 还恢复一份 A，但不恢复该 A 也足以改变结果。固定原有 22 个位点，全部早期可见叶仍给出反向。再分别只加 6295 或 6883，BC 的均值仍高于一半，撤一最低已分别降至 0.489224 和 0.497160。两项都可使判据失效，不能由此判定 C 的标本有问题或原处理删错了叶。

### 逐一撤回非单例末端

对上述五项逐一撤回 A、B、C 中撤后整侧仍有记录的每一份同运行材料。共 69 次，61 次仍反向，8 次仅 K4 稳健。没有逐个删除 D。三项有非单例可供检查。

- `i10-n02083` 的 34 次中，分别撤回 B 中 1086、1087、1088、1089、1101、1106 任一份就足以使 Z24 失去稳健 BC。六次可测位点均仍是 22 个。
- `i10-n05702` 的四次中，撤回 B 中 *Myriocladus exsertus*（3129，[ERR7621447](https://www.ebi.ac.uk/ena/browser/view/ERR7621447)）或 C 中 *Ampelocalamus actinotrichus*（3131，[SRR15852813](https://www.ebi.ac.uk/ena/browser/view/SRR15852813)）会失去 Z24 稳健 AC。只限制到删后剩下的 281 或 284 个位点，保留原有各份材料，前者仍反向，后者已失去反向。后者在 284 个位点上的 AC 均值 0.501339，撤一最低 0.499577。两种变化不能一概归于被撤材料自身。
- `i10-n11365` 的 31 次均仍反向。A 仅有 *Hieronyma alchorneoides*。此检验没有测到替换这份材料会发生什么。其 G10 平均起点未出现原分组，另两起点都有，撤一最低仅 0.500562。

### 两个 A、B、C 都只有一份的案例

`i10-n15953` 的三端依次为 *Sterigmostemum billardierei*、*S. incanum*、*Petiniotia purpurascens*，复用 [SRR24805737](https://www.ebi.ac.uk/ena/browser/view/SRR24805737)、[SRR22519557](https://www.ebi.ac.uk/ena/browser/view/SRR22519557)、[SRR22519652](https://www.ebi.ac.uk/ena/browser/view/SRR22519652)。它是唯一两半都反向的案例。同一批四叶中 105,447 对同向、213,640 对方向不同、128 对未解。唯一的近邻 D 为 K4 12287，*Microstigma deflexum*（K4 表第 12171 行），没有一一对应的严格配对。无从判断若有近邻，两半分歧是否仍存在。

`i10-n22079` 的三端依次为 *Pimenta pseudocaryophyllus*、*Myrtus communis*、*Chamguava schippii*。D 限为 K4 7462、Z24 s05524 的 *Calycolpus goetheanus* 后恰有 59 组四叶，33 对同向、23 对方向不同、3 对未解。Z24 的 BC 值从同一批 59 个位点、完整 D 的 0.525477 降为 27/59。K4 仍稳健支持 AB。

## 八项缺侧对照

收紧运行号要求后，六项各缺一侧，两项各缺两侧。每个失去的侧原来恰有一份配对。十份配对中，七份在双方使用不同运行，三份的 K4 多运行记录包含 Z24 的那一次。每对都指向同一个 ENA 样本登记。登记相同无法保证各次运行用到同一份组织。下表的恢复处理均已**放宽同运行条件**，只探查原反向多数依赖哪些记录。

| G10 编号 | 缺侧与需补回的 K4 序号 | 最小恢复后可测位点 | K4 与 Z24 |
|---|---|---:|---|
| i10-n00948 | A 482 | 231 | AB 与 BC |
| i10-n01032 | C 523 | 44 | AB 与 BC |
| i10-n01089 | C 556 | 140 | AB 与未稳健 |
| i10-n29169 | B 15110、C 15108 | 318 | AB 与 AC |
| i10-n29452 | A 15219、B 15220 | 135 | AB 与 AC |
| i10-n30655 | A 15246 | 304 | AB 与 BC |
| i10-n37069 | C 19017 | 164 | AB 与 BC |
| i10-n37320 | B 19143 | 176 | AB 与 AC |

`i10-n01089` 的 C 为 *Herbertia pulchella*。K4 的 ERR16916878 和 ERR7617942 与 Z24 的 ERR7617942 指向 [SAMEA11051422](https://www.ebi.ac.uk/ena/browser/view/SAMEA11051422)。恢复 C 后，Z24 的 AC 均值仅 0.264277。再恢复全部 D 为 0.264276。保留原同运行 D，只增补 B 中 *Thereianthus juncifolius*（K4 553 的 ERR16916882 与 Z24 的 ERR7617946 共用 [SAMEA11051426](https://www.ebi.ac.uk/ena/browser/view/SAMEA11051426) 这一个样本登记），AC 变为 0.634998，计 186 个位点。限制到原来同一批 140 个位点，AC 仍为 0.558120，撤一最低 0.554941。不依赖新增的 46 个位点也能重现稳健反向。这一比较仅定位材料组成的影响，没有互换同一末端的运行，因而不能推断差异由哪个运行造成。

## 与更大范围的结论怎样衔接

[起点表](starts.tsv)保留 G10 全取样的三个起点。13 项中 9 项通过局部条件，`11365`、`30655`、`37069` 对起点敏感，`01089` 在三个起点都没有严格多数。后者即使在共同取样时 K4 方向稳健，也不能外推到全量。对照 [G23 的逐枝结果](../g23/results/decisions.tsv.gz)，前九项的排除原因为 `original_counter`，另四项为 `local_gate`。

按完整后代集合与 [G11](../g11/decisions.tsv.gz) 对照，五个同运行案例中，`05702` 和 `15953` 通过留出阶段但在位点复核遇到反向。`02083` 和 `22079` 已在留出阶段失去资格。`11365` 没有对应的规范树分组。G11 所用外部配对与原四侧须按当时条件解读，不能把这些结果合并为五份独立反证。这里只能排查取样和处理条件，尚未分开基因树估计误差、材料鉴定、同源性判断、模型差异或生物学机制。没有据此推定误采、污染或杂交。

## 查原始证据与复算

在仓库根目录执行。仅用 Python 3.10 或更新版标准库。查询时先核对输入，重算全部汇总。可选择一个编号、三侧来源、近邻、某个处理或位点。下例最后两条分别显示 6295 的四侧计数和固定 140 个位点增补 B 的结果。

```sh
python3 -IB study/contrary/contrary.py
python3 -IB study/contrary/contrary.py --node i10-n15953
python3 -IB study/contrary/contrary.py --node i10-n01089 --members abc
python3 -IB study/contrary/contrary.py --node i10-n15953 --members near
python3 -IB study/contrary/contrary.py --node i10-n02083 --scope literal --locus 6295
python3 -IB study/contrary/contrary.py --node i10-n01089 --scope restored --panel unit_abc_old_loci
```

[逐位点交叉表](cells.tsv.gz)含 259 个条件各 353 项，共 91,427 行。每行先给可见 A、B、C、D 份数，再给同一四叶在 K4 与 Z24 的 4×4 计数，前一个代码属 K4，后一个属 Z24，`u` 为未解。每行和须等于四侧份数乘积。K4 的这批四叶均已解。`same`、`different`、`star` 依次统计已解同向、已解异向与未解。汇总共 375 行，包括由既有位点行取子集的对照。查询 `--locus` 仅适用于 259 个直接计数的条件。

- [三侧材料](arms.tsv)以 [G23 输入](../g23/inputs/)的 `left` 索引，`k_row`、`z_row` 是来源表行号，`literal` 标记完全同运行。`restored=1` 为最小恢复的十份，`registry` 仅对这十份和补充追踪的 553 给出登记。[额外可见末端](extra.tsv)仅列早期 Z24 树相对主处理新增的、K4 同时可见的 A、B、C 记录。近邻表空的 `nuclear` 仅表示无严格配对。
- `expanded` 为完整登记对，`literal` 为同运行，`restored` 从同运行补回缺侧。后者的 `unit_abc` 与 `unit_d` 分别再补齐前三侧或 D，`unit_abc_old_loci` 限于最小恢复后可测的位点。
- `main` 用 Z24 的 07 输出，`raw_common` 用 06 原树诱导出 07 输出可见叶，`cut_full` 用 07 输入，`raw_full` 用 06 原树。`raw_abc`、`raw_d`、`raw_c` 在 06 原树上只对指定侧放开叶集。`raw_old_loci` 保留主处理可测的位点，`raw_plus_编号` 再单独加入一个新增位点，仅在新增一或两项时计算。
- `near` 缩小 D，`drop_编号` 删除一份材料。`main_on_…` 保持主处理的四侧和各份材料，只用对应缩减后仍可测的位点。`k_min_reference` 指 K4 的 AB 撤一最低值，`z_min_reference` 按原 `z_reference` 方向。两列不随胜出方向切换。`pooled` 仅记合并四叶的简单过半方向，不作撤一判决。`mixed` 表示没有稳健方向，`insufficient` 表示不足两项可测。空白比例对应没有分母，G11 空编号对应没有精确重现。

按[数字树说明](../topologies/)取得并核验公开数字树包后，可从五套树的拓扑重算全部交叉表。程序逐位点定位 A、B、C 三个末端路径的交汇点，将 D 按所在方向分组，在 K4 与 Z24 之间取各方向的交集。核对收缩只会将已解变为未解，删叶在仍可见的四叶上不改变方向。原件位置和未压缩 SHA-256 见[面板清单](../topologies/sources.jsonl)。完整研究环境的 `--data` 另验原提取表、ENA 登记快照、起点和 G22 已有的 27,534 行，每行四侧份数及 16 个计数均一致。`--sources` 独立核对下列两份原始公开元数据，不访问网络。

```sh
python3 -IB study/contrary/contrary.py --trees TIBO-numeric-trees-r1/data
python3 -IB study/contrary/contrary.py --data data
python3 -IB study/contrary/contrary.py --sources /path/to/kew4 /path/to/z24
```

- 英国皇家植物园邱园，Plant and Fungal Trees of Life，[Kew Tree of Life Explorer 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt) 和 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。取[位点树](https://sftp.kew.org/pub/paftol/releases/4.0/tree/gene/)和[登记清单](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt)的名称与来源号。原清单 SHA-256 为 `972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5`。
- [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)，[Zenodo v1](https://doi.org/10.5281/zenodo.10778207)。位点树取归档 06 和 07，[Figures_tables_files.zip](https://zenodo.org/records/10778207/files/Figures_tables_files.zip) 的 SHA-256 为 `42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf`。核 `Figures_tables_files/Supplementary_Tables.xlsx` 中 `Suppl. Tab. 1` 的 A、J、U 三列，依次为标签、名称、来源号。
- K4 与 Z24 数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 节选登记字段、编号、取交集并重算。ENA 使用[登记报告](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)既有快照，只核标识。原研究与资料另依[许可与署名说明](../../NOTICE.md)。MIT 适用于本项目原创软件及软件文档。这里未再发布原表、标本凭证、采集人或序列。
