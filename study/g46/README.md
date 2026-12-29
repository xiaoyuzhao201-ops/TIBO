# G46　哪些新增组依赖某项研究提出的成员要求

2026-12-27 UTC　`g20261227.46`　[方案 171](../../docs/research/171-study-removal-protocol.md) · [288 项比较](results/summary.tsv) · [逐组恢复表](results/recovery.tsv.gz) · [结果摘要校验](results/manifest.tsv)

保留原取样、登记、锚点、位点顺序、G28 可选块和 G37 的保留决策，只改变哪些研究可以提出 G40 阶段的成员要求。**在 G40 工作层暂缓冲突后新增的 174 组中，只有 3 组在任去一个研究的要求时均保持相同成员。严格层新增 387 组中这样的有 4 组。** 早期建树和登记仍使用原资料，不能据此估算某项研究对整个项目的贡献。

## 哪些研究单独就能确定一组

Z24、OneKP、Chen 分别用 1、2、4 表示。组合取位权之和，0 无新增要求，7 全开。例如 3 保留前两项，5 保留 Z24 和 Chen。每个目标按能唯一给出全开时同一完整成员的极小组合分类。极小组合均已在原全图验证。原唯一组另计。

| 最少需要的研究 | G40 工作层暂缓 | G40 严格层全硬 |
| --- | ---: | ---: |
| Z24 | 152 | 360 |
| OneKP | 0 | 4 |
| Chen | 2 | 5 |
| Z24 与 OneKP 同时 | 17 | 11 |
| Z24 与 Chen 同时 | 0 | 3 |
| Z24、OneKP 任一 | 1 | 3 |
| Z24、Chen 任一 | 2 | 1 |

六个面板中均未发现必须三项齐全的组，也未发现三项中随便保留一项都能恢复的组。工作层任去一项仍可恢复的始终有 3 组，严格层 OneKP 去收缩时有 6 组，其他处理各 4 组。组的多重来源不代表材料独立。

工作层六面板中，每个含 Z24 的组合在全硬条件均无解，合计 24 项。每项均另报暂缓当次冲突双方及始终屏蔽全开冲突双方两种处理。96 对结果的实施要求和所有变量都相同。未见原来多解的目标因只保留一部分要求反而唯一，也未见完整成员变为另一个唯一集合。[例外表](results/exceptions.tsv.gz)仍保留表头。该结果是逐项检查所得，若两个相互冲突的要求来自不同研究，暂缓规则可能给出不同结果，合成测试包含这种情况。工作层全硬在全开时无解，不能把部分组合的结果与一个空基数比较。

## 两个关键分支

[固定 362 个单位的结果](results/focus.tsv)只采用已经确定完整成员的组。264 个可行条件均存在一份全树解实现该取样。仅保留唯一组后，最近共同祖先包含其他 21,643 个单位。因此比较的是取样诱导树，并未把这 362 份定为完整自然分支。各树都落在 [G45 分支子集](../g45/results/branches.tsv)内。按狭义海生原码、根为 0、进退等代价，六面板严格层的结果如下。

| 启用研究的组合 | i10-n00092 | i10-n00124 | 最少代价 | 进入、退出 |
| --- | --- | --- | ---: | --- |
| 0、2 | 无新增枝 | 无新增枝 | 17 | 2、15 |
| 1、3、4、6 | 有 | 无新增枝 | 12 | 2、10 |
| 5、7 | 有 | 有 | 5 | 2、3 |

工作层所有可行条件在此口径均为 2 进、3 退。两层合计 12 种实际诱导树，既核对 G45 的全部同分向量，又从 [Chen 补表](../marine_inputs/README.md) 的原编码逐树重算。G45 的 branch_mask 是分支集合编号，与本项表示研究组合的 mask 分开。

- 严格层 i10-n00124 的两个可选块须分别排除。b4fda7ac4cfa051839859 由 Z24 的 tbm000134 触发，登记号 ERR4180097。bf430eb8c12bb25a37187 由 Chen 的 tbm014217–220 触发。tbm014217 与前者同名，但项目目录的来源号为空，不能据此断定是否取自同一材料。
- 严格层 i10-n00092 的 b71926ba5ab2ff614e9e9 由 I 纳入要求确定。Z24 的 tbm005315 与 Chen 的 tbm014186 都标为 ERR2040705，同属 tbuc985947af1fd7e8e7b8a。Chen 的 tbm014187 另标 SRR3289754，同样满足条件。两项研究各自可以触发要求，共用的运行不能重复当作独立来源。

[关键材料定位](results/key_profiles.tsv)和[逐位点整数](results/key_counts.tsv.gz)共 44 份判读、31,408 格，含全部可测和缺区。按 profile 相连，用 Z24、OneKP、Chen 各自原顺序和从零起算的奇偶，分别重算全体和两半的任撤一稳健性。U 保留在分母，缺区不投票，至少两个编号且任撤一后仍严格过半。O 只有 B 或 C 才能触发排除，I 同理触发纳入。不得跨材料、研究或两半拼接方向。

## 要求、材料和解如何关联

1. [来源程序](../../tibo/study_removal_sources.py)从已冻结的 [G40 判读](../g40/scores/profiles.tsv.gz)和 [G41 替换判读](../g41/scores/profiles.tsv.gz)重新聚合每个处理，核对全开时的全部块。[要求表](results/requests.tsv.gz)以 node、block、action 为键。working 与 strict 标记该目标和块在各层是否可选。g40 及五项替换列是可直接触发此要求的研究位权。只要与本次 mask 有任一位相交就触发。其后 8 列为该研究在 G40 或 G41 原 profiles.tsv.gz 中从零开始的行序号，不计表头，保留同块多份材料。非关键目标从原归档判读重聚，未在此重新计算所有位点四叶。
2. [样本](results/materials.tsv.gz)由原记录号连到[配对登记](../voucher2/incidence.tsv.gz)与[目录](../../site/data/catalog.json.gz)的来源号。[逐对复用](results/reuse.tsv.gz)区分原记录、同一 G27 单位、literal 及 expanded 的登记标记交集、目录第 10 列按逗号、分号和空白拆分后的非空标识交集。字段从零起。标识空缺或不同无法证明来源彼此独立。[分层统计](results/coverage.tsv)中 G40 工作、严格层有 109 和 210 条要求来自两项研究，每条至少有一对触发记录落在同一单位。原记录号均不同，目录来源号相交的分别为 3 和 6 条。相同要求可在两层出现，合并按三元键去重，G40 有 68,023 条，其中 260 条由两项研究触发。
3. [原目标](results/targets.tsv.gz)分列 G28 结论及 G37 是否收起。原无解未补，原唯一保持锁定。每一可行项的所有新增唯一组可由[恢复表](results/recovery.tsv.gz)按 panel、layer、policy、masks 重建。status 为 full 表示全开时也有该完整成员，unavailable 表示全开无解。minimal 给出包含极小的组合，necessary 是这些组合的按位交，alone 列单研究可行者。any_single 表示任一单研究都够，drop_any 表示任去一项均保持，all_required 表示只有 7 才能恢复。其余保留且可行的原多解目标继续多解。
4. [冲突表](results/conflicts.tsv.gz)保留两端和相遇位置，[暂缓表](results/deferred.tsv.gz)标记每次实际屏蔽的原要求。[对照](results/contrast.tsv)、[整树证据](results/evidence.tsv.gz)和[与全开比较](results/compare.tsv)以研究组合及策略区分。无解没有树和成员签名，组数留空。变量、成员及树摘要同 [G44](../g44/README.md)。
5. [逐变量](results/variables.tsv.gz)存每项处理在全图可延拓的两种取值。短横表示始终自由。I 或 O 后的数字是独立施加时能迫使纳入或排除的研究位权。与当前 mask 有共同位则固定为该方向，否则自由。本简写只适用于可行行。逐格与 264 个可行全图解对照后才采用。程序还检查每层、每组合动态暂缓与冻结暂缓没有差别。若新材料使此条件失效，须另存逐组合值。
6. [逐组直接要求](results/direct.tsv.gz)覆盖所有曾新唯一的目标及其每个原变量。[传递见证](results/paths.tsv.gz)按研究列出一条从原始要求到该强制值的最短路径。0 步为直接要求，其他通过祖先、子组、互斥或段序传递。按 source_node、source_block、source_action 回到要求表。20,226 个见证中 867 个至少传递一步。每条路径是足以解释该值的一项依据，不保证是唯一依据。

## 复算

从库根执行。默认逐表核对 [20 张表的摘要](results/manifest.tsv)，可另给 `--out /path/to/empty`。第一条使用已归档的位点整数和 G45 同分表，不重新读取原始性状。第二条另从两套完整整数目录重取关键两枝，核对块摘要、位置和列号，并直接用 Chen 原件重算性状。程序不联网，不重发 Chen 原表，使用限制见[输入说明](../marine_inputs/README.md)和 [NOTICE](../../NOTICE.md)。

```sh
python3 -SB -m tibo.study_removal_results --independent study/g46/independent
python3 -SB -m tibo.study_removal_results --independent study/g46/independent --cells /path/to/cells --alternates /path/to/alternates --chen /path/to/msac079_supplementary_data.zip
python3 -IB study/g46/independent/check.py
python3 -SB -m unittest tests.test_study_removal
```

[另一种算法](independent/check.py)从原 G40 蕴含图复核全部 288 行的要求、冲突、变量和组签名，两套结果逐项一致。二者都依赖同一批原资料。
