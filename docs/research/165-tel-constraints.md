# 165　把无解、条件解和成员唯一分开记入 TEL

2026-12-27 UTC，TEL 0.16.0 本地增补 [p20261227.3](../../study/tel_constraints/README.md)。原研究见[方案 161](161-optional-members-protocol.md)和 [G40 逐层结果](../../study/g40/results/summary.tsv)。同时补充[方案 162](162-tel-followup-results.md)的分项差值。未改变 G28、G37、G39 或旧版 TEL。未经外部发布或研究者最终审阅。

## 同一问题可以有两个合法答案的层次

`i10-n00065` 的 G39 单组工作层有 64 种成员表达。G40 的工作层主要求无整树解，因此这个问题在该组合上没有可报告的整层边界。暂缓全部 22 条涉冲突要求后才有整层条件解，单组边界仍为 362–368 个单位。严格层主要求相容，这道题的边界为 362–372 个单位，512 种表达。G40 的 `ways_after` 只数该目标在整层中能实现的成员集合。

另一个实例 `i10-n00069` 在 G28 严格层有 5 至 6 个单位、两种表达。G40 的严格层主要求只允许 6 个单位、10 条原始记录，标识 `tbg8a32a11d484f272c8fc5`。用 [p3 查询](../../study/tel_constraints/README.md) 时，`historicalExtension` 显示早期的多解，`followup.plan.g40` 显示指定策略下的唯一性。旧证据保持可见。

## 数据路径和判据

1. 从 [G28](../../study/g28/README.md) 复原段、不可拆块和原始组，按 [G37](../../study/g37/README.md) 选取保留目标。在工作层，123 个无解、6,241 个原唯一和 5,370 个原多解。严格层分别为 16、1,081、1,656。两层重叠后，原多解目标共 5,995 个，对应 150,352 个目标与可选单位的组合。核位点问题沿用 G10 原子支，未将后续收缩重新解释为原子支。
2. [计数索引](../../study/g40/counts/ledger.tsv.gz)共 35,970 条，包含没有本研究配对材料的空块。两种算法的整数索引和 319,462 条[逐份判读](../../study/g40/scores/profiles.tsv.gz)逐字节相同。档内复核从这些判读重建 152,733 条[块要求](../../study/g40/scores/blocks.tsv.gz)，按键逐条比对另一份独立结果。核对 G39 主问题计数摘要、各研究单位和原始编号、全体及分半判读。两个分半和全体必须在同一研究、同一问题和同一单位上稳健支持同一非 A 方向才进入 `split`。不同问题的 B 或 C 不能拼合。
3. 主要求在工作层有 19 对[冲突](../../study/g40/results/paths.tsv)，17 对牵涉排除与纳入，2 对牵涉不同子支互斥。诊断暂缓所有冲突端点，去重为 22 条。余 46,890 条条件给出 6,415 个成员唯一组，较原来增加 174 个。严格层直接使用 39,704 条主要求得到 1,468 个，增加 387 个。只要求全体稳健时，工作、严格两层分别出现 174、10 对冲突。完整的 14 条方案有 3 条不相容。
4. [重放程序](../../tibo/study_constraints_replay.py)调用 [G40 约束求解器](../../tibo/boundary_logic.py)与[出表程序](../../tibo/boundary_results.py)，流式重建每个输出表的规范字节摘要。独立求解器的[清单](../../study/g40/constraints/results/manifest.tsv)再核 14 行汇总、203 对冲突、809,669 个变量取值范围、74,477 个组边界、282,078 条唯一组树记录、316,543 条可行实例树记录和 25,260 条跨层比较。相同清单下的边表可以有空父边或空来源角色，分别留作根与末端。实例树的非唯一组不能升格为分类。
5. 只有可解条件登记视图。11 个可解组合中，两层基准沿用 G37。新增 9 个分类视图，严格层 `split_deferred` 与 `split` 对应整张边表字节相同，所以复用一份拓扑。每个视图都有 `projectionOf` 指向同层的 G37 锚点树。每个组用原始记录排序后取规范摘要，新补 5,086 个此前未登记的上下界集合。边界集合可以被多条方案重用。

## 材料来源、局限和重算

沿用 [G24 固定树版本和取样登记](../../study/topologies/README.md)、[Zuntini 等](https://doi.org/10.5281/zenodo.10778207)、[One Thousand Plant Transcriptomes Initiative](https://doi.org/10.25739/8m7t-4e85)、[Chen 等](https://doi.org/10.6084/m9.figshare.16967767.v9)及 [NOTICE](../../NOTICE.md) 的署名与复用要求。本次未引入新标本或重估上游树。TEL 的 `--check` 从归档的整数摘要和逐份判读复算，不能替代从 G24 数字树独立重算全部 118,061,648 格。见 [G40 原树与第二算法](../../study/g40/independent/README.md)。不同研究间的重用材料不能计为独立支持，冲突也不能直接诊断生物学机制。

```sh
.venv/bin/python -m tibo.ledger --release p20261227.3 --check
.venv/bin/python -m tibo.ledger --release p20261227.3 i10-n00069 --view g40.strict.split --members
.venv/bin/python -m tibo.ledger --release p20261227.3 i10-n00496 --sources
.venv/bin/python -m tibo.ledger --release p20261227.3 scope37.decomposition --row 2 g33-c2d467617a732679a6a7
.venv/bin/python -m unittest tests.test_study_constraints tests.test_study_followup
```

[新增清单](../../study/tel_constraints/bindings.tsv)给出 39 个证据文件的路径和主键。[资料摘要](../../study/tel_constraints/manifest.json)分别记录规范 JSON、行式文本及三份附件清单。负例覆盖对无解层索要分类、将可行实例误当作分类、交换冲突层名、把单组结果填到无解整层上。p2 的旧差值内容保持不变，另在 `plan.scope37audit` 明列三项。后续重点是按[方案 164](164-panel-sensitivity-protocol.md)独立记录五种替换结果，核对表面相同的组数是否代表同一批记录。
