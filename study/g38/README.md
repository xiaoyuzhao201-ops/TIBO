# G38 · 切换两份 Hydrolea 时，方向和可测位点怎样变化

2026-12-27 UTC　`g20261227.38`　两种主交集已从数值树独立复核，保留 G37 原判。当时先保存在本地，[后续复查与分发](../2026-12-29-review.md)。 [方案 160](../../docs/research/160-hydrolea-protocol.md)在读取本项新方向前以 `e7b28ed` 登记。[取样审计](../hydrolea_scope/README.md)记录不同运行号及凭证能支持的范围。

## 结论的边界

[G37](../g37/README.md) 对 `i10-n36051` 的早期反向全部依赖 `18512`。另一个 Z 侧材料 `18513` 在两版早期树中没有合格配对。本次只在两个 Z 都出现的编号内，保持 X、Y、D 三份不变，从 `18512` 换到 `18513`。两个主交集分别为 Kew 3.0 与 4.0（`34`），以及两版与 Z24 主处理按完整运行号配对的交集（`34+z24-loci.literal_runs`）。六题分别读两面和三面，计 30 项。[完整结果](results/primary.tsv)中，15 项两份都稳健为 XZ，14 项两份都未过线，1 项只有第二份为 XZ。没有重现同一稳健反向。研究版本、题和材料均有大量重叠，不能按 30 次独立观察解读。

- Kew 3.0 在两种主交集的 12 项均未分清。4.0 有 9 项双份支持 XZ，2 项均未分清，另 1 项仅第二份支持 XZ。Z24 主面 6 项均为双份支持。两种登记政策在本题配对范围内相同。
- 逐题可测编号为 115 或 117、97 或 99。按一个面计，各自合计 74,047,372,454 与 43,420,031,566 次三份选择。联合表字母从第一份读到第二份，A、B、C、U 分别表示 XZ、XY、YZ、未解。未解入分母。按有值编号等权，任撤一个仍严格过半且原有至少两个编号才定向。
- [各自可见范围](results/profiles.tsv.gz)另有结果。Kew 3.0 单独保留 `18512`、不要求 `18513` 在场时三题稳健为 XY。`g33-11bf80839b25ad5ae9eb` 在两版共同范围内，这个单份处理的 XY 均值为 52.865%，两份均留后为 44.356%。[事后均值分解](balance/means.tsv.gz)显示约 −1.021 个百分点来自同一编号下两份共同分摊，−7.488 个百分点来自额外 109 个编号。这是均值差的恒等式，不是因果分析。早期缺测不能由新版补回，G37 的原判保留。

## 定位与验证

- [逐位点联合格](counts/switches.tsv.gz)共 97,428 行。`a_` 与 `b_` 列为两份各自的方向数，`joint` 仅在两份都出现且四区齐全时有值。两份同在的行，16 格行和与列和须等于两个边际。参考[范围清单](counts/summary.json)，同一题的不同范围不可相加当作独立取样。
- [分半与转向](results/switches.tsv.gz)列出 16 格等权比例、维持同向或同为 U、已解转向、转入 U 和离开 U。`window=native` 表示在该比较范围内各自可见，`paired` 要求两份同在。两面均留为 `pool`。早期资料见[原判摘录](results/g37.tsv)。
- [323 条实见例](witnesses/examples.tsv)逐个覆盖主比较观察到的非空转向种类，每次取原清单中第一个有这种转向的编号，再按 X、Y、D 最小号取例。每棵五叶小树都用四点距离复核。`n` 是该题在该面、该编号的该格计数。
- [事后分解程序](../../tibo/hydrolea_balance.py)设某一方向单份均值为 b，合并后共 n 个编号，两份都在的 c 个上各自均值为 a₁、a₂，只有新增材料可见的 h 个编号上的均值为 t。以第一份为基线，合并均值减 b 等于 c(a₂−a₁)/(2n) + h(t−b)/n。零项不估算缺失均值。两个基线都已用精确分数核对。
- [独立五标签算法](independent/README.md)核对两种主交集 10,590 行整数和 90 项全量及分半判读。其余处理检查分母、嵌套、G33 的 M/N 基线和 X 分区可加性，未逐格做全部第三方独立复算。

方案 160 第 6 项登记了三面同运行交集的大组与余下三份 X 对照。另算的仅 3.0 与 4.0 两面 X 拆分属于探索性对照。

在仓库根目录，`T` 为 [G24 数字树包](../topologies/README.md) 的 `TIBO-numeric-trees-r1/data`，`T33` 为 [G33 四叶整数](../g33/README.md) 的 `TIBO-G33-quartets`。本机具体目录见本地交接文件。默认只验证，`--out` 才写入新目录。

```sh
python3 -IB study/g38/independent/check.py --trees "$T"
python3 -m tibo.hydrolea_counts "$T" --g33 "$T33"
python3 -m tibo.hydrolea_scores
python3 -m tibo.hydrolea_balance
python3 -m tibo.hydrolea_witness "$T"
python3 study/hydrolea_scope/check.py --study study
python3 -m tibo.hydrolea --check
python3 -m tibo.hydrolea g33-11bf80839b25ad5ae9eb --scope 34 --version 3.0 --change BB
python3 -m unittest discover -s tests -p test_hydrolea.py
```

来源为 Board of Trustees of the Royal Botanic Gardens, Kew 的 [PAFTOL](https://treeoflife.kew.org/data-access) 及 [Zuntini 等 2024](https://doi.org/10.1038/s41586-024-07324-0) 的[原归档](https://doi.org/10.5281/zenodo.10778207)。数值树裁剪、重编号与计算沿用原 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名，其他资料见 [NOTICE](../../NOTICE.md) 与[来源表](../hydrolea_scope/sources.tsv)。项目原创代码 MIT。
