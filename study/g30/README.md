# G30 · 无患子科两组分歧，证据集中在哪些材料上

2026-12-27 UTC　`g20261227.30` ｜ [事前方案](../../docs/research/153-sapindaceae.md) · [取样调查](../holdout_survey/README.md) · [四项主结果](results/main.tsv) · [复算与下载](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.30) · [独立核验](independent/README.md)

**两组都保留。支持四项比较的却是同一批 25 行，只要撤去 10990 这份材料，四项就都不能再测。** 这里的保留只说明两个 G27 候选经受了本次特定的取样对照。其余分支沿用 G27，不增加证明。四项不能当作四次独立重复。

选两组仍和 Zuntini 等 2024（Z24）发表树交叉、又能在 Buerki 等无患子科归档树中配足四区的候选。每一项里，X 是两个分组的共同侧，Z 是 TIBO 候选独有侧，Y 是发表对手独有侧，C 是两者近邻外侧的交集。每区取一份，共四份。**XZ** 对应候选，XY 对应对手，YZ 为第三种关系。不能从原始多叉区分三者的也计入分母。下表采用原始逐基因树，每行先计全部可见组合，再对可测行等权。主计算用有理数，百分比仅为展示。

| G10 候选 | Z24 对手开头 | X × Z × Y × C | XZ | 任撤一行最低 XZ | 未解 | 单独检验也稳健 XZ 的四叶 |
|---|---|---:|---:|---:|---:|---:|
| i10-n12952 | 2292 | 32 × 1 × 9 × 1 | 62.20% | 60.62% | 30.74% | 225 / 288 |
| i10-n12972 | 2292 | 25 × 1 × 16 × 1 | 69.30% | 68.03% | 24.11% | 400 / 400 |
| i10-n12972 | 6e8f | 25 × 1 × 2 × 5 | 68.74% | 67.43% | 25.42% | 250 / 250 |
| i10-n12972 | bf1a | 25 × 1 × 7 × 9 | 69.01% | 67.72% | 21.91% | 1,575 / 1,575 |

## 支持范围与边界

- **同一份材料。** [绑定表](inputs/bindings.tsv)中 Z 是 `tbm025902`，对应 Kew 末端 10990 和作者树的 `Lepiderema_sericolignis`。343 行中仅 25 行有它。这 25 行都能完成四项比较。其余 318 行缺区，有的还缺其他侧。单独撤去四项中的一份材料共 [161 次](results/withdrawals.tsv)，155 次仍稳健 XZ。四次撤去 Z、两次撤去唯一的 C（11045）变为缺测。未由此断定较多材料下结果不变。
- **个别四叶。** 第一项的 63 个未决组合来自[七份 X](independent/roles.tsv)。另 225 个稳健 XZ 的组合也在第二项中出现，逐行完全相同。预定 10952 / 10990 / 10942 / 11045 这一组只有 7 行 XZ、3 行 XY、1 行 YZ、14 行未解。若换为 10960 / 10990 / 10945 / 11045 则有 12、2、1、8，另有两行缺区。12/23 过半，撤掉一行 XZ 只剩 11/22，未通过。
- **近邻。** 用任一方近邻 DA、DB 或合格的所有外侧 D，四项仍稳健 XZ。把 C 改为一份预定四叶，只有后三项稳健 XZ。两套登记在此次投影后相同。两张汇总树在四项 C 上均只有 XZ，分别作为单棵树处理。未将两者计作逐基因重复。
- **一个会制造反证的错误。** 137 个作者树末端能匹配 114 份 Kew 材料，其中 112 份有合格的 Z24 配对。若直接在 114 份中扣除 X、Z、Y，原候选内部两份材料 11001、11002 就混成了外侧。第一项由此新添的 576 种组合里，有 126 种稳健 XY、36 种稳健 YZ。[错误投影的后果](independent/invalid.tsv)以 `D114` 标出，`eligible=0`，不得用作证据。正式结论与查询都排除了这一项。

## 同一问题在不同观测范围会怎样

在那 112 份有对应的材料中，按位点编号核对 Kew 与 Z24 的最终逐基因树。两者逐位点都能见到完整同一四叶，才进入「共同」栏。随后在相同编号上放宽到各研究自有材料，最后再加入各自另能测到的编号。四项均有 24 个共同可测位点，Kew 另有 2 个，Z24 另有 129 个。[逐项分解](results/coverage.tsv)中 `matched`、`same_loci`、`extra`、`native` 分别表示共同、同编号放宽材料、额外编号、各自全部。下表为 XZ 行等权比例。

| 候选及对手 | Kew 共同 → 其全部 26 | Z24 共同 | Z24 另 129 | Z24 全部 153 | Z24 全部撤一结论 |
|---|---:|---:|---:|---:|---|
| 12952 / 2292 | 78.98% → 76.58% | 66.64% | 42.29% | 46.11% | 未决 |
| 12972 / 2292 | 82.73% → 80.45% | 68.03% | 44.32% | 48.04% | 未决 |
| 12972 / 6e8f | 80.29% → 77.96% | 77.02% | 47.65% | 52.25% | XZ |
| 12972 / bf1a | 83.10% → 80.55% | 74.29% | 47.40% | 51.61% | XZ |

**四项里只有扩展编号范围改变了比例。** 在 24 个共同编号上放宽材料，Kew 的 4527 与 Z24 的 6068 实际计入更多四叶，四类整数却同比例变化，四项的方向比例都精确不变。前两项在 Z24 的全部可测位点上 XZ 不过半，另两种关系也没有稳健过半。原作者的 343 行没有核实逐位点编号对应，绝不按行序凑成三个研究的共同位点。这些观察也不能区分样本覆盖、处理流程或基因史的贡献。

## 如何复查

在该版仓库根目录用 Python 3.10 及以上运行。数字树与 [G27](../g27/README.md) 分区均随源码提供，首四条不需取外部资料。第一个查询列出每种取样与计数方式。带 `--quartet` 的查询在每种处理逐行给出四个方向及缺测行的行号或位点号。

```sh
python3 -B -m tibo.sapindaceae i10-n12952
python3 -B -m tibo.sapindaceae i10-n12952 --quartet 10960 10990 10945 11045
python3 -B -m tibo.sapindaceae --verify
python3 -IB study/g30/independent/verify.py
```

[版本数据包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.30)可从解压目录执行上面第四条及 `shasum -a 256 -c CONTENTS.sha256`。在该版仓库用 `python3 -IB tools/pack_study.py tools/bundles/TIBO-G30-sapindaceae.sha256 out` 重打包。独立程序默认核对计数表和分区，附原件可沿内部分割重算。项目程序从投影树对每组四叶计算三种两两路径和。两种方法核对 33,024 行及去掉重复范围后的 155,977 个作者树四叶计数分布，含明确标注的负对照。

- [方案到查询的映射](results/plan.tsv)有 48 项，合并相同成员后为 [18 组](results/regions.tsv)。`primary=1` 限于 `same_unit`、C 和 `raw` 所指的四个问题，实际使用处理另见 [主表](results/main.tsv)。`test` 是 G27 保存的原比较号，`id` 是本版取样向量摘要。
- [逐行表](results/counts.tsv.gz)有 32,152 行，含两项汇总树。[逐四叶表](results/quartets.tsv.gz)记录 975,772 项有观测的计数，按来源和范围分别存放。[权重表](results/weights.tsv.gz)含理论组合数、实测数与缺测数。等权的单位及其撤一条件以 `weight` 为准。汇总树不具备多行证据。[分类对照](results/impact.tsv)对应[工作层](results/working.nwk)和[严格层](results/strict.nwk)，分别保留 G27 的 11,782 和 2,795 个非根分支。
- [数值输入](inputs/trees.tsv.gz)已省去枝长、支持标记、非匹配端及单子节点。[原件核对](inputs/summary.json)给出来源摘要及排除原因。非根内部枝 33,861 条都有值，399 条恰为 10，低于 10 的为零。因此严格小于 10% 的处理在归档树上不再改变计数。根没有入枝，根标签不按内部枝处理。没有恢复作者归档前已删的关系。

如需从原件重建输入，按[调查表](../holdout_survey/files.tsv)取三份 Sapindaceae 树、`sapPMC1.xlsx` 和 12 份 PRJEB 登记，依首列命名并放在同一目录。另从[邱园](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt)取 `sequence_manifest.txt` 并解压 [G24 数字树包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)。只用清单中的编号与树，从未按跨研究学名配对。

```sh
python3 -B -m tibo.sapindaceae --verify --sources sources --sequence-manifest sequence_manifest.txt --trees TIBO-numeric-trees-r1/data
python3 -IB study/g30/independent/verify.py --inputs sources --manifest sequence_manifest.txt
```

[Buerki 等 2021](https://doi.org/10.1002/ajb2.1693)及[更正](https://doi.org/10.1002/ajb2.16049)的 [Zenodo 树](https://doi.org/10.5281/zenodo.6616570)依据档案 CC BY 4.0 处理。[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)与 [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)的逐位点树亦采用 CC BY 4.0，处理及原始出处见[数值树](../topologies/README.md)。论文附表 S1 不随本项目重发。英国皇家植物园邱园及 [ENA](https://www.ebi.ac.uk/about/terms-of-use/) 提供登记信息。原作者并未对本版投影或判断背书。
