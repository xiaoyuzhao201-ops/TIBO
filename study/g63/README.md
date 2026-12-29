# G63 · 旧版 *Eminium* 能复测六题中的哪一道

2026-12-27 UTC · `g20261227.63` · [原方案](../../docs/research/190-eminium-kew-protocol.md) · [看过初步结果后的分解](../../docs/research/190-eminium-kew-contrasts.md) · [判读](results/grades.tsv)

**只有 `i10-n00468/O` 的三侧参照齐全。** 两树共同实见的 97 个编号中，Kew 2.1 在全体与两半均支持 C，Z24 在全体与偶数半支持 A，奇数半未通过。`00474` 和 `00496` 的姊妹侧都没有共同参照。旧树无法判断原三处冲突是否重现。

## 能比较到哪一层

[登记](counts/material.tsv.gz)将 `tbm002004` 对到 Z24 9131 和 Kew 2.1 第 3250 项 ERR7618832。G36 的 Kew 2.1 合格登记与 G27 对 Z24 完整运行号一致的参照交集有 5,819 份。A 臂为 G10 的 255、260、261、262，C 臂为 231、232，D 臂为其余 5,813 份。[映射](counts/mapping.tsv.gz)中 22006 仅为待测材料的本地键。以 (e, A, C, D) 为序，方向 A、B、C 依次表示 e 和第二、三、四叶成对。未解 U 计入分母，缺臂另列。C 方向在此为排除要求。A 不会自动给出相反的硬要求。

Kew 2.1 的 5918、7331 缺文件，保留在 [353 个原编号](counts/files.tsv.gz)中。每个实见编号内先求份额，再对编号等权平均。零起原序分偶奇，不因缺测而重排。下界是任意撤去同一组中的一个编号后，该方向平均份额的最小值。须严格超过一半。单号不足以判定。

| 同号同叶 | 编号 | Kew C 均值 | C 下界 | Z24 A 均值 | A 下界 |
|---|---:|---:|---:|---:|---:|
| 全体 | 97 | 55.2392% | 54.7730% | 53.0380% | 52.5488% |
| 偶 | 51 | 52.3590% | 51.4062% | 56.4686% | 55.5980% |
| 奇 | 46 | 58.4325% | 57.5088% | 49.2345% | 48.1064% |

[联合方向](results/paired.tsv)共有 2,259,085 个四叶，910,682 个方向不同，其中两边都已解的改向为 909,610。去掉 37 份在更正单中的参照仍有 97 号、2,246,661 个四叶，判读保持。按两边各自实见则有 157、165 号，Kew 分半仍为 C，Z24 全体不过、偶 A 奇 C。见[各编号](results/sites.tsv.gz)与[精确分数](results/details.tsv.gz)。

Z24 的 9134 为 ERR2040757，旧表找不到相同运行。另用同一 G28 单位的 OneKP 代码 YMES 做跨来源诊断，限此题。只用该代码作 A 可测 118 号，其中 83 号与主口径都可测，另 35 号只因代码纳入才可测。并集 132 号。代码和运行对应不同材料，不能补齐[其他五题的缺臂](counts/arms.tsv.gz)。

## 参照 232 改变了哪些编号

撤 232 时，5594、6295、6298、6401、7324 五号退出，余 92 号。Z24 奇数半从 46 号变 43 号。先保持 43 号内的原份额，下界从 48.1064% 升至 49.1616%。再按保留叶计算，升至 50.3522%。奇数半有两号的 A 份额改变。4724 的差为 1/2，5554 的差为 1/15528。4724 在 231 上 10,700 个四叶都是 AA，在 232 上 10,700 个都是 AB，字母顺序为 Kew、Z24。事后把 4724 恢复为原份额、其他编号不动，下界回到 49.1617%。单独恢复 5554 仍为 50.3520%。这样改权与直接删除一个编号的检验不同。

- A 臂 15 个与 C 臂 3 个非空子集共 45 组。主口径 14 组同时通过 Kew C、Z24 A，17 组只通过 Kew C，3 组只通过 Z24 A，11 组都未通过。[分步结果](windows/steps.tsv.gz)和[精确分解](windows/effects.tsv.gz)保留原始、同窗、同窗换权三步。不能据此挑选顺眼的组合。
- 全留和单撤 232 各做两种更正范围，逐一撤去 D 臂参照，共 23,178 项。没有一项翻转两版的全体或分半判读。撤 232 后再撤一份外侧参照，主口径奇数半 Z24 A 下界最低 50.3516%，由 220 见证。[逐项](scan/trials.tsv.gz)以十六进制位集记录出现和改变的原位置，[极值](scan/extremes.tsv.gz)含并列数。[外侧分组](outside/partition.tsv.gz)的 word 按 pairs 顺序每两字母对应一对参照。

## 来源与复算

Kew 2.1 版次见 [Kew](https://treeoflife.kew.org/release-history)，[登记与总树](../maundia/sources.tsv)放在 D，[逐号原件](../g36/originals.tsv)放在 O，命名如 `2.1-4724.tree`。Z24 原件见 [Zuntini 等资料](https://doi.org/10.5281/zenodo.10778207)，数字树目录 T 按[数值树说明](../topologies/README.md)准备。两者按 CC BY 4.0 使用。目标与对照重用运行，不能把版本、四叶或各次删除当成独立证据。只分析已发表拓扑和登记，未推定差异成因，未改写 G54。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.eminium_trace --locus 4724 --drop 232
"$P" -SB -m tibo.eminium_trace --drop 232 --restore 4724
"$P" -SB -m tibo.eminium_trace --drop 232 --exterior 220 --exact
"$P" -SB -m tibo.eminium_trace --verify
"$P" -SB -m tibo.eminium_old --records "$D" --early "$O" --trees "$T"
"$P" -SB -m tibo.eminium_outside --records "$D" --early "$O" --trees "$T"
"$P" -ISB study/g63/independent/check.py --early "$O" --trees "$T" --outside study/g63/outside
"$P" -ISB study/g63/independent/scores.py
"$P" -ISB study/g63/independent/windows.py
"$P" -ISB study/g63/independent/exterior.py
"$P" -SB -m unittest tests.test_eminium_trace
```

独立程序在未投影原树上算四点距离，复核 2,259,085 次主比较，另用公分母和有理数扰动核同 8,732 行位点数据、80 组判读、2,160 项分解、23,178 项外侧撤除和 96 组极值。
