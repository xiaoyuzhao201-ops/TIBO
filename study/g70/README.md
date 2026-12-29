# G70　同一运行在旧树上能否复现七处纳入判读

2026-12-28 UTC · g20261228.70 · [登记](../../docs/research/197-legacy-quartets-protocol.md) · [事后分解](../../docs/research/197-legacy-quartets-contrast.md) · [G67](../g67/README.md)

**六处可以比较，未找到两版在同号同叶上都通过的稳健方向。** 这既不能确认原纳入要求，也不能用旧树否定它。第七处 00496 缺左侧和姊妹侧参照，仍不能测。此处只查 I，未重算 O 或整图。

## 同一材料怎样认定

取 G67 的 29 个 Z24 运行号和 27 个固定四叶。按 [旧登记审计](../older_kew/identity/README.md) 逐一核对 INSDC Read 完整单一运行号、唯一行和唯一总树叶，排除复用、重复集和更正名单。旧表 status=absent 表示没有后续版本共同登记，仍可在旧版直接核对运行号。逐位点要求同一完整叶名摘要与唯一运行号。没有采用物种同名或代理。Kew 1.1 只有 5 份登记匹配，不能组成任何完整四叶。2.1 有 27 份，缺 9134、9143 两份，剩 23 个完整四叶。[登记表](counts/registration.tsv) · [覆盖](counts/coverage.tsv) · [材料和来源行号](../g67/counts/materials.tsv)。

Kew 2.1 原编号 353 个，5918、7331 缺文件。按实际出现比较，不填补缺失。在同一个编号内，两版保留同一批四叶，含未解 U，归一后各实测号等权。任撤一个号后，全体与原序奇偶两半均有同一方向严格过半才登记方向。I 的 A 是 LR 配对，B、C 才是反向纳入要求。A 不直接推出排除。原登记 13 个节点与记录组合中有 12 项可测，四处理均出现下表格局。

| 两版都过线 | 仅 Kew 2.1 | 仅 Z24 | 双方未过线 |
|---:|---|---|---:|
| 0 | 08258 的 tbm008235、tbm008561 均为 A | 02923 的 tbm001601 为 B，08415 的 tbm008561 为 C | 8 |

每面都有 1,072 次同号同叶四叶对照。对 z24-loci 及 contracted，各 618 次方向不同，其中 539 次两侧均已解。对 retained 及 raw，各 598 次方向不同，其中 571 次两侧均已解。处理、编号、不同题会复用材料。tbm008561 在不同节点出现两次，不能跨节点比较方向字母。[摘要](results/summary.tsv) 键为 version、panel、node、block、record。K 和 Z 为空表示未通过，state 区分哪一版过线。[判读](results/profiles.tsv) 另加 window，[逐对](results/pairs.tsv.gz) 另加 position、locus、R。

## 事后定位

若两版各用自己的全部可测号和可测叶，08258 的 tbm008235 在 retained、contracted、raw 都呈 Kew A 与 Z24 B，tbm008561 在 retained 也如此。限制到同一批观测后，这四例都只剩 Kew A。见[分步下界](contrast/limits.tsv)，A、B、C 是各自的任撤一下界，half 为 all、0、1，source 的 K 和 Z 分别标识两版。

* tbm008235 在 Kew 2.1 有 66 号，raw 有 79 号。只限有共同四叶的 22 号，先按各自可测叶取得 43 次观测，raw 全体 B 下界从 29/52 降至 3/7，已经不通过。再限到相同的 42 次观测，双方各自下界保持，Kew 全体 A 下界为 31/42。
* 08258 的 tbm006320 在 Kew 原 133 号中，奇半 A 下界 33/67。取共同 54 号，奇半 32 号的 A 下界升至 16/31。再取共同的四叶，奇半从 61 次观测降到 60 次，下界回落至 1/2，恰不通过。唯一变化在 5578 号，原 Kew 右侧 8114 为 C，8115 为 A。Z24 未见 8115，故同叶时 Kew 只留 8114 的 C。查 [Kew 四叶](counts/quartets.tsv.gz) 与 [G67 四叶](../g67/counts/quartets.tsv.gz)。这是同号范围中再变参照的反例。

## 复算与接续

已保存 [Kew 原件清单](../g36/originals.tsv)、[登记与总树清单](../maundia/sources.tsv)和 [Z24 数字树来源](../topologies/README.md)。许可见 [NOTICE](../../NOTICE.md)。O 为原编号树目录，名称如 2.1-5578.tree，D 为 k1.1、k2.1 的 .tree 及 -sequence_manifest.txt 文件所在目录。只需 2.1 的位点树。无原件可跳过第一步，去掉第四步两项参数。重算默认比对归档，另存用 --out 新目录。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.legacy_inner_counts --originals "$O"
"$P" -SB -m tibo.legacy_inner
"$P" -SB -m tibo.legacy_contrast
"$P" -ISB study/g70/independent/check.py --records "$D" --originals "$O"
"$P" -SB -m unittest tests.test_legacy_inner
```

主计按树距离，独立复核按原始树分割，核对 576 项全体及分半方向和 2,592 个下界。只用了已发表结果，机器核验，未认定独立生物重复。后续若有独立采样，先分别建立样本和重测目标，不用相似名称替代本轮任一运行。旧版和原分类保持。
