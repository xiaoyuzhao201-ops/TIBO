# G82　同一组五叶上，纳入与排除能同时过线吗

2026-12-29 UTC · g20261229.82 · [方案](../../docs/research/212-conflict-five-protocol.md) · [已知的同号判读](../g73/README.md)

**同五叶上确有同时出现的票。两处按题分开都能过线，要求同一组五叶同时给出三票后，都未稳健过半。** 在 Z24 四种处理中，全外侧的联合票在全体和偶半任撤一号后仍过半，在奇半未过。此项新增联合条件不改变原分类规则。Kew 2.1 在匹配范围没有稳健的纳入要求，1.1 缺完整内侧配对。

## 这三票为什么能同时出现

每次固定左侧 L、右侧 R、待测 e、姊妹 c 和父组外 d。I 用 L、R、e、c，A、B、C 分别指 e 配 c、L、R。左 O 用 L、e、c、d，右 O 将 L 换成 R，两侧 A、B、C 分别指 e 配该内侧、c、d。U 表示未解。

五叶无根树每个非平凡分割都隔出两叶，最多两个互不相交的二叶侧。零个、一个、两个这样的分割分别有 1、10、15 种拓扑，限制到三道四叶题得到 [23 种票型](counts/trees.tsv)。按 I、左 O、右 O 排列，**BCC 只出现在 Rc 和 ed 两对分割，CCC 只出现在 Lc 和 ed 两对分割**。例如去掉 d 看 I，Rc 留下 e 配 L。去掉任一内侧看 O，ed 仍是一对。两种票型都能在一棵树内出现。BBC 或 CCB 也可能出现，此处仅检验两侧 O 都为 C 的联合方向。

## 同一编号、两版相同五叶

逐号取 [G70 完整配对](../g70/results/pairs.tsv.gz)，接 [G76 分层](../g76/counts/layers.tsv)内同一份实见 d。逐号最近、最远可测层和全域三种范围共用 I。每个 (L,R) 内对 d 等权，每号内再对 (L,R) 等权，最后各号等权，U 入分母。左、右 O 各自判读，不把同一 L 的多次配对当独立观测。原 G73 的 O 合并内侧，不能直接代替任一侧。

下表均为 Kew 2.1 配 Z24 原处理，列 Z24 的全外侧结果。I 及两侧 O 是全体和两半各任撤一号后最小的平均份额，后三列拆开联合票的同一检验。原始位置从 0 起算。门槛为严格超过 50%。

| 节点与记录 | 编号 | I | 左 O 的 C | 右 O 的 C | 联合全体 | 联合偶半 | 联合奇半 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 02923 / tbm001601 | 36 | B 51.2222% | 93.5794% | 98.5977% | BCC 51.7324% | 54.5476% | 44.9667% |
| 08415 / tbm008561 | 69 | C 51.6129% | 96.5517% | 90.8515% | CCC 50.5401% | 52.1525% | 47.0866% |

奇半分别撤 6401（位置 215）、5910（位置 131）达到上述下界。四处理都可用这两个编号复核。只取逐号最近可测层，原处理两处联合下界降到 6.4444% 和 3.8418%。只取最远层仍为 44.5556% 和 48.3871%。全部 12 项 × 4 处理 × 2 来源 × 3 范围中，没有一项联合 BCC 或 CCC 稳健过半。将 BCC 与 CCC 相加会改题。

全域中 I 为 B 或 C 的配对观测计 4,674 次，Kew 2.1 有 2,096 次、Z24 有 2,578 次。每一次都至少能找到一个 d 使两侧 O 同为 C。其中 4,354 次另有 d 不满足，320 次全部实见 d 都满足。同运行、编号及不同处理有复用，不能视为 4,674 份独立证据。姊妹侧仍只有一份参照。未取得联合多数也不自动撤销原来逐题通过的要求。

## 表、来源与核验

[登记缺侧](../g70/counts/coverage.tsv) 保留 1.1 和 2.1 的 00496 等不可测情况。[逐号计数](counts/observed.tsv.gz) 按 version、panel、node、block、record、position、R 定位，counts 按 G76 层号用分号分开，短横为该号该层无配对 d，六字母前后三位分别是 Kew 与 Z24 三票，等号后为次数。实测联合计数去重内侧末端后逐格回到 G76。重放数据来源与许可见 [G76](../g76/README.md)、[G36](../g36/originals.tsv)、[G24](../topologies/README.md) 和 [NOTICE](../../NOTICE.md)。未分发原树。

[判读](results/profiles.tsv) 键为 version、panel、node、block、record、source、window。K 与 Z 分别标两版。closest、farthest、full 是逐号最近、最远和全外侧。前五项加 source、I 见[换 d 对照](results/changes.tsv)。[票数](results/frequencies.tsv) 在判读键后加 triple，只列正计数，quintets、BCC、CCC 是观测次数。[独立撤号见证](independent/withdrawals.tsv) 另加 triple 和 half，同值时列原序第一项。O 指 Kew 2.1 原编号树目录，T 指数字树 data 目录，无原件可运行第二、四、五行 Python 命令。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.legacy_five_counts --originals "$O" --trees "$T"
"$P" -SB -m tibo.legacy_five
"$P" -SB -m study.g82.independent.trees --originals "$O" --trees "$T"
"$P" -ISB study/g82/independent/check.py
"$P" -SB -m unittest tests.test_legacy_five
```

主计与判读默认核验，可传 --out 新目录另存。主计用原树分割，旁路从图距离重算 20,989,774 次含处理复用的五叶观测，独立逐次撤号核对 3,168 个精确下界。原树和登记相同。结果只针对这些预选材料。
