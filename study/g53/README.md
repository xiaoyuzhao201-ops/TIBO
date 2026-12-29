# G53 · 一组重复出现的子侧差异

2026-12-27 UTC，`g20261227.53`。见[预案 180](../../docs/research/180-sister-challenge-protocol.md)、[原始数字树、重建与许可](../topologies/README.md)、[数值树摘要](../topologies/sources.jsonl)。本项只查固定锚点上的局部四叶。原始单位匹配与运行号关系跨研究复用，主项按 G50 已知结果选择。**不增加或恢复任何分支。**

## 发现与重复证据

G50 在 `i10-n33620` 的 Z24 左侧有 31 份 e 在两半都给出和右侧配对的方向，仍然支持留在组内。这 31 份正好是 G10 `i10-n35761` 映射到 Z24 的全部锚点，范围记为 X。其余左侧记为 Y，右侧 Z 只有一份。把左右两个位置的证据当作同一项整体支持，会掩盖 X 与 Y 的差异。

固定外侧 W 为 C，按位点等权，未解保留在分母。A 为 XY ∣ ZW，B 为 XZ ∣ YW，C 方向为 XW ∣ YZ。方向 C 与外侧名称 C 用途不同。下面全取完整 Y。

| 观测 | 有值位点 | B 均值 | 来源 |
|---|---:|---:|---|
| Kew 原域 | 346 | 0.636501 | G25 原题复现 |
| Kew 同一单位 | 346 | 0.638115 | G31 N |
| Z24 同一单位，主项 | 324 | 0.754819 | G31 N |
| Kew 共同实见叶 | 318 | 0.6701 | G31 M |
| Z24 共同实见叶 | 318 | 0.7556 | G31 M |
| Kew 共同实见且完整运行集相同 | 318 | 0.6704 | G31 M |
| Z24 共同实见且完整运行集相同 | 318 | 0.7562 | G31 M |

主项另有 29 号缺 Z，其余区在所有编号均有值。A、B、C、U 均值依次为 0.118114、0.754819、0.109405、0.017662。B 最不利撤号是 4942，仍有 0.754060。偶半 163 号、奇半 161 号，任撤一的最低份额分别为 0.747517、0.759148。Z24 的 B 份额高于 Kew，在相同叶上也如此。两份研究输入有关联，差值不能解释为单一处理效应，也不能当作四叶个体改向率。

对 G27 所存 G23、G24、G25 [旧问题矩阵](../g27)按**完整四个叶集**查重，允许置换角色。36 种固定分区中 3 种已有同题，均为完整 Y 及外侧 C。G25 题号分别为 `g25-a601b65225a908cf9bae`（Kew 原域）、`g25-df4c09ddf08ec2eeba03`（同一单位）、`g25-21351b15a3d0fb01582b`（同运行）。后两项由 [G31](../g31) 的 M/N 分别提供两面旧结果。G25 五项及 G31 八项已核对计数总和、等权均值、最小值与判向。四项重复出现，共覆盖本次九种设定。原 G23 对手 `z24-4a7c8c33de09f427` 的问题 `g23-d291b6f500cc91ca51dd` 前三区相同，外侧是 C 并 D。见 [overlap.tsv.gz](checks/overlap.tsv.gz)、[g31.tsv.gz](checks/g31.tsv.gz)。此核查只跨指定旧矩阵，不声称首次发现任何分组。

## 新的区分

Y 拆成与 X 逐级相邻的 y0、y1、y2。原域分别有 1041、1、28 叶，同单位有 386、1、18，同完整运行有 356、1、18。外侧取 C、D₀ 或 D。分组、三个 Z24 替换处理和不同可测范围详见[判读](results/grades.tsv.gz)和[撤号明细](results/details.tsv.gz)。180 个设定的 540 项全体或分半均为 B。最弱的任撤一均值为 0.578871，出现在 Kew 同运行、y0、外侧 D 的奇半，撤去 4796。**这些结果复用同一份 Z，不代表 180 次重复。** y1 还取决于另一个单叶 Kew 17373 / Z24 644。两面只有直接同号可见时才进入 paired。完整运行集相等仍不能单凭名称证明同一标本。OneKP 和 Chen 对 Z 无同单位对应，留空。

G50 中 e 和同一 X 内另一份交换时，I 的 A 与 C 互换。在原位点逐号累加所有 X 内 e 的整数，`IC−IA` 因而恰等于这里主项的 `B−C`。353 号各自核对，见 [identity.tsv.gz](checks/identity.tsv.gz)。不能把此恒等式套到按 e 先算的均值或分半方向。另见 [G50 单叶删除](../g50/independent/sole/summary.json)，删 Z24 674 以后剩余 555 个 e 的原域 O 仍可测、全体及分半定向均未变，I 和同号共同域则全缺。该操作不能据以认定 Z 有误。

## G10 为什么仍给原方向

[事后拆分记录](decomposition.md)和[分半表](edge/scores.tsv.gz)重建 `i10-n33621`。G10 局部比较第一臂为 y2，第二臂为 X 并 y0 并 y1，第三臂 Z，第四臂含 C、D 与 Kew 原树 10 份外部末端。它没有单独检验 X 对 Y。逐号恢复 G10 旧表的 353 行四臂和全部方向，去掉外部时还逐号恢复 G53 y2 的 X 分量。两种取法都有 346 个有效编号。

| 第二臂 | 原臂 1 与 2 配对 | 臂 2 与 Z 配对 | 定向，偶 / 奇撤号最低 |
|---|---:|---:|---|
| 原样 | 0.515519 | 0.281124 | 1 与 2，0.519308 / 0.505941 |
| 只留 X | 0.366466 | 0.599595 | X 与 Z，0.604523 / 0.589840 |
| 只留 y0 与 y1 | 0.526433 | 0.258090 | 1 与 2，0.531433 / 0.515743 |

原第二臂中非 X 有 1042 份，X 有 93 份。每个位点按两部分实际四叶数量合并，再对位点等权。较大的非 X 部分足以使整臂恢复原判。去掉 10 份外部末端各方向均未改变。表中臂 2 与 Z 配对在 [edge/scores.tsv.gz](edge/scores.tsv.gz) 的编码为 C，对应 G53 的 B。原计数见 [G10 单枝摘录](g10-reference/reference.tsv.gz) 和 [edge/cells.tsv.gz](edge/cells.tsv.gz)。

旧的 `i10-n33621` 和 `i10-n35761` 在 G27 重算 G23 时因反证收起，分别有 16/26 和 12/12 个对照给出反证。中间的 `i10-n33679`、`i10-n33677` 已未通过局部多数。外层 `i10-n33620` 仍在 G37 工作层，未进严格层。核查入口为 [候选](../g27/g23/inputs/candidates.tsv.gz)、[旧判读](../g27/g23/results/decisions.tsv.gz)、[G37](../g37/results/decisions.tsv.gz)。当前四叶对比也没有逐叶证明 X 的所有叶都和 Z 成一个完整分组。

## 复算与查询

在项目根操作，`T` 指向数字树 r1 解包后的 data，含 loci、z24-loci、z24-retained、z24-contracted、z24-raw。原分组用 [scaffold](../g27/g23/inputs/scaffold.tsv.gz) 和 [matching](../g27/g23/inputs/matching.tsv.gz)，另按 [incidence](../voucher2/incidence.tsv.gz) 及 [catalog](../../site/data/catalog.json.gz) 核完整非空运行集合。每个号的实际叶分别取交集。按[预案](../../docs/research/180-sister-challenge-protocol.md)的分组，普通 G53 只给 Kew 前 20,475 个末端上色。未配对叶和外部末端仍在原拓扑上。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.sister_challenge_counts --trees "$T"
"$P" -SB -m tibo.sister_challenge
"$P" -ISB study/g53/independent/check.py --trees "$T"
"$P" -SB -m study.g53.checks --trees "$T"
"$P" -SB -m study.g53.decomposition --trees "$T"
"$P" -SB -m tibo.sister_challenge --query z24-loci unit all C --position 0
"$P" -SB -m unittest tests.test_sister_challenge
```

默认核对现有表，四项生成程序可用 `--out` 指向不存在的新目录。主算法从 Z 向外遍历，每个内点仅计两色同一条子枝、另一色在其他子枝的三元组，其余归未解。Z 缺失仍报告四区实见叶数。[独立程序](independent/check.py)按路径不相交计，63,540 行 [ledger.tsv.gz](counts/ledger.tsv.gz) 未压缩摘要同为 `1b8ee859301c183e75aab5f23e5562bf4594687d018b15ae742a362d99ed27ef`。另逐号检查 Y 可加、同叶收缩、删叶、运行集嵌套、配对分母、穷举小树和缺叶。判读用精确有理数，表内十进制仅供显示。


### 公开复算所需的 G10 对照

2026-12-28 UTC 补记。原比较读取完整 G10 计分母表中的一个节点。公开重放用同一节点 i10-n33621 的 [两项数值](g10-reference/reference.tsv.gz)和[解压摘要](g10-reference/manifest.json)。ordered_counts 来自 quartets.tsv.gz，按原序依次为 353 个编号的 a、b、c、d、ab、ac、bc。q_ab 来自 evidence.tsv.gz。主程序仍独立读取数字树，逐号核对计数与未解数，再复算等编号均值。没有改写 G53 旧计数、判读或摘要。

已持有 G10 全表者另可在根目录用 `python3 -SB -m study.g53.decomposition --scores data/inference/scores` 直接核验所摘两项。追加 `--out 新目录` 可以导出相同摘录。该步不属于数字树重放的前置条件。摘录是项目对 [Kew 数字树](../topologies/README.md)的计数，许可与来源见 [NOTICE](../../NOTICE.md)。
