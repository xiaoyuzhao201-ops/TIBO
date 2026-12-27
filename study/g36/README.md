# G36 · 同样的四份材料，在四版核位点树上怎样分组

2026-12-27 UTC　`g20261227.36` · [先行方案](../../docs/research/159-early-kew-protocol.md) · [逐题比较](results/comparison.tsv.gz) · [四版实见示例](results/example.tsv.gz) · [可复算资料](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.36)

[G34](../g34/README.md) 中有 25 道题在 Kew 3.0 和 4.0 的同材料范围得出相反的稳健方向。**限于 2.1 也能测量的材料后，20 题仍相反，其中 2.1 有 9 题同 3.0，11 题未分清。** 另 3 题不再相反，2 题缺材料。将取样进一步限于四版共有，原先相反的 25 题只剩一题能比较。由此不能推断四版总体一致，也不能将几版视作独立研究。

## 三种比较

取 [G34 的 50 道题](../g34/results/queries.tsv)及其[全部 57 个上下文](results/contexts.tsv.gz)。对每个核位点编号，保留所比较的每一版都实见的同一批材料。原分区 X、Z、Y、D 各选一份。XZ 支持候选组，XY 支持竞争分组，YZ 是第三种方向，U 是位点树未解。四个计数均入分母。缺任一区无票。先逐位点按四叶总数归一，后在有值位点间等权。至少有两个有值位点，且任撤一个后某个方向仍严格超过一半，才称该方向稳健。分半沿用 G10 的 353 个编号顺序，从零数奇偶，两半分别按同一条件判断。

| 版本组合 | 可测题 / 50 | 题与位点均可测 | 原来相反的 25 题中仍相反 | 不再相反 | 缺材料 | 限定后新增相反 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 134（1.1、3.0、4.0） | 5 | 444 | 2 | 1 | 22 | 0 |
| 234（2.1、3.0、4.0） | 43 | 7,282 | 20 | 3 | 2 | 0 |
| 1234（四版） | 3 | 57 | 0 | 1 | 24 | 0 |

两个三版范围合起来涉及 45 道不同题。其中 22 道至少在一个范围仍相反。134 中仍相反的 2 题，1.1 均同 3.0。表中的“不再相反”也包括一边不再稳健，不能解读为两边同向。对照 `234x` 与 `1234x` 在上述范围中分别撤去 2.1 元数据修订名单里能连接的 37 份。至少一面 XZ 平均值发生改变的题分别有 35 和 2 道。所有题的有值位点数、稳健方向及分半判读不变。[逐题各版分数](results/profiles.tsv.gz) · [撤去结果](results/sensitivity.tsv.gz)

## 为什么要写明材料范围

[指定示例](results/example.tsv.gz)是柳叶菜科 `i10-n20653` 的 `g33-e951c44c1b2590d269b8`。下表对同一道题保留不同可见范围。破折号表示该次没有比较该版。“未定”指任撤一位点后不能保证过半。

| 范围 | 有值位点 | 四叶出现 | 1.1 | 2.1 | 3.0 | 4.0 |
| --- | ---: | ---: | --- | --- | --- | --- |
| [G34 原范围](../g34/results/queries.tsv) | 6 | 89 | — | — | XY | XZ |
| 134 | 4 | 59 | XY | — | XY | XZ |
| 234 | 5 | 75 | — | XY | XY | 未定 |
| 1234 | 3 | 45 | 未定 | XY | 未定 | 未定 |

联合格总按版本从早到晚读，A、B、C、U 分别对应 XZ、XY、YZ、未解。四版共同的 5271 有 15 组 BBBA，6003 有 14 组 BBBA 和一组 BBBC，7028 有一组 ABUA 和 14 组 ACUC。因此 2.1 的 XY 最低为 (1 + 1/15)/2 = 8/15。1.1、3.0 的 XY 和 4.0 的 XZ 均值虽然都是 2/3，撤一最低只有 1/2。第四版的方向在 7028 分散，第三版同组未解。差异可定位到四份材料及树，不能据此确定成因。

所有四版共同部分共 844,947 次四叶出现，按编号在题间去重后为 566,119 次。保留和忽略角色所得总数相同。[逐编号重用](results/reuse.tsv.gz)单列每组共享题号。三版 234 的 19,066,993,073 次出现按编号去序去重后为 4,872,191,609 次。[范围去重](presence/distinct.tsv)另列保留角色时的结果。去重后仍有共同的树和材料，这些数字都不是独立样本量。

## 检索和独立复算

在本版仓库根目录，使用 Python 3.11 以上的标准库。第一条查原始上下文和全部范围。指定题号、范围和编号时，另给四区、缺文件标记和整数。可以按 X、Z、Y、D 顺序自行选四份材料。若不指定，程序在有值时取排序最前的一组。

```sh
python3 -m tibo.early i10-n20653
python3 -m tibo.early g33-e951c44c1b2590d269b8 --mode 1234 --gene 5271 --quartet 6800 6798 6794 6791
python3 -m tibo.early --check
```

[联合表](counts/windows.tsv.gz)保留所有 88,250 行，包括缺文件或缺区。缺文件列列出相应版本，四区计数位置填零，`counts` 为空。另有[实测边际](results/margins.tsv.gz)。主程序在树上取三个固定末端的路径交点，按第四份材料来自哪一方向分区，再对各版的分区求交。每个联合格在 3.0、4.0 上的投影不超过 G34 对应原格。G34 中 4.0 在前，此处已转置。四版表也分别核对三版格。

[独立算法](independent/README.md)按最近共同祖先深度判读，分别合并等价外侧材料和直接逐四叶遍历。两次复算与主程序全部整数一致。四版示例另核对全部 180 个方向、诱导四叶及多叉。接续独立说明中的命令，可用 `python3 -m tibo.early --independent "$O/direct"` 比较各格、分半、重用与示例。

## 原树核查与许可

[1.1](https://sftp.kew.org/pub/paftol/releases/1.1/kew_tree_of_life_release_notes_1.1.txt)、[2.1](https://sftp.kew.org/pub/paftol/releases/2.1/kew_tree_of_life_release_notes_2.1.txt)、[3.0](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)和 [4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)来自 Board of Trustees of the Royal Botanic Gardens, Kew，见 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)和 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。按[运行号登记](../older_kew/identity/README.md)连接 1.1 的 1,565 和 2.1 的 6,099 份，与[后两版的 7,239 对](../kew3_pair/README.md)核对。只认清单与总树上唯一的完整运行集合，各位点再核叶标识和出现次数。去除长度与内部标签，保留多叉，将末端转为 G10 的 `left` 编号。没有用名称补配。详见[来源](inputs/source.json)、[投影记录](inputs/ledger.tsv.gz)及[独立实见检查](presence/README.md)。

在 353 个编号中，1.1 和 2.1 分别缺 6 和 2 个文件。1.1 的 6514 有树且有 619 叶，按此标准可用叶为零。1.1 的 `left=14365` 能接到总树，逐树未见精确运行号，不能补回。全版位点至少出现一次的材料数分别为 1,564 和 6,099。[原件索引](originals.tsv)列出 698 棵早期树的地址、字节数和摘要。复查原始投影时先将 [G24 发布包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)中的 `TIBO-numeric-trees-r1/data` 设为 `KEW4`。3.0 使用[本库的数值树](../kew3/README.md)。下面第一条需要联网，已有文件只核摘要。

```sh
EARLY=$(mktemp -d)
python3 -m tools.fetch_early_trees "$EARLY"
python3 -m tibo.early_kew "$EARLY" --kew4 "$KEW4"
```

同一编号不保证片段和拷贝完全一致。几版复用取样、平台及分析历史。G36 只记录比较，不改变分类或冻结版 TEL。
