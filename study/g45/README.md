# G45 · 哪两条内部枝改变了最简转变

[方案](../../docs/research/169-branch-histories-protocol.md) · [候选枝与位号](results/branches.tsv) · [证书](results/certificates.tsv.gz) · [独立格雷码枚举](independent/README.md)

在 G29 到 G40 的严格层唯一组投影间有 17 条候选枝。全部 131,072 个子集里，狭义海生、根为 0、进退等价时，从 2 进 15 退达到 2 进 3 退的唯一极小组合为掩码 4098。对应 `i10-n00124` 排除两块 Zostera 和 `i10-n00092` 纳入 Posidonia。该试验收缩内部枝，未改变末端观测，不能把枝的数学作用当成演化原因。工作与严格层的 144 种设置共核 9,441,792 个最优集合及 80,229,888 对相邻子集。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.branch_choices strict --mask 4098 --node i10-n00124
"$P" -SB -m tibo.branch_choices --verify
"$P" -SB -m tibo.branch_histories --chen "$CHEN"
"$P" -SB -m tibo.branch_support --cells "$C"
```

[性状补表](../marine_inputs/README.md) · [G40 整数目录](../g40/README.md)。
