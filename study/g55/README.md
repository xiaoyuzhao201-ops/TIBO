# G55 · 锚点留出检验的其余目标

[方案](../../docs/research/182-anchor-background-protocol.md) · [分层](results/overview.tsv) · [反例](results/exceptions.tsv.gz) · [独立检验](independent/README.md)

在 G10 非根内部节点中扣除 [G50](../g50/README.md) 的 5,995 个目标。再查 14,478 个目标，599,756 次留出、427,607,672 个整数格。原可测范围的分半规则下，另 5,739 个保留目标没有相反或冲突，404 次相反和 83 次冲突都在 8,739 个已收起目标中。换成同号且仅全体时，保留目标 `i10-n09385` 也有一例，其奇数半未通过。四种口径复用材料，反例不可简单相加。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.anchor_background --trees "$T" --cells "$J_NEW"
"$P" -SB -m tibo.anchor_background --cells "$J_NEW" --scores
"$P" -SB -m tibo.background_results
```

T 为[数值树目录](../topologies/README.md)，J_NEW 是新的计数目录。
