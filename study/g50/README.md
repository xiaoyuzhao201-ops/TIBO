# G50 · 暂把已知锚点当作待测材料

[方案](../../docs/research/175-anchor-challenge-protocol.md) · [各面结果](results/summary.tsv) · [独立核查](independent/README.md) · [子侧差异](../g53/README.md)

在 5,995 个原目标上产生 423,984 次留出，303,265,334 个整数格。原可测范围分半要求中 286,605 次与组内外一致，137,379 次未给方向，没有相反或同时冲突。仍有 80 次内部子侧不同，涉及 49 组和 55 份锚点。组内外一致不足以确认具体子侧。目标本身经过筛选，见 [G55 补集](../g55/README.md)。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.anchor_trials --trees "$T" --cells "$H_NEW"
"$P" -SB -m tibo.anchor_scores --cells "$H_NEW"
"$P" -SB -m tibo.anchor_results
```

T 按[数值树说明](../topologies/README.md)准备，H_NEW 为新路径。
