# G47 · 一次撤去一个编号

[方案](../../docs/research/172-marker-removal-protocol.md) · [全层汇总](results/summary.tsv) · [逐号解](results/solutions.tsv.gz) · [方向变化](scores/summary.json) · [独立判读](independent/regrade.py)

对 Z24 的 353 个、OneKP 的 410 个、Chen 的 1,005 个编号，分别在涉及整项研究的所有记录同步撤一号，保持原序奇偶，再对剩余号应用原门槛。149,752 个判读行变化、29,768 个块变化。严格层全部可行，387 个新增组中 376 个仍唯一且成员不变。工作层冲突从 11 至 40 对，暂缓后 174 个新增组中有 171 个保持。与 G41 分别通过两种检查的为 375 和 170 个，联合施加时见 [G49](../g49/README.md)。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.marker_counts --cells "$C"
"$P" -SB -m tibo.marker_scores
"$P" -SB -m tibo.marker_results
"$P" -ISB study/g47/independent/logic.py
```

C 由 [G40](../g40/README.md) 产生。一次撤号只检验编号敏感性，不能用来估计独立的样本量。
