# G54 · 哪份参照会改变完整成员

[方案](../../docs/research/181-reference-removal-protocol.md) · [全表](results/summary.tsv) · [逐份解](results/solutions.tsv.gz) · [独立算术](independent/ARITHMETIC.md) · [独立复核](independent/README.md)

依次暂去 20,475 个 Kew 锚点在三项研究中的登记参照作用，保留目标树、各叶和性状。严格层分半规则下 20,474 次全硬可行。唯一无解是撤 `tbuf8473715781a38cf67ec` 后出现两对 *Eminium* 冲突。工作层均有冲突。按各条件暂缓冲突端点后，严格层 387 个新增唯一组中 122 个保持原完整成员，其中 121 个也通过 G49。工作层 174 个中 63 个保持。详见[局部证据](independent/FOCUS.md)与[旧树限制](../g63/README.md)。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.reference_envelope --cells "$C"
"$P" -SB -m tibo.reference_paths --cells "$C" --trees "$T"
"$P" -SB -m tibo.reference_scores
"$P" -SB -m tibo.reference_results
```

C、T 见 [G40](../g40/README.md)。保留零撤和没有对照登记的空干预。分半与仅全体的答案分表查询。
