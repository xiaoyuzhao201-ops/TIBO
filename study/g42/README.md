# G42 · 位置不确定怎样传到海生转变

[方案](../../docs/research/166-placement-histories-protocol.md) · [分布](results/spectrum.tsv.gz) · [可行域](positions/) · [独立重建及完整见证](independent/README.md) · [性状来源](../marine_inputs/README.md)

固定 G29 的 362 个登记单位和 576 份材料。主口径有 137 个单位可判，其中 28 个为海生。根态为 0，进退等代价。按块选择归属点，每个固定布局在原多叉上求全部同分解释。六种处理的严格层均为 2 进 3 退，原面板有 2,293,235,712,000 个允许布局。工作层暂缓冲突两端，原面板有 6 种同分集合。代价 4 和 5 的布局份额分别为 12/25、13/25。离散布局比没有概率解释。另见[多叉细化](../g62/README.md)。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.placement_histories strict
"$P" -SB -m tibo.placement_input
"$P" -SB -m tibo.placement_results --chen "$CHEN"
"$P" -SB -m tibo.placement_histories --verify --chen "$CHEN"
```

CHEN 指向本地补表压缩包，下同。无补表时可省略最后一条的 `--chen` 参数，结论只限存档结构与计数。
