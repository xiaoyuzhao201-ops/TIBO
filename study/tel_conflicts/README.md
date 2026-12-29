# TEL 0.16.0 · 局部冲突、整层选择和内部枝收缩

[行式 TEL](public.tel.gz) · [规范 JSON](public.tel.json.gz) · [摘要](manifest.json)

`p20261227.6` 在 [p20261227.5](../tel_positions/README.md) 基础上追加三个研究计划。[研究记录](../../docs/research/178-tel-conflicts.md)说明判据、限制与复算范围。[附件清单](bindings.tsv)列出复合键的顺序。未指定资料版时，查询仍指向首版。

```sh
P=.venv/bin/python
R=p20261227.6
"$P" -B -m tibo.ledger --release "$R" tbm002004 --sources
"$P" -B -m tibo.ledger --release "$R" g43.results.units --row z24-loci i10-n00496 tbubbdab3d5f01568cf441b paired
"$P" -B -m tibo.ledger --release "$R" --choice g40 working 0
"$P" -B -m tibo.ledger --release "$R" --choice g40 working 7
"$P" -B -m tibo.ledger --release "$R" --subset strict native 4098 --root 0 --cost 1:1 --sources
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -B -m unittest tests.test_study_conflicts
```

1. [G43](../g43/README.md) 的材料号可追到原覆盖、同号可测、左右等权与基准筛选四个窗口。读一行时请使用单位号。某一题未达门槛时，反方向没有因此自动成立。
2. [G44](../g44/README.md) 按处理、层和方案序号查询。查看 `original_feasible` 可知原始要求能否同时满足。查看 `maximum` 可知这份不可再加的方案是否也保留了最多要求。不同方案的唯一组数可以相同，位置数仍可不同。
3. [G45](../g45/independent/README.md) 按层、性状口径和十进制掩码选择新增枝。从第 0 位起，1 表示保留该枝。工作层共 6 位，严格层共 17 位。三元组按实际根态、进入数、退出数排列。任意收缩组合都能查，只有部分组合对应直接观察的处理。这里复用已存的类别及其同分向量，未读取 Chen 的逐份性状。

如需在空目录另存复算件，可用 `"$P" -B -m tibo.ledger --release "$R" --generate new-p6`。保留原资料和旧版目录。
