# p20261229.2 · 交叉检验

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [摘要](manifest.json) · [新增附件与行键](bindings.tsv) · [核查说明](../../docs/research/196-tel-crosschecks.md)

在 [p20261229.1](../tel_conditions/README.md) 上追加 G64、G65、G66、G67、G68。三项新来源为两篇质体研究和 WCVP v16。详见 [G65 署名与选枝](../g65/README.md)、[G68 名称对照](../g68/README.md)、[使用声明](../../NOTICE.md)。两份质体树按名匹配的条件不可替代按来源号核同的结果。

## 查看同一反例的四种条件

G66 的研究掩码 7 保留三项研究的成员要求，6 去掉 Z24 的要求。omit 为 1 时另撤去一份材料的参照作用。四个条件都无冲突，最后一个才有两种方案。在仓库根目录执行。

```sh
P=.venv/bin/python
R=p20261229.2
for mask in 7 6; do
  for omit in 0 1; do
    "$P" -B -m tibo.ledger --release "$R" g66.witness.states --row strict i10-n09963 tbu7ce8abb114fdc25669a3 "$mask" "$omit"
  done
done
"$P" -B -m tibo.ledger --release "$R" g64.results.summary --row z24-retained
"$P" -B -m tibo.ledger --release "$R" g67.results.summary --row g40 testable
"$P" -B -m tibo.ledger --release "$R" g65.results.summary --row p21 --sources
"$P" -B -m tibo.ledger --release "$R" g68.results.scenarios --row p21 same_source
"$P" -B -m tibo.ledger --release "$R" g68.results.scenarios --row p21 drop.p21-s0218
"$P" -B -m unittest tests.test_study_crosschecks
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.ledger --release "$R" --check
```

[后续版](../tel_windows/README.md)另列 G70、G71、G74，保留本版行键和表内口径。尤其 G68 的 counterfactual_Ruppia 仅是假设，即使 status 列可计算，也不能视作实测的对应。
