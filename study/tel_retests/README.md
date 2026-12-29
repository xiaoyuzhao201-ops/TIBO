# p20261229.4 · 两道复测题与三种计数

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [摘要](manifest.json) · [附件与行键](bindings.tsv) · [核验和边界](../../docs/research/207-tel-retests.md)

在 [p20261229.3](../tel_windows/README.md) 上各增 [G73](../g73/README.md)、[G77](../g77/README.md) 一个方案。G77 的 local 三表保留为同一研究内的事后对照。未改树、原码或分类决定。[负结果查询](../tel_explanations/README.md) 仍固定在 p3，新增表须显式选择 p4。

## 定位原行

从仓库根目录运行。行键顺序见绑定表 keys 列。

```sh
P=.venv/bin/python
R=p20261229.4
"$P" -B -m tibo.ledger --release "$R" g73.results.summary --row 1.1 z24-contracted i10-n08258 b9f762e6146f2b4b8524f tbm000017 own --sources
"$P" -B -m tibo.ledger --release "$R" g73.results.summary --row 2.1 z24-contracted i10-n02923 b2e10813dc4f2518755a0 tbm001601 both
"$P" -B -m tibo.ledger --release "$R" g77.results.comparisons --row d2 d3 trees 0
for mode in native hide_one
do
  "$P" -B -m tibo.ledger --release "$R" g77.local.summary --row "$mode" d5 i10-n00092,i10-n00114,i10-n00124 trees
done
```

- 第一例两版排除题 O 均判 C，纳入题 I 不可测，双向结果留空。第二例两题均可测，Kew 的纳入题无稳健方向，Z24 判 B。故 K_dual 为 0、Z_dual 为 1。两行空格含义不同。
- 第三例逐类计数完全相同，共有带名树只占各自的 571/617。末两行固定根 0、进退等代价和挂点范围。把一份借用状态遮成未知时，可达类数由 41 回到 18。没有据此判定该份材料的真实状态。

## 校验

```sh
"$P" -B -m tibo.study_distribution "$R" --delta
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -B -m unittest tests.test_study_conditions tests.test_study_crosschecks tests.test_study_windows tests.test_study_explain tests.test_study_retests
```

增量 38 份数据共 26,828,175 字节，信任程序固定的 p3 规范 JSON 摘要。全链 702 份数据共 277,307,398 字节，重建父版。代码另计，依赖与资料来源见[核验说明](../../docs/research/207-tel-retests.md)。两种校验均不重新估计基因树。
