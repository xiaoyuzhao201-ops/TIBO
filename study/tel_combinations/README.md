# p20261229.6 · 参照组合、同五叶与类别恢复

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [清单](manifest.json) · [表和行键](bindings.tsv) · [核验方案](../../docs/research/218-tel-combinations.md)

在 [p5](../tel_layers/README.md) 上追加 [G69](../g69/README.md)、[G82](../g82/README.md)、[G86](../g86/README.md) 的 17 表、36,005 行。累计 69 项计划、711 份附件、13,362,612 行、60,827 个对象和 233,771 处引用。124 个分类对象和 11,764 条分支判读不变。

## 撤掉哪些参照后出现多解

研究仍全部启用。按 Z24、OneKP、Chen 的顺序，实际撤去参照作用分别记为 1、2、4，可相加。例中 5 表示 Z24 和 Chen 各撤一项。G66 的同一数字有不同含义。以下从仓库根目录运行。

```sh
P=.venv/bin/python
R=p20261229.6
"$P" -SB -m tibo.role_query strict i10-n00092 --z24 tbm014955 --chen tbm014950
"$P" -B -m tibo.ledger --release "$R" g69.results.members --row strict i10-n00092 5
"$P" -B -m tibo.ledger --release "$R" g69.results.roles --row strict z24-loci tbuc596ab43cf23829a536d
"$P" -B -m tibo.ledger --release "$R" g69.results.roles --row strict chen-loci tbua4c69d61b122ef001e7a
for step in 0 1 4 5
do
  "$P" -B -m tibo.ledger --release "$R" g69.witness.states --row strict i10-n00092 5 tbm014955 '' tbm014950 "$step" --sources
done
```

- roles 的 anchor 取登记单位 tbu，空字符串表示不撤。index 是同效类号，0 还含实撤但要求未变的单位。members 内的首个失败组合使用单位号，witness 表使用 Kew 记录号 tbm，未撤轴保留空串。mask 为两轴合撤的条件，step 才是本行实际执行的子组合。
- 该例严格层全硬可行，原来及两种单撤时都只有原来的 34 单位。合撤后允许 32 或 34 个单位，不能取 33。工作层 00156 的四个组合仅为暂缓后的诊断，不能给出全硬成员。
- 8 对见证含 32 行子组合。18474 一对涉及两个块，故共有 9 行块变化。20 行原方向材料均变为无票。全部参照组合下，工作层无全硬解，hard_same 留空。严格层有 21,888 个组合全硬无解。其余组合的成员稳健性与暂缓后的判读分开。

## 三项过线和同五叶过线

```sh
"$P" -B -m tibo.ledger --release "$R" g82.results.profiles --row 2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601 Z full
"$P" -B -m tibo.ledger --release "$R" g82.independent.withdrawals --row 2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601 Z full BCC 1
```

原处理 Z24 的三项边际判读分别为 B、C、C。同五叶 BCC 的奇半撤去位置 215 的编号 6401 后下界约 44.97%，因此没有稳健联合方向。joint 留空不能理解为联合票数为零。

## 恢复类别与恢复树数

```sh
"$P" -B -m tibo.ledger --release "$R" g86.results.candidates --row tbu5e59939b3b621540a4e7
"$P" -B -m tibo.ledger --release "$R" g86.results.changes --row no_same_name tbu5e59939b3b621540a4e7 restore
```

固定根 0、进退等代价，撤去同名借值后假设 tbm000134 为 1。恢复 tbm014956 原借值时，两域的类别集合都与原码相同，逐类树数仍不同。此结果不能证明材料的实际状态。

## 核验边界

```sh
"$P" -B -m tibo.study_distribution "$R" --delta
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -B -m unittest tests.test_study_combinations
```

增量 43 份数据共 25,346,543 字节，信任固定的父版规范摘要。全链 736 份数据共 279,483,793 字节。代码依赖沿用 [p4 说明](../../docs/research/207-tel-retests.md)。[跨表重算](../../tibo/study_combinations_checks.py)只用已存附件，范围见[核验说明](../../docs/research/218-tel-combinations.md)。各项原始复算分别依研究说明执行，保留 [NOTICE](../../NOTICE.md) 和上游署名。未附原树、Chen 补表或外部响应正文。Chen 补表依 CC BY-NC 4.0。归档不表示已获对外发布授权。

**代码补强。** 本版后续增加最少撤项轴数、全硬无解空值、失票、成员范围、撤号定位和树数摘要一致性检查。[单字段反例与重新校验](../../docs/research/218-tel-combinations.md)在测试内存中执行，冻结的双编码、登记表和清单未变。
