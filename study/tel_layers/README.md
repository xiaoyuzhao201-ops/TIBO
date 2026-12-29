# p20261229.5 · 分层排除与性状来源

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [清单](manifest.json) · [行键](bindings.tsv) · [接续核查](../../docs/research/213-tel-followup.md) · [查询方案](../../docs/research/215-tel-scope.md)

在 [p4](../tel_retests/README.md) 上增补 [G76](../g76/README.md)、[G79](../g79/README.md)、[G80](../g80/README.md)、[G83](../g83/README.md)。共加 15 表、9,246 行。累计 66 项计划、694 份附件、13,326,607 行、60,801 个对象和 233,680 处引用。保留全部父版分类与分支判读。G69 未在本版登记。

## 从同一份材料查两道题

从仓库根目录执行。前五项按 version、panel、node、block、record 排列，末项是从 1 开始的外侧层。可选的 position 从 0 起，指原顺序位置。格名第一字母 Kew、第二字母 Z24，默认 CC。

```sh
P=.venv/bin/python
"$P" -B -m tibo.study_scope 1.1 z24-contracted i10-n08258 b9f762e6146f2b4b8524f tbm000017 6 --sources
"$P" -B -m tibo.study_scope 2.1 z24-contracted i10-n02923 b2e10813dc4f2518755a0 tbm001601 1 --position 1 --cell AA --sources
"$P" -B -m tibo.study_scope 2.1 z24-contracted i10-n08258 b5e0c163e91f7a5816aac tbm008235 3 --sources
"$P" -B -m tibo.study_scope 2.1 z24-contracted i10-n08415 bec33aea327491eb49449 tbm006320 9 --sources
```

- 第一例 G70 纳入题无观测，G73 排除题两版均判 C。第六层没有登记，前六层累计仍有稳健方向。
- 第二例原位置 1 对应编号 4527。第一层 AA 计数为 0，全域为 1。指定格只表示一种联合方向，不能用它替代各版的边际份额。
- 末两例依次为只有原叶权、只有等层权能令两版同时判 C。限固定材料、指定范围和既有树，层号只表示嵌套顺序。

程序返回 facts、basis、argv。inclusion 沿用 G70 的原判，exclusion 用 G73 的 own 范围。shell 为单层，leaf 和 equal 分别为原叶权、等层权累计。若指定原位置，site 在全域有观测时给出指定层和累计信息。无原树文件或实见叶不足时保留原因。按 code 判断零值或缺测，按 basis 的 keys 顺序复查原表。--sources 另给完整引用链。原 [p3 解释](../tel_explanations/README.md) 不变。

## 从运行追到借值路径

```sh
R=p20261229.5
"$P" -B -m tibo.ledger --release "$R" g80.records --row tbm000134 --sources
"$P" -B -m tibo.ledger --release "$R" g80.registers --row 2.1
"$P" -B -m tibo.ledger --release "$R" g80.sources --row ERR4180097.xml
for state in '?' 0 1
do
  "$P" -B -m tibo.ledger --release "$R" g83.results.comparisons --row no_same_name "$state"
done
```

ERR4180097 在三个旧版重现，同名借值的 donor 与受值材料不同。引用定位没有补出该材料的直接生活型判定。撤去同名借值后，根 0、进退等代价、其余未测仍未知，保留未知时 d4、d5 各有 18 类。若人为强置该材料为 0，两域各 41 类。强置 1 时分别 18 和 40 类。不能将后两种结果的并集当作保留未知时的结果。

## 复验及资料边界

```sh
"$P" -B -m tibo.study_distribution "$R" --delta
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -IB study/tel_layers/audit_scope.py
"$P" -B -m unittest tests.test_study_conditions tests.test_study_crosschecks tests.test_study_windows tests.test_study_explain tests.test_study_retests tests.test_study_layers
```

- 增量清单 38 份数据共 23,329,691 字节。全链清单 718 份共 278,304,090 字节。程序依赖沿用 [p4 说明](../../docs/research/207-tel-retests.md)。均不需要网站构建文件。另路 [audit_scope.py](audit_scope.py) 还使用 G76、G79 各自 independent/check.py。
- [校验代码](../../tibo/study_layers_checks.py)核回 G73 联合计数、G76 与 G79 的层和编号、G80 归档材料借值路径、G83 原条件权重、类集合差和端点偏好。G80 第三条记录仅核对归档定位、借值和组装标识，未由原件独立重建该条的取样登记。G80 外部来源的响应会变化。原作者的独立脚本和原件要求见各研究说明。
- 原树、外部响应正文和 Chen 补表未加入。须保留 [NOTICE](../../NOTICE.md) 及各项来源与许可，Chen 补表依 CC BY-NC 4.0。核对归档材料不能代替核原件，归档不表示已授权再分发。
