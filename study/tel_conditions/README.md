# p20261229.1 · 有条件的研究结果

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [摘要](manifest.json) · [103 份新增附件的行键](bindings.tsv) · [核对记录](../../docs/research/193-tel-conditions.md)

本地研究版在 [p20261227.6](../tel_conflicts/README.md) 上追加 G46–G63 的 18 项计划和所选结果表。未更改原分类、分支判读、事件或旧版。材料来自各研究，来源与限制见 [NOTICE](../../NOTICE.md)及各研究说明。登记结果不构成审核升级。

## 同一问题的两个答案

在原面板工作层保留全部三项研究的要求时，19 对冲突使全硬条件无解。只有暂缓 22 个端点，才得到 6,415 个唯一组。表中空的 unique 保持为空。下面两条命令可以并列核查。按 bindings.tsv 第四列的字段顺序逐项传参，空串也要占位。附加 --sources 查看证据链。

```sh
P=.venv/bin/python
R=p20261229.1
"$P" -B -m tibo.ledger --release "$R" g46.results.summary --row g40 working 7 split
"$P" -B -m tibo.ledger --release "$R" g46.results.summary --row g40 working 7 split_deferred
"$P" -B -m tibo.ledger --release "$R" g49.results.joint --row strict
"$P" -B -m tibo.ledger --release "$R" g54.results.solutions --row strict split tbuf8473715781a38cf67ec
"$P" -B -m tibo.ledger --release "$R" g60.results.comparison --row 8670 --sources
"$P" -B -m tibo.ledger --release "$R" g61.results.cases --row g40 7 paired
"$P" -B -m tibo.ledger --release "$R" g62.results.primary --row g40 strict '' native 0 1:1
"$P" -B -m tibo.ledger --release "$R" g63.results.grades --row all paired literal 0 z24
```

## 离线复核

在项目根目录按 [requirements.txt](../../requirements.txt) 安装依赖。数据清单命令列出相对路径，包括继承的表、各版有序绑定、G37 八份二进制计数、数值树来源登记、G46 原要求矩阵和本版双编码与摘要。配套 Python 模块及最小输入见[离线核查](../tel_windows/README.md)。无需原始图片、补表工作簿、原序列或本机历史目录。重建整套声明时会重新验证父链，耗时高于单表查询。原始计数重做另见各研究复算步骤。

```sh
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m unittest tests.test_study_conditions
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -B -m tibo.ledger --release "$R" --generate new-conditions
```

--generate 在空目标写入两份编码和一份摘要。它不会打包输入材料。G46 规范副本只改表头，生成函数为 [normalized_requests](../../tibo/study_conditions.py)。手工核查时，工作层与严格层、原始与暂缓、最大与极大、未测与实测零须分开。
