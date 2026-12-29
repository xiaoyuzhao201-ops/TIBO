# p20261229.7 · 五叶、供值材料与同优集交集

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [清单](manifest.json) · [行键](bindings.tsv) · [协议与复验](../../docs/research/225-tel-projections.md)

在 [p6](../tel_combinations/README.md) 后新增 [G85](../g85/README.md)、[G89](../g89/README.md) 和 [G92](../g92/README.md)。新增 10 表、13,583 行。累计 72 个计划、721 份附件、13,376,195 行、60,846 个对象与 233,860 处引用。原 124 个分类对象和 11,764 条分支判读保持不变。

## 为什么两个 41 只共有 33

仅限原码、严格层、根 0、进退等代价的去重带名树。计数对象是某树上全部同优进退向量组成的集合，不能把向量逐条分开计数。

| 位置域 | 条件 | 类数 | 相对原域新增 | 新增中属于 G77 原新增的类 |
| --- | --- | ---: | ---: | ---: |
| d4-092 | 原域 | 18 | 0 | 0 |
| d4-080.092 | G69 在两项研究各撤一个指定参照角色 | 41 | 23 | 15 |
| d5-092.101 | G77 撤去 Z24 提出要求的资格 | 41 | 23 | 23 |

两种改动都没有失去原来的 18 类。共有 18 + 15 = 33 类，各有 8 类独有。G69 的两个见证达到同一投影，不能视作两次独立观测。各自满足 G86 完整目标的树所占份额为 208/103075 与 608/20400765。这些份额不表示实际发生的概率。

从根目录执行下列命令。第一条查询读取公开表，核算上述汇总，不重新生成 G69 的逐类树数。第二条原表查询中的 1 与 11 属于原码条件。第三条与第四条分别保留三端未知并换用两种证据口径。

```sh
P=.venv/bin/python
R=p20261229.7
"$P" -IB study/tel_projections/compare.py --sources
"$P" -B -m tibo.ledger --release "$R" g92.results.histories --row d4-080.092 native 1 11 --sources
"$P" -B -m tibo.ledger --release "$R" g92.results.histories --row d4-080.092 no_same_name '?' 00
"$P" -B -m tibo.ledger --release "$R" g92.results.histories --row d4-080.092 direct '?' 00
```

terminal 为 tbm000134 的编码。筛选口径下的 1 是人为假设。restore 两位依次对应 tbm014956、tbm014957，0 表示不补值、保留未知。direct 限作者取样及共用运行，不能据此主张野外实测。G92 各行的 added、lost 都按**相同编码**的 d4-092 比较，overlap 始终与 **G77 原码新增的 23 类**求交。改变编码后不可直接套用上表的 18 + 15。

另备 Chen 补表并将 CHEN 指向原档，可运行下列命令。[比较程序](compare.py)将按 G83 首裂法重建 d4-080.092 的原码直方图，与冻结摘要逐项核对，列出 15 个共同新增及两侧各 8 个独有的同优集。完整 110 条分布和两见证各四步投影另由第二条命令复核。

```sh
"$P" -IB study/tel_projections/compare.py --chen "$CHEN"
"$P" -ISB study/g92/audit.py "$CHEN"
```

## 区分登记、借值和无观测

```sh
"$P" -B -m tibo.ledger --release "$R" g89.results.links --row tbm014956
"$P" -B -m tibo.ledger --release "$R" g89.results.links --row tbm014186
"$P" -B -m tibo.ledger --release "$R" g89.results.links --row tbm014287
"$P" -B -m tibo.ledger --release "$R" g85.results.profiles --row z24-loci i10-n00496 b49855e3ed099d2c17476 tbm002004 native
"$P" -B -m tibo.ledger --release "$R" g85.results.profiles --row z24-loci i10-n00496 b49855e3ed099d2c17476 tbm002004 paired
"$P" -B -m tibo.ledger --release "$R" g85.results.summary --row g40 native joined in
"$P" -B -m tibo.ledger --release "$R" g85.results.summary --row g40 native joined out
```

- tbm014956 通过同名借用 tbm014186 的值。二者单位和样本不同。tbm014287 的样本号可关联供值者，但没有自己的性状矩阵。G69 中挂点放宽的是供值块。
- tbm002004 在原样上可测，joined 为 0 表示未达到联合门槛。paired 没有可用的共同观测，available 为 0，joined 留空。未测时保留原要求。
- 在 G40 原工作层假设只暂缓直接冲突的纳入要求，剩余冲突确为 0 对。只暂缓相应排除要求则剩 16 对。余数不能判定性状或分支真伪。

## 增量与全链

```sh
"$P" -B -m tibo.study_distribution "$R" --delta
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -B -m unittest tests.test_study_projections
```

增量只需 40 份数据，22,839,653 字节，以程序固定的 p6 规范 JSON 摘要为起点。全链 747 份，279,834,497 字节，重建父版。均不需要网页、外部响应正文或工作簿。代码另列于[核验说明](../../docs/research/225-tel-projections.md)。独立原件检验的依赖和许可见三项研究说明及 [NOTICE](../../NOTICE.md)。没有随包附送原树、Chen 补表或 ENA 原始响应。
