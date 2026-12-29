# TEL 0.16.0 · 可选位置与同分的性状解释

`p20261227.5` 是 2026-12-27 UTC 的本地研究资料，沿用 [p20261227.4](../tel_sensitivity/README.md) 与 [G42 方案](../../docs/research/166-placement-histories-protocol.md)。新增 [G42 位置证据](../g42/independent/README.md) 与[事后共同位置研究](../../docs/research/176-tel-histories-results.md)。一个取样可以有许多布局，同一布局又可能有几种同分解释。两种计数分开，均不作为生物学事件登记。

[行式 TEL](public.tel.gz) · [等价 JSON](public.tel.json.gz) · [摘要](manifest.json) · [附件与有序复合键](bindings.tsv) · [方案与事后增补记录](../../docs/research/176-tel-histories-protocol.md)

## 先选层和处理

```sh
P=.venv/bin/python
R=p20261227.5
"$P" -m tibo.ledger --release "$R" --history g28_strict --root 0 --cost 1:1
"$P" -m tibo.ledger --release "$R" --placements g40 strict native --sources
"$P" -m tibo.ledger --release "$R" --placements common working native
"$P" -m tibo.ledger --release "$R" --placements region-1 strict native --root free --cost 2:1
"$P" -m tibo.ledger --release "$R" g42.results.witnesses --row a42-0a482b1a239bd3634a18
```

- `--history` 保留 G29 固定树的结果。新增的 `--placements` 依次给处理、层和性状口径，默认根为 0、进入和退出等代价。严格层用 `split` 主要求，工作层原主要求在六项处理均无解，所有位置均限各面原定 `split_deferred` 暂缓条件。
- 单面可选 `g40`、`z24-retained`、`z24-contracted`、`z24-raw`、`onekp-uncontracted`、`chen-contracted`。面板计数固定 362 单位、576 条材料登记，原目标骨架保留 301 个锚点及 48 个附加块。原始判读口径见 [G29](../g29/README.md) 及 [G42](../../tibo/placement_results.py)。`native` 用狭义海生原码，`masked`、`one` 分别遮盖川蔓藻和假设其为 1，另有 `direct`、`screened`、`direct_screened`、`marine_broad`、`submerged`。根可取 `0`、`1`、`free`，代价可取 `1:1`、`2:1`、`1:2`。
- `common` 即 `region-0`，表示六套剩余整层要求都满足时的布局。`region-1` 和仅工作层有的 `region-2` 表示[相邻嵌套域之差](regions.tsv)。差集结果按同一代价及全部同分向量逐项相减，不把较大域的实例冒充差集实例。
- `spectrum` 每行是一类布局。三元组按实际根、进入数、退出数排列，竖线连接同一布局上的全部并列向量。`placements` 按带名叶布局计数，`fraction` 是在所选位置集中的精确份额，没有概率含义。每一原面类别的 `witness` 能按末条命令追查整棵实例树。

## 分开查共同赋值和第 363 个单位

```sh
"$P" -m tibo.ledger --release "$R" i10-n00065
"$P" -m tibo.ledger --release "$R" g42.joint --row working split_deferred
"$P" -m tibo.ledger --release "$R" g42.subsets --row working split_deferred 2
"$P" -m tibo.ledger --release "$R" g42.owners --row working split_deferred be2cac488b57d58b2d82c
"$P" -m tibo.ledger --release "$R" g42.extension --row working split_deferred
"$P" -m tibo.ledger --release "$R" g42.grafts --row strict split i10-n00065
"$P" -m tibo.ledger --release "$R" tbu07fccddb797fd96916a3
```

六面共同要求还允许根多 1 个单位。它只能直接挂在 `i10-n00065`。这项纯结构核对单列在 [extension.tsv](extension.tsv)、[grafts.tsv](grafts.tsv)，没有生成 363 单位的性状结果。各面各自允许的根成员范围可能更宽。

## 核对与重算

```sh
"$P" -m tibo.study_positions --out new-tel-position-tables
"$P" -SB -m study.tel_positions.check --tables new-tel-position-tables
"$P" -m tibo.ledger --release "$R" --check
"$P" -m tibo.ledger --release "$R" --generate new-p5
"$P" -m unittest tests.test_study_positions
```

输出使用新路径。全包共 60,453 个对象、232,610 条引用、454 个附件。124 个分类、4,212 个二元性状历史和 936 个生长型历史均未改动。`--check` 重建全部父版本，从归档要求复原位置和对照树，核对同分记录、实例布局、独立分布及差集。查询中的 `trait_rescored=false` 表示没有重新读取单份性状。若要从 Chen 原值重新评分，请按 [G42 独立复算](../g42/independent/README.md) 和 [取用条件](../marine_inputs/README.md) 取得同版原表。这里不重发原始编码。复用见 [NOTICE](../../NOTICE.md)。
