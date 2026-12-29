# TEL 0.16.0 · 替换研究处理后，原成员组是否仍唯一

`p20261227.4` 是 2026-12-27 UTC 的本地研究资料，继承 [p20261227.3](../tel_constraints/README.md)。[G41](../../docs/research/164-panel-sensitivity-protocol.md) 保持分区与取样登记，每次换一项研究的处理，另两项仍用原处理。新增两项[事后对照](../../docs/research/170-tel-sensitivity-results.md)。没有改变旧分类或登记新的生物学事件。

[行式 TEL](public.tel.gz) · [等价 JSON](public.tel.json.gz) · [摘要](manifest.json) · [新附件和复合主键](bindings.tsv) · [研究方案与增补时点](../../docs/research/170-tel-sensitivity-protocol.md)

## 先看同一个目标

```sh
P=.venv/bin/python
R=p20261227.4
"$P" -m tibo.ledger --release "$R" i10-n27057 --view g40.strict.split --members
"$P" -m tibo.ledger --release "$R" i10-n27057 --view g41.z24-contracted.strict.split
"$P" -m tibo.ledger --release "$R" g41.history --row strict split i10-n27057
"$P" -m tibo.ledger --release "$R" tbg4d3b5dcc78e05b49016c --members
"$P" -m tibo.ledger --release "$R" i10-n01283 --view g41.z24-raw.strict.split --members
```

严格层原来唯一的 `i10-n27057` 有 28 个登记单位、40 条记录。换用 Z24 收缩处理后，27 或 28 个单位都可能，旧成员恰是上界，因而这一处理的唯一组树不显示它。另一个例子 `i10-n01283` 的 6 单位、8 条记录在 18 个历史视图里没有直接显示，却在六个处理中始终唯一且成员相同。原 G28 多解状态留在 `historicalExtension`。这次条件在 `followup` 下的 `plan.g41`。

`--view g41.处理.层.策略` 只返回该条件。各处理的 25 个可行视图沿用原登记的 22,005 个单位，基准复用 `g40.层.策略`。六种工作层完整分半要求均无解，只有 `split_deferred` 暂缓冲突双方和 `split_exclude` 仅保留排除两项诊断有树。不能把诊断当作通过主要求。去掉 `--view` 可按目标读六面和另列的事后对照。

## 按复合键追查

```sh
"$P" -m tibo.ledger --release "$R" g41.results.summary --row z24-retained working split
B=b49855e3ed099d2c17476
"$P" -m tibo.ledger --release "$R" g41.results.paths --row z24-retained working split i10-n00468 "$B" out i10-n00496 "$B" in --sources
"$P" -m tibo.ledger --release "$R" g41.overlap --row strict split
"$P" -m tibo.ledger --release "$R" g41.joint --row strict split
"$P" -m tibo.ledger --release "$R" g41.subsets --row strict split 24
"$P" -m tibo.ledger --release "$R" g41.residual --row strict split 24 i10-n25817 bb0886c28122edac50371
```

冲突查询会取被替换的研究在新处理下的判读，另两项取原判读。历史显示和处理稳定性的交集见 [overlap.tsv](overlap.tsv)，每个组的原始视图标识见 [history.tsv.gz](history.tsv.gz)。[joint.tsv](joint.tsv) 的 `all_unique` 指六个处理各自都唯一，`joint_unique` 指同时满足六套要求后唯一，均先扣除原已唯一的组。共同赋值只作诊断，不加入分类视图。

## 重算并核对档案

```sh
"$P" -m tibo.sensitivity_read --panel z24-raw --table members
"$P" -m tibo.study_sensitivity --out new-tel-sensitivity-tables
"$P" -SB -m study.tel_sensitivity.check --tables new-tel-sensitivity-tables
"$P" -m tibo.ledger --release "$R" --check
"$P" -m tibo.ledger --release "$R" --generate new-p4
"$P" -m unittest tests.test_study_sensitivity
```

输出请给新路径。表重算从前一版和 G41 原表读取。`--check` 从首版逐步重建并核对两种编码。全包有 60,408 个对象、232,451 条引用、415 个证据文件、124 个分类视图。重算使用归档判读、整数摘要、G40 原表和 G41 的增删或替换记录。仓库外的数字树、310,295,564 行替换整数带未在本命令重新生成。原始复核另见 [G41 独立计数](../g41/independent/README.md)、[约束与实例](../g41/constraints/README.md)。沿用 [G24](../topologies/README.md) 署名及 [NOTICE](../../NOTICE.md) 复用条件。
