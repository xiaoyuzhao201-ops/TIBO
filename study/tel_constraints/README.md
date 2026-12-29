# TEL 0.16.0 · 多个成员要求能否同时成立

`p20261227.3` 是 2026-12-27 UTC 的研究资料，原登记时间早于[此次分发](../2026-12-29-review.md)。它继承 [p20261227.2](../tel_followup/README.md)，复查 [G40 原表](../g40/results/summary.tsv)，补全 [G37 事后研究](../../docs/research/162-tel-followup-results.md)的三段差值。

[行式 TEL](public.tel.gz) · [等价 JSON](public.tel.json.gz) · [摘要](manifest.json) · [增补表与主键](bindings.tsv) · [登记方案 161](../../docs/research/161-optional-members-protocol.md) · [核对范围及交接](../../docs/research/165-tel-constraints.md)

## 同一个组，局部与整层的结果可能不同

```sh
P=.venv/bin/python
R=p20261227.3
"$P" -m tibo.ledger --release "$R" i10-n00065
"$P" -m tibo.ledger --release "$R" g40.results.summary --row working split
"$P" -m tibo.ledger --release "$R" i10-n00069 --view g40.strict.split --members
"$P" -m tibo.ledger --release "$R" i10-n00069 --view g37.whole.strict
```

第一条同时返回 [G39](../g39/README.md) 单独检查 `i10-n00065` 时的成员范围，以及 G40 把所有组放在同一层时的状态。工作层单组有 64 种表达，但整层 46,912 条主要求遇到 19 对冲突，所以 `working/split` 没有树。暂缓卷入冲突的 22 条要求后，该组才在工作层的这一诊断条件中保留 64 种表达。严格层全体主要求可同时满足，该组仍有 512 种表达。逐组解数不能相乘。

| 成员要求 | 工作层 | 严格层 |
| --- | ---: | ---: |
| 原条件 `baseline`，沿用 G37 | 6,241 | 1,081 |
| 分半与全体同向 `split` | 不相容，19 对 | 1,468 |
| 暂缓冲突双方 `split_deferred` | 6,415 | 1,468 |
| 仅保留排除 `split_exclude` | 6,379 | 1,289 |
| 只要求全体过线 `all` | 不相容，174 对 | 不相容，10 对 |
| 全体过线再暂缓 `all_deferred` | 6,454 | 1,501 |
| 全体过线只排除 `all_exclude` | 6,408 | 1,308 |

数字为 22,005 个登记单位上，全部可行解都给出同一成员集合的非根组数。只有 `split` 是主要求。G40 两个基准层复用 `g37.whole.working` 和 `g37.whole.strict`。其余可行组合用 `g40.层.策略` 查询。第一条严格层新唯一实例 `i10-n00069` 由原本两种可能收紧到 6 个单位、10 条记录。原 G28 结果保留在 `historicalExtension`，本次条件见 `followup` 的 `plan.g40`。

## 从冲突追到材料

```sh
B=b49855e3ed099d2c17476
"$P" -m tibo.ledger --release "$R" g40.results.paths --row working split i10-n00468 "$B" out i10-n00496 "$B" in --sources
"$P" -m tibo.ledger --release "$R" tbm002004
"$P" -m tibo.ledger --release "$R" g40.counts.ledger --row i10-n00496 z24-loci I
```

材料 `tbm002004` 对应 Z24 编号 9131。上级 `i10-n00468` 的 O 问题在 235 个有值编号上得到 C 方向，两个分半各 123、112 个，均为 C，要求排除。下级 `i10-n00496` 的 I 问题在 158 个有值编号上得到 C，两个分半各 85、73 个，均为 C，要求纳入。下级纳入又通过 `i10-n00474` 要求上级纳入。O 和 I 分别检验纳入和排除所需的分割，两个 C 的含义不同。保留双方即可复现冲突，不据此判断材料真伪。

[成员边界](../g40/results/members.tsv.gz)的 `low`、`high` 都能按 `tbg` 标识加 `--members` 展开原始记录。[可行解实例](../g40/results/witness.tsv.gz)保留一种完整赋值，含其他赋值可以改变的组。只有[唯一组表](../g40/results/trees.tsv.gz)用于分类。

## 三段差值与复核

```sh
"$P" -m tibo.ledger --release "$R" scope37.decomposition --row 2 g33-c2d467617a732679a6a7
"$P" -m tibo.study_constraints --out new-constraint-tables
"$P" -SB study/tel_followup/check.py --decomposition new-deltas.tsv
"$P" -m tibo.ledger --release "$R" --check
"$P" -m tibo.ledger --release "$R" --generate new-p3
"$P" -m unittest tests.test_study_constraints
```

[完整差值](decomposition.tsv.gz) 的 `NS_*`、`SM_*`、`NM_*` 分别是 S−N、M−S、M−N。以早期版整数重算，不更改 p2 旧表。独立程序输出的未压缩字节与本表逐一相同。空格表示缺测。输出请用新路径。

本版共 59,607 个对象、231,352 条引用、99 个分类视图。重建使用版本清单、位点整数摘要、完整逐份判读、原登记和组间约束。未在 TEL 包内重建仓库外的原树和 G40 巨型整数带。相应说明与独立算法见 [G40 独立复核](../g40/independent/README.md)。署名和复用条件沿用 [G24](../topologies/README.md) 与 [NOTICE](../../NOTICE.md)。未推断新的生物学事件。
