# TEL 0.16.0 · 分支复核与材料范围

本地研究资料 `p20261227.2`，2026-12-27 UTC。未经对外发布。继承 [p20261227.1](../tel16/README.md)，不改既有版本、默认查询或本地 `r20261227.21`。

[行式 TEL](public.tel.gz) · [等价 JSON](public.tel.json.gz) · [摘要](manifest.json) · [新增附件主键](bindings.tsv) · [事后方案](../../docs/research/162-tel-followup-protocol.md) · [结果与局限](../../docs/research/162-tel-followup-results.md) · [独立核对程序](check.py)

## 同一棵树为什么会读出相反方向

[G37](../g37/README.md) 有两道主问题在 Kew 2.1 自身范围稳健支持 XY，限制为与 3.0、4.0 共同可见的叶后却稳健支持 XZ。新做的 `plan.scope37` 把限制分两步。**仅取共同范围可测的位点编号，保留 2.1 的全部可用叶，两题已转成 XZ。** 再限制叶集仍会改变份额。撤去任意两个编号作事后复核时，两题只有一题仍能维持反向。

| 节点 | 原范围 N | 只限编号 S | 再限叶 M | S 最低 XZ 均值，撤一 / 撤二 |
| --- | --- | --- | --- | --- |
| `i10-n21335` | 50 个位点，XY | 8，XZ | 8，XZ | 59.8521% / 53.1607% |
| `i10-n38161` | 156 个位点，XY | 23，XZ | 23，XZ | 50.0003402% / 47.6194% |

对第二题，撤 5355 后仍略高于一半，同时撤 5355 与 5865 后不再过半。两题在更早的判读中都已退出工作层。这里讨论的是观测范围与判读，未推断枝条发生了生物学变化。所有范围按有值编号等权，未解留在分母。各版重用许多同一份材料。

```sh
P=.venv/bin/python
R=p20261227.2
"$P" -m tibo.ledger --release "$R" g33-c2d467617a732679a6a7 --gene 5355 --sources
"$P" -m tibo.ledger --release "$R" scope37.opposed --row 2 g33-c2d467617a732679a6a7 S
"$P" -m tibo.ledger --release "$R" g33-02c3cef1765a40ef9c4f --gene 4471
```

`followup` 保留每项研究的键。首条命令可见同一题的 Kew 1.1 缺区，计数为 `null`。Kew 2.1 原范围有 71,280 组四叶，XY、YZ、未解各实测为 0。第二条返回删一与删二见证及精确分数。第三条展示 [G35](../g35/README.md) 与 [G36](../g36/README.md) 唯一共用的一题。三个 GPWG III 处理与 Kew 3.0、4.0 同时可测 84 个编号，共有 28,834 次配对。再加入任一早期版，缺少共同 Z 取样，无一组能继续比较。

## 查分支和成员

```sh
"$P" -m tibo.ledger --release "$R" i10-n36051 --sources
"$P" -m tibo.ledger --release "$R" i10-n36051 --view g35.working
"$P" -m tibo.ledger --release "$R" i10-n36051 --view g37.working
"$P" -m tibo.ledger --release "$R" i10-n00065
"$P" -m tibo.ledger --release "$R" g39.results.bounds --row working split all
"$P" -m tibo.ledger --release "$R" tbg97af5686e8b13f8fff66 --members
```

- G35 复用 G33 的四棵树，保留独立判读。G37 新收起一个 407 锚点的工作组，第二、三条分别显示 `displayed` 与 `compatible`。严格层及两棵全材料树未变。
- [G38](../g38/README.md) 对两份 *Hydrolea* 作同位点替换。30 个主比较中 15 个双份支持 XZ，14 个双份未定，1 个仅第二份支持 XZ。取样与范围重叠，未改变 G37 的分类。单份、双份、均值分解和 [323 条五叶见证](../g38/witnesses/examples.tsv) 各自保留。
- [G39](../g39/README.md) 只问泽泻目这一个候选组能纳入哪些成员。工作层 362–368 个单位，64 种，严格层 362–372 个单位，512 种。工作层低界对应 576 条记录，高界 582 条。撤去 OneKP 收缩的事后替换另列 `posthoc`，两层各余 2 种。单组条件不能保证与其他组同时成立。未增设 G39 分类树。

## 复算和身份

```sh
"$P" -SB study/tel_followup/check.py
"$P" -SB study/tel_followup/check.py --decomposition new-deltas.tsv
"$P" -m tibo.study_followup_scope --out new-scope37
"$P" -m tibo.ledger --release "$R" --check
"$P" -m tibo.ledger --release "$R" --generate new-tel-followup
"$P" -m tibo --db review.sqlite ingest study/tel_followup/public.tel.json.gz --resources .
"$P" -m tibo --db review.sqlite export --release "$R" --format lines > review-p2.tel
"$P" -m unittest tests.test_study_followup
```

输出请用新路径。独立程序只用 Python 标准库，从 G37 整数和 G35、G36 数字树重算本次事后研究。第二条另列全部三段差值。第三条是主实现。第四条核对两种编码、旧版前缀、清单、外表及各研究定义下的推导。第五条只依赖原有表和代码，不需现有 TEL 压缩件。归档表之前的树及原论文数据如何重做，见各研究说明。SQLite 的 `branch_outcomes` 保留 G33 原判，后续条件可按绑定表复查。

新增 6 项研究、8 个分类视图、3 个实取成员集和 82 个证据文件。共 54,467 个对象、226,090 条引用，292 张 TSV 共 5,032,696 行。另一个文件是 [G37 的 8 个整数数组清单](../g37/counts/manifest.json)。数组分开核对大小、摘要和位序，未计入 TSV 行数。旧记录在原集合中按原序保留，仅更新研究包根及资料版本。分支复核没有写入 `events`，G33 的 11,764 项 `branchDecisions` 原样保留。

材料来源、署名和复用条件见 [NOTICE](../../NOTICE.md)及[研究记录](../../docs/research/162-tel-followup-results.md)。本地复核未重新鉴定标本或独立重建原论文的基因树。
