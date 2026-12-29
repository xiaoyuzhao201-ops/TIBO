# G52 · 改变投影根的成员，原有叶布局还在吗

2026-12-27 UTC，`g20261227.52`。[登记和增补时间](../../docs/research/179-root-domains-protocol.md) · [分析与边界](../../docs/research/179-root-domains-results.md) · [结果摘要](results/summary.json) · [逐表摘要](results/manifest.json)

固定 [G42](../g42/independent/README.md) 的原目标和取样，遍历六个处理、两个层次所有可行的根成员集合。一个布局给每个带名单位指定唯一的父目标。**每定下一个根集合，添叶和删叶都与原 362 单位的布局逐一对应。** 但若把不同根集合混在一起，同一个 362 单位布局一般会出现很多次。这一区别在 [projections](results/projections.tsv.gz) 与 [fibers](results/fibers.tsv.gz) 中分别报告。所选集合均为条件性表达，没有改动 G29、G37、G40 或 G42 旧结果。

| 层与原规则 | G40 及其他四个处理，各自允许的根集合 | OneKP 未收缩 | 六面共有 | 最大单位与记录数 |
| --- | ---: | ---: | ---: | ---: |
| 工作，各自先暂缓冲突 | 64 | 2 | 2 | 368 单位，582 条 |
| 严格，原分半要求 | 512 | 2 | 2 | 372 单位，586 条 |

工作层主要求在每面都无解。暂缓在原整图上执行一次，不随所查根或叶位置改变。这里的 64 或 512 是根集合数，不能与布局数、单位数、研究次数混用。

## 直接查询

库根运行，无需陈氏补表、原始树包或数据库。

```sh
P=.venv/bin/python
"$P" -m tibo.root_domains_read --layer working --root high
"$P" -m tibo.root_domains_read --layer strict --root high --at b91806b913ecd9d48000d i10-n00065
"$P" -m tibo.root_domains_read --layer strict --panel onekp-uncontracted --root tbg17d5d7be1ecd248cfa4d
"$P" -m tibo.root_domains_read --layer strict --panel chen-contracted --root low --at b651e9a69b6e6eaf86eff i10-n00145
```

`--root` 接受 `low`、`high` 或 [roots](results/roots.tsv.gz) 的完整 `tbg` 编号，`--panel` 默认 `g40`。第三条的 372 单位集合在本层存在，但 OneKP 未收缩这一处理不允许，故返回 `applicable=false`。不会生成一棵不符合条件的树。额外指定 `--example` 时取每块可用的最浅位置，`--at 块号 目标号` 则固定一个指定挂点。两者均构造带名 Newick 实例，并回到原始整层要求、祖先蕴涵和同胞互斥检查完整赋值。实例只供核对。

## 数据连接

所有父节点和块均用原有标识。每张表按层引用自己的骨架。工作层简记 `working/split_deferred`，严格层为 `strict/split`。逗号分隔可复用的 ID。空列表确为空，不能把不可行条件的空白当成零。

| 问题 | 表 | 查找字段 |
| --- | --- | --- |
| 原分半可行性、暂缓数、根上下界和布局总数 | [conditions](results/conditions.tsv.gz) | layer, policy, panel |
| 根集合实际增加了哪些块、单位和原记录 | [roots](results/roots.tsv.gz) | layer, policy, id |
| 取该根时的布局数、外部最小解新增项 | [cases](results/cases.tsv.gz) | layer, policy, panel, id |
| 每个补入块允许挂在哪里 | [owners](results/owners.tsv.gz) | 同上加 block |
| 删叶后的重合、缺失和新增 | [projections](results/projections.tsv.gz) | layer, policy, panel, id |
| 不固定根的原像数及投影去重 | [fibers](results/fibers.tsv.gz)、[support](results/support.tsv.gz) | 前者按 panel, roots, extensions，后者按实际允许的 panels，均限同层同规则 |
| 相同根与任意根的投影比较 | [comparison](results/comparison.tsv.gz)、[intersection](results/intersection.tsv.gz) | layer, policy, panels，后者再加 id |
| 共同的根外安排 | [exterior](results/exterior.tsv.gz) | layer, policy, panels |
| 新要求加入之前的候选与精确数 | [baseline](results/baseline.tsv.gz)、[baseline_owners](results/baseline_owners.tsv.gz)、[root_options](results/root_options.tsv.gz) | layer，后两者再加 block |
| 原两段限制与容斥展开 | [stages](results/stages.tsv.gz)、[terms](results/terms.tsv.gz) | layer 和 node 或 mode |

## 重算

```sh
"$P" -m tibo.root_domains
"$P" -m tibo.root_domains --out new-g52-results
"$P" -m unittest tests.test_root_domains
python3 -ISB study/g52/independent/check.py
```

首条只核验逐表未压缩字节与清单。第二条用新目录，遇已有目录拒绝覆盖。原始材料通过 [G28 单位登记](../g28/results/units.tsv.gz)、[G37 决策](../g37/results/)、[G40 要求](../g40/scores/)、[G41 单项替换](../g41/scores/)、[G42 位置表](../g42/positions/)定位。程序见[输入核对](../../tibo/root_domains_input.py)、[原图计数](../../tibo/root_domains_baseline.py)、[条件投影](../../tibo/root_domains_space.py)、[跨面重合](../../tibo/root_domains_compare.py)、[整图对照](../../tibo/root_domains.py)和[逐组读取](../../tibo/root_domains_read.py)。只读材料标识及树上位置，未取单份性状，不据布局数推断分类置信度或海生转变。来源、原始处理和复用条件见 [G24](../topologies/README.md)、[G41 核验](../g41/independent/README.md)及 [NOTICE](../../NOTICE.md)。

最后一条是[独立路径复核](independent/check.py)，从 G40 独立图按实际可达目标集合计数，逐行比对根、条件、挂点、投影、跨面相交及原图的可选根块。原图计数无需调用主算法的容斥式。
