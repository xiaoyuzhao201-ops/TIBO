# p20261229.8 · 小支撤去与成员联合选择

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [清单](manifest.json) · [原表和行键](bindings.tsv) · [检验方案与记录](../../docs/research/231-tel-membership.md)

沿用 [p7](../tel_projections/README.md)，新增 [G72](../g72/README.md)、[G88](../g88/README.md)、[G91](../g91/README.md)、[G94](../g94/README.md) 共 37 张表、909,833 行。累计 76 个计划、758 份附件、14,286,028 行、60,895 个对象、234,016 处引用。124 个分类对象与 11,764 条分支判读不变。两类干预分别研究撤去参照角色和停用直接判读，不能把它们合成一次处理。

## 同样 26 种选择，能延伸几次

G88 合并六面的直接要求。按要求删除有 96 个包含极小方案，其中只有一个最省，需删 7 条。按记录停用则最少需 6 份，还会失去 1,222 条未直接冲突的要求。以下均固定这一个最少记录方案。停用不表示样本有误。

G91 的 27 个目标原来各有唯一成员，停用后每个单看都有 16 种。每一份可选单位在这些目标中只能沿一条祖先链出现。选一个最深目标或全部不取，每份有 28 种模式。四份之间在此投影内没有交叉限制，联合共有 28⁴ = 614,656 种。G94 再看从最少要求方案换为最少记录方案时变为可选的 2,364 个变量，覆盖 726 个节点、五个块。每个 G91 配置在这个范围内可以有多种延伸。范围外差异不另计。

下表只指定两个目标，另外 25 个目标自由。掩码 0 表示不取这四份可选增量，1、2、4、8 依次只取 tbm001601、tbm008235、tbm000017、tbm000084 所在的单位。每行 G94 数为全部匹配的 G91 配置在更大投影中的延伸数之和。

| i10-n00037 | i10-n00038 | G91 配置 | G94 配置 |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 1 | 137 |
| 1 | 0 | 26 | 78,501 |
| 2 | 0 | 26 | 67,267 |
| 4 | 0 | 26 | 80,556 |
| 8 | 0 | 26 | 78,364 |
| 0 | 1 | 0 | 0 |

子目标 00038 若取第一份，祖先 00037 必须也取。反向允许。取 1、0 时，第一份在 G94 有 573 个可选位置。G91 未涉及的 tbm002004 所在块还有 137 种，另三块各一种，合计 573 × 137 = 78,501。此处 0 表示约束不允许，缺少合法行键会报错。

从项目根目录运行[联合查询](extend.py)。重复 `--choose` 可同时约束不同节点，`--sources` 附来源链。输出各块在 G91 可用的 option 和在 G94 匹配的位置数。G91 未涉及的第五块 bit 为空，option 用原表空串。

```sh
P=.venv/bin/python
R=p20261229.8
for m in 0 1 2 4 8; do
  "$P" -IB study/tel_memberships/extend.py --choose i10-n00037 "$m" --choose i10-n00038 0 --sources
done
"$P" -IB study/tel_memberships/extend.py --choose i10-n00037 0 --choose i10-n00038 1
"$P" -IB study/tel_memberships/extend.py --prior --sources
"$P" -IB study/tel_memberships/extend.py
"$P" -B -m tibo.ledger --release "$R" g88.results.options --row record 0
"$P" -B -m tibo.ledger --release "$R" g91.results.pairs --row i10-n00037 i10-n00038
"$P" -B -m tibo.ledger --release "$R" g94.results.histogram --row 137
```

`--prior` 固定原 27 个目标的全部选择，G91 只余原配置，G94 有 10,058,137,603,052 个延伸。不指定选择时 G94 共 13,152,225,159,500 个配置。这里有 68,392 对投影内外的限制。计数不代表整层赋值数、树数、概率或独立样本量。

## 组、小支、等效条件和见证

G72 按原取样末端数 2–8 选出 14,871 个完整小支。每次只撤掉其中已匹配的参照资格。等效条件类按实际小支计重，零撤对照不增加小支数。原组是 G40 新增的组，先前通过指同时通过 G49、G54、G69。

| 层 | 等效条件类 | 全硬可行小支 | 原组 | 本次始终保持 | 先前通过 | 继续保持 | 失效组 | 涉及小支 | 组与小支配对 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 工作 | 1,634 | 0 | 174 | 23 | 63 | 19 | 44 | 70 | 85 |
| 严格 | 1,558 | 14,868 | 387 | 32 | 121 | 24 | 97 | 169 | 210 |

工作层按当次暂缓后诊断，限定全硬可行时的保留组数留空。严格层三种小支撤去后整层无解，其余仍可见全部 97 个失效组的反例。两层 295 个配对涉及 210 个不同小支，均从成员唯一变成不唯一。

588 行供票位置包含重复引用。撤去条件按来源、原因节点、单位、问题和撤去末端去重后有 424 种。413 种因整侧为空而不可测，11 种仍可测。另有 279 种原始判读。逐号表含 11 × 353 = 3,883 行，保留原次序和奇偶分半。未测不能当作反对票。

```sh
"$P" -B -m tibo.ledger --release "$R" g72.results.summary --row working all --sources
"$P" -B -m tibo.ledger --release "$R" g72.witness.states --row working i10-n00142 i10-n00143 --sources
"$P" -B -m tibo.ledger --release "$R" g72.independent.materials.markers --row z24-loci i10-n39912 tbue3906f52620d6032fcb9 O 972,973,974 0 --sources
```

## 离线复验

```sh
"$P" -B -m tibo.study_distribution "$R" --delta
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -EB -m unittest tests.test_study_memberships
```

增量使用固定摘要的 p7 规范 JSON，共 64 份数据、31,018,574 字节。全链重建父版，共 785 份数据、285,105,927 字节。两者均不依赖网页。另需的代码和独立复核边界见[检验记录](../../docs/research/231-tel-membership.md)。上游资料和使用条件见 [NOTICE](../../NOTICE.md)。没有附原始编号树或外部工作簿。
