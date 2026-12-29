# 213　TEL 接续检查方案：层、权重与材料标识

2026-12-29 北京时间。已读 [G76](../../study/g76/README.md)、[G79](../../study/g79/README.md) 的结果及 [G80 方案](209-marine-identity-protocol.md)与当时三份候选表。这是归档前的事后核查，尚未登记新版本。保持 [p4](207-tel-retests.md) 和 [p3 解释](204-tel-explain.md) 原判。

## 跨表检查

记主键 B 为 version、panel、node、block、record，顺序与 G73 一致。以下按原字段匹配，禁止用行序或科学名代替标识。候选表在只含 Git 追踪和非忽略候选文件的副本上核查，后续定稿仍应以原作者确认和摘要为准。

| 表 | 候选行键 | 已试验的条件 |
| --- | --- | --- |
| G76 counts/layers | version、node、step | 125 行唯一，空登记层不能删除 |
| G76 counts/observed | B 加 position | 与 G73 cells 有观测的 5,142 行同键、同 locus。逐号合并 135,682 个层格，逐格回到 Kew × Z24 的 A、B、C、U 联合计数 |
| G76 和 G79 results/profiles | B 加 step | 各 1,504 行同键。两版 near_K、near_Z 对应 leaf_K、leaf_Z，总号数、原奇偶半号数一致 |
| 两份 results/summary | B | 各 56 行同键。计入同材料在不同处理中的复用 |
| G79 results/positions | B 加 window | 280 行，逐号位置和整层位置不同 |
| G79 results/differences | B 加 window、source | 224 行，正负和平号数相加等于相应位置行的实测号数 |
| G80 records、registers、sources | 各取 record、version、file | 当前 3、4、24 行各自唯一。G77 local/votes 中 tbm000134 的单位与 G80 一致 |

**待固化的反例。** 1,504 个累计格中，16 格无登记。其余按两版均判 C 为通过，1,186 格两种权重都通过，48 格仅原叶权，35 格仅等层权，219 格均未通过。更换权重可能双向改变判读。归档要逐项核对 first_C、stable_C 和 lost_after_C，并拒绝把无登记、无实测、半边不足和实测未过线合并。另需拒绝层序错位、U 从分母消失、奇偶号重排、原叶权被等层权覆盖，以及用全域通过填补中间失败。全域均通过不保证中间范围相同。

**材料证据单列。** G80 的 ERR4180097 在三个旧版的出现沿用同一运行。与另一份组装或 Chen 材料仅同名时保留各自单位、样本、来源和借值路径。要区分归档字段一致、外部原件复验和存在直接性状证据三个判断。外部文件摘要、可定位链接和引用许可逐项确认后才能选择附件。若无直接状态证据，禁止把公开身份登记用于补写 G77 的未知值。离线校验应由既有登记与允许复发的摘要独立完成，避免增加对网页构建文件的运行时依赖。

## 可执行核查

以下命令在候选副本执行，P 为项目 Python 的绝对路径。沿用[上轮目录范围](207-tel-retests.md)，另外加入当时 `git ls-files -co --exclude-standard 'study/g79/*' tests/test_legacy_weight.py tibo/legacy_weight.py` 列出的 9 个文件。

```sh
"$P" -ESB -m tibo.legacy_distance
"$P" -ISB study/g76/independent/check.py
"$P" -ESB -m tibo.legacy_weight
"$P" -ESB -m study.g79.independent.check
"$P" -ESB -m unittest tests.test_legacy_weight
"$P" -ISB study/g80/verify.py
```

G76 独立核回 25,632 个下界。G79 两项测试通过，旁路核回 10,608 个方向下界和 224 组差。G80 未传原件，当前脚本读取 site/data/catalog.json.gz 等已存材料，仅核归档连接。原树、采样记录、原工作簿复验须按相应研究说明另做。此轮没有据此复核外部来源或新增分类决定。
