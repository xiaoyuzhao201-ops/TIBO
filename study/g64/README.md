# G64　剩下的冲突落在哪些记录上

2026-12-28 UTC · g20261228.64 · [事前方案](../../docs/research/191-residual-protocol.md) · [来源与口径](../g41/splits/README.md) · [G61](../g61/README.md)

三处同时取基准 A 后，三种 Z24 替代处理仍有 30、7、22 对不相容要求。**每对都可由同一条登记记录单独触发两端。每一对至少一端是下列四处的纳入要求。** 只删相应纳入要求，三面都剩零对。只删对应排除要求，仍剩 26、6、19 对，因另一个节点仍在施加约束。G40、OneKP uncontracted、Chen contracted 原已剩零对。[六面汇总](results/summary.tsv) · [每对、共同记录和传播路径](results/edges.tsv.gz)。这些是选例后的删边诊断，不提供撤回某种方向的独立依据。

## 过线可以有两种来源

以 Z24 主处理为起点，按相同问题和材料配对。只补充可测编号而保留共有编号旧份额，记为 scope_only。只更换共有编号的份额，记为 shares_only。每次都使用原位置分半，未解四叶进分母，实测编号等权。全体、偶半、奇半各在任撤一个实测编号后仍有同一反向严格过半，方可触发。O 反向要求排除，I 反向要求纳入。块内各要求可以由不同记录给出。[变量表](results/variables.tsv) 的 shared 列给出独自同时触发两者的记录。

| 节点 | 块前缀 | 同时触发的记录 | retained | contracted | raw |
|---|---|---|---|---|---|
| 02923 | b2e108 | tbm001601 | 是 | 否 | 是 |
| 08258 | b5e0c1 | tbm008235 | 是 | 是 | 是 |
| 08258 | bdef9f | tbm000084 | 是 | 否 | 是 |
| 08258 | bec33a | tbm008561 | 是 | 否 | 否 |

主处理四处均未同时触发。按表头顺序，仅补编号得到 0、1、1 处，仅换共有份额得到 4、0、4 处。08258 的 bec33a 与 G43 的 08415 复用同块同材料，节点不同。其余三份同块记录都支持排除，均不能独自触发这里的纳入。见[七份来源登记](results/materials.tsv)，record 连 [G28 记录](../voucher2/incidence.tsv.gz)，sample 和 row 连[核样本表](registration/samples.tsv)。凭证空白表示此字段未提供，独立标本数未认定。

* tbm008235 的 I 奇半 B 下界原为 1/2。retained 的 6782 号中一个 U 变为 B，下界升至 18/35。contracted 多出 5716、6494 两号，后者落在奇半并全投 B，奇半升至 37/72。raw 兼有两者，达到 19/36。两种改变各自足以过线，但使用同一材料。
* tbm008561 的 I 奇半也从 1/2 升到 27/52，同样涉及 6782。raw 另多一个偶半的 7174 号，全投 A，偶半从 14/27 降到 1/2，恰好不能过线。新增编号可以抵消共有编号上的变化。原始树处理同时改变采样和分割，混合窗口只是诊断，未声称存在对应发表树。

[分半 B 下界](results/limits.tsv) · [各号变化清单](results/changes.tsv) · [全判读](results/profiles.tsv) · [G41 已知四叶变化](../g41/constraints/README.md)。profiles 键为 panel、node、block、question、record、window，limits 另加 half，changes 去掉 window。原整数在 [cells](counts/cells.tsv.gz)，用 position、locus 定位，xz、xy、yz、u 分别为 A、B、C、U。只重算剩余边所用的端点，不能据此推断其他未受检变量的结果。

## 复算与交接

[数字树 r1](../topologies/README.md) 的 data 目录记为 T。只有第一步需要数字树与 C++17。默认均验证本地结果，另存用 --out 新目录。上游 [Zuntini 等数据](https://doi.org/10.5281/zenodo.10778207) 和 [许可说明](../../NOTICE.md) 沿用原范围。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.residual_counts --trees "$T"
"$P" -SB -m tibo.residual
"$P" -ISB study/g64/independent/check.py
"$P" -SB -m unittest tests.test_residual
```

四处理 86,132 格来自核过独立 G40/G41 整块摘要的重放。[独立复查](independent/check.py) 逐次实际撤号检验 732 行判读，与 G41 旧表交叉核对 28,946 格的可测性和方向份额，并从 G61 单份来源及 G44 原图核对剩余边。机器核验，未增加生物学重复，未改旧版。下一步在 [G67](../g67/README.md) 检查不看基准方向的参照撤除。

[登记摘录](registration/samples.tsv) 只留本题所用的 Zuntini 等[来源](https://doi.org/10.5281/zenodo.10778207)字段，row 定位原补表行。署名与 CC BY 4.0 沿原项目说明。若本地另有完整核样本母表，计算时同时核对所选各行。
