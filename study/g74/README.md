# G74 · 撤掉一份质体对应后，两次进入的代价窗口还在吗

2026-12-28 UTC · g20261228.74 · [方案](../../docs/research/201-marine-removals-protocol.md) · [汇总](results/summary.tsv) · [三叶要求](results/rules.tsv) · [逐区间与端点](results/windows.tsv.gz)

**Li 等 2021 的投影撤去 Ruppia maritima 对应后，严格两次进入的跨根代价比区间从 (1,3) 缩至 (2,3)。Li 等 2023 的投影撤去 Maundia triglochinoides 对应后，原有 (2,3) 区间消失。** 后一情景仍可在 r=3 时让每棵树至少有一个两次进入的最优解释，也有其他进入数并列。

r 指进入代价除以退出代价。严格两次进入要求固定根 0、固定根 1、根自由三种处理下，每一允许的去重整树的每个最优解释都恰有两次进入。没有指定发生边或退出次数。原面板、严格层、狭义原码、不撤核树参照均沿用 [G71](../g71/README.md)。下表每次只删一份质体样本与核树的对应，原树、取样及性状不动。[G57](../g57/README.md) 的撤参照属于不同处理。

| 来源与单撤情景 | 情景数 | 每树每解 2 进 | 每树至少一解 2 进 |
|---|---:|---|---|
| p21 全部 | 1 | (1,3) | [1,3] |
| p21-s0215、0216、0217、0218 各撤一份 | 4 | (2,3) | [2,3] |
| p21-s0219 至 0224 各撤一份 | 6 | (1,3) | [1,3] |
| li23 全部 | 1 | (2,3) | [2,3] |
| li23-s32 | 1 | 空 | [3,3] |
| li23 其余各撤一份 | 11 | (2,3) | [2,3] |

p21 前四份依次为 *Maundia triglochinoides*、*Posidonia australis*、*Cymodocea rotundata*、*Ruppia maritima*。[G68](../g68/README.md) 中 p21 单撤第四份已使等代价的 18 类全部恢复，但在其他代价比下仍有约束。固定根 0 时，只有单撤第四份才会把每树至少一解 1 进的门槛从 15 改回 16。两来源只比较共同科学名时，要求完全相同，严格窗口均为 (2,3)。

## 数据与实现

[原始样本代码和原图位置](../g65/plastid.tsv)、[来源与许可](../g65/README.md)、[名称对应及限制](../g68/results/links.tsv)。两份质体树可能重复使用材料，未确认独立标本支持。same_source 行没有足够的全等来源号三叶，状态为 untestable，仅保留无约束基线。counterfactual_Ruppia 强行替换不一致的种名，状态为 counterfactual，不作实证。first 对每个多重对应取单位号字典序第一项。两份 *Posidonia australis* 同属上层直接孩子，三份 *Zostera marina* 同属下层直接孩子。各组内均为固定的状态 1，交换同名直接孩子对局部计分保持双射。全树的补全倍数也不变，因此各固定代表选择具有同一分布。此论证仅限这些具体位置与当前编码。

[程序](../../tibo/marine_removals.py)复用 G71 去重与凸包算法，合并三种根的全部分界，分别检查每个开区间及端点。汇总按 source、case 查找。profile 对应逐区间表的 case 及三叶表的 profile；空规则 m02 在三叶表没有行。31 行对应 15 种不同的局部约束，共 3,035 个区间或单点。all_roots_only_2 和 all_roots_allows_2 表示上表后两列。连字符为空集，不表示缺测。G68 的 29 行已核对等代价类数、代价 3 与排除两次进入的树数比例；另两行与 G65 固定代表的同分集合分布核同。[独立定比检查](audit.py)使用 G71 的定比算法，在 13 个指定代价、15 种约束、3 种根共 585 项核同进入次数列。定比算法借用了总树数与三叶投影，不能独立验证转录。下一步可优先核查 p21-s0218 和 li23-s32 的材料来源。

从根目录执行。CHEN 见[取样输入](../marine_inputs/README.md)，完整资料版也可省略补表参数。主程序 --out 仅写新目录。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.marine_removals --chen "$CHEN"
"$P" -ISB study/g74/audit.py "$CHEN"
"$P" -SB -m unittest tests.test_marine_removals
```
