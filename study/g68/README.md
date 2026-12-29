# G68 · 一处取样对应能否改变海生转变的代价下界

2026-12-28 UTC · g20261228.68 · [方案](../../docs/research/195-marine-identities-protocol.md) · [删样与共同覆盖](results/scenarios.tsv) · [对应](results/links.tsv)

**仅撤去 Li 等 2021 的 Ruppia maritima（p21-s0218）同名对应，[G65](../g65/README.md) 的 7 类就恢复为 18 类。两份质体树只比较共同科学名时，三叶要求相同，均为 18 类。** 这组差异不能单凭两棵树支持不同的海生历史。两树都没有在本次公开来源号比对中提供足够的同份材料证据。

沿用 G65 的原面板、严格层、狭义原码、根 0 和等代价。删除的是一份质体取样的跨树对应，原核树取样与性状保持。每一行的 local_pairs 是两处细化组合数，score3 统计最低代价恰为 3 的组合数，excludes_two 统计所有最优解释都没有 2 进的组合数。untestable 行保留无限制基线，只表示没有可检验三叶。无解则记 incompatible；本批实测未遇到。

| p21 对应 | 同分集合类数 | 有树达到代价 3 | 每树容纳 2 进 |
|---|---:|---|---|
| 全部 | 7 | 否 | 是 |
| 撤 Maundia triglochinoides | 14 | 否 | 否 |
| 撤 Posidonia australis | 14 | 是 | 否 |
| 撤 Cymodocea rotundata | 14 | 是 | 否 |
| 撤 Ruppia maritima | 18 | 是 | 否 |
| 单撤其余任一 | 7 | 否 | 是 |

## 哪些关系不可少

[16 条三叶](results/rules.tsv)属于上层 i10-n00092。x、y 在 z 之外先成枝，编号可按三个孩子回查 [G65 逐条来源](../g65/results/triples.tsv)，x、y 顺序可互换。只约束上层，穷尽其 65,536 种规则子集，无解数为零。下层全部放开。

- **排除代价 3 当且仅当包含 t05 或 t07。** 这两条皆来自 p21-00436。*Cymodocea rotundata* 所在孩子 i10-n00101 和 *Ruppia maritima* 的共同祖先不含所选 *Posidonia australis*。两个编号仅反映后一名称的两种登记对应。49,152 个子集满足。这一必要性限于上述规则库。
- 每棵树容纳 2 进有 45,024 个充分子集，按集合包含关系取极小后剩 44 个。完整得到 G65 的 7 类有 37,392 个充分子集，极小者 36 个。两种性质均最少 3 条，极小者也有 4 条。例如 t01、t02、t05 已足够保留恰好 7 类；t01、t03、t05 仍有 9 类，且每树允许 2 进。见[极小清单](results/minimal.tsv)与[汇总](results/properties.tsv)。多个关系可能源自同一节点，不能解释为独立遗传证据数。

## 名称和身份的边界

[质体树与来源](../g65/plastid.tsv)的 22 份原样本与上层 34 个单位逐项比对。[目录](../../site/data/catalog.json.gz)的 rows 从 0 起第 10 列在这些单位中未与对应的质体表代码全等。p21-s0216 的 BYQM 与 tbm014287 的 OneKP 代码相同，后者公开字段为 ERS1829767。这条线索不能单独提供可比较三叶，详见 [G58](../g58/README.md)。字段口径不同会漏配，无全等不推定为不同标本。两份质体来源中 NC_036014 和 NC_036014.1 的重合风险仍保留。

以 [Govaerts 主编、Kew 的 WCVP](https://doi.org/10.34885/egs6-cp24) 2026-06-04 版为名称检查，来自 wcvp_names.csv，项目归档包 SHA-256 为 d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa。[CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)，项目选取种级精确拼写的[六列摘录](names.tsv)，保留行号。30 个不同拼写中 29 个命中。未命中 *Potamogeton intortusifolius*；没有删除杂交符号以强行匹配。*Cymodocea serrulata* 的异名记录指向已在该登记内的 *Oceana serrulata*。按命中记录的接受号核查，22 个原标签的对应单位集合均不变。此核查仅针对库内摘录，不判定无同名异物或异名遗漏。

*Ruppia maritima* 与 *R. brevipedunculata* 在该版种级接受号分别为 308804 和 492822。li23-s25 没有可投影的同名单位。若强行把它当成 p21-s0218 的名称，反事实下也会得到 7 类。此行专门检验替换的影响，不能作为追加支持。未用名录填补遗传关系。

## 复核与交接

[主程序](../../tibo/marine_identities.py)按每棵上层树实现的关系掩码合并计分，再对超集求和。[独立程序](audit.py)用逐叶插入寻找具体反例，向下封闭反例、向上封闭极小充分集并检查不交且覆盖。三项均核对全部子集，共用三叶和 G65 下层深度分类。下一步可核查原样本 F1007 的实物或运行依据。代价与根的敏感性另见 [G71](../g71/README.md)。

从仓库根执行，CHEN 见[说明](../marine_inputs/README.md)。完整资料可省略 --chen 并另加 --original 检查 WCVP 摘录。主程序 --out 仅写新目录。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.marine_identities --chen "$CHEN"
"$P" -ISB study/g68/audit.py
"$P" -SB -m unittest tests.test_marine_identities
```
