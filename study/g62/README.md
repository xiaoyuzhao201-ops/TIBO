# G62 · 未解多叉会怎样改变海生转变的最简解释

2026-12-27 UTC · `g20261227.62` · [初案](../../docs/research/189-resolved-histories-protocol.md) · [代价比扩展](../../docs/research/189-resolved-histories-ratios.md) · [计数修订](../../docs/research/189-resolved-histories-counting.md) · [计算范围](../../docs/research/189-resolved-histories-domain.md)

**在固定的 362 单位、狭义海生原码、根态 0、进入和退出等代价时，原面板两层在所有允许的二叉细化下都至少需要两次进入。严格层原多叉上的 2 进 3 退不再是唯一可能的最优解释。** 细化只用于检验未解关系能容纳什么，不能用性状得分补画遗传分支。

## 原面板与敏感条件

[主表](results/primary.tsv)每行是一组允许位置和细化规则。代价是相应固定树上的最小值。范围在树与树之间取，保留每棵树的全部最优并列向量。工作层使用冲突两端暂缓的规则，严格层主项全硬可行。

| 位置条件 | 原多叉代价 | 二叉代价 | 最优进入次数 | 二叉同分集合类数 |
|---|---:|---:|---:|---:|
| 原面板工作层 | 4–5 | 4–5 | 2–5 | 11 |
| 原面板严格层 | 5 | 3–5 | 2–5 | 18 |
| 严格层另撤 *Maundia* 参照 | 5–6 | 3–6 | 2–6 | 41 |
| 严格层另撤 *Phyllospadix* 参照 | 5–10 | 3–10 | 2–10 | 740 |

严格层原面板共有 2,293,235,712,000 个带名位置安排，全部允许同样的 18 类最优集合。工作层按可达的最优集合和原多叉得分分成 7 类位置安排。这里的分数与类数都不度量样本支持。撤参照只改变成员判读的参照作用，参见 [G57](../g57/README.md)。性状、根和权重的其他组合单列，不能把这个下界外推给所有组合。

固定退出代价 1，进入代价 r 为正。含 1 次进入的最优解第一次出现，两层均在 r=7。到工作层 11、严格层 16 时，每棵树都至少有一个这样的最优解。**在临界点仍有并列**。例如 `q62-f46047a992ca58b02a55` 在 16 时，1 进 17 退和 2 进 1 退都得 33。该树可来自两个原位置安排。[四个实例](thresholds/crossings.tsv)含临界点前、当点、之后的精确代价与同分集。比较[原多叉](../g48/README.md)可见细化使首个临界点提前、最后一个推迟。代价比是模型输入。

## 同一棵树可能来自多个布局

- `placements` 以每个块的带名位置安排为单位。[布局分类](results/layouts.tsv.gz)给出每个安排能达到的同分集合类。`admits` 对同一类结果每个布局最多计一次，各结果之间可以重叠。
- `pairs` 把位置和对应的细化一起计。固定每个节点的 d 个有标记子枝，局部有 (2d−3)!! 种无序有根细化。未知叶仍有身份，不能因无值而删掉后不恢复计数。
- `trees` 以带名有根二叉树为单位计一次。试算中将前者当作树数，[小例](../../tests/fixtures/g62/placements.json)的 300 对只有 243 棵树。现已分列。不同布局可以生成同树，同一树的计分只取决于树和性状。两种口径可达集合一致，权重通常不同。

固定一棵细化树，同一目标候选成员集都含其锚点，又都在该树成枝，因此按包含排序。先检查各处取交仍可行，尤其核对多区域联合条件。若一个表示并非逐点最小，取与最小表示不同的最深节点。其子目标都不需要改动，差额只能是此处直接所挂的若干完整块。让这些块上移一步，留下来的成员仍成枝。主计数按最小合法子枝剔除重复，[独立算法](independent/canonical.py)沿第一次二分逐层检查多余的表示。[反向核查](../../tibo/resolution_inverse.py)从树恢复全部兼容位置数和最小表示。

[逐类计数](results/spectrum.tsv.gz)覆盖 74 个位置条件、8 种性状处理、3 种根和 3 档代价，共 5,328 组。两套算法按组合和按树分别核同全部 75,605 类，另有 72,362 行布局分类。对 1,825 处见证重查细化、反向恢复、去重与原性状得分，含 1,227 棵不同实例树。连续代价另核 1,776 项条件的开区间、端点、三档固定值和四个转折实例。`floor` 仅在一个高耗参照条件使用。下界处若有任何最优进入数不大于 1，程序拒绝裁剪。原多叉结果和未去重试算不得混作树计数。

## 复算

CHEN 按[原补表说明](../marine_inputs/README.md)准备。主表与[两套独立表](independent/)默认只核对现存结果。独立程序使用 G42 和 G57 的独立位置输入。复核范围包含算法与指定观测的一致性，不包含对性状编码完整性或假定生态代价的验证。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.resolution_query --layer strict --ratio 16 --example q62-f46047a992ca58b02a55
"$P" -SB -m tibo.resolution_query --reference tbu58aeca9b70144b22845b --counts
"$P" -SB -m tibo.resolution_query --verify --chen "$CHEN"
"$P" -SB -m tibo.resolution_results --chen "$CHEN"
"$P" -ISB study/g62/independent/census.py --measure pairs --chen "$CHEN"
"$P" -ISB study/g62/independent/census.py --measure trees --chen "$CHEN"
"$P" -SB -m tibo.resolution_thresholds --chen "$CHEN"
"$P" -SB -m unittest tests.test_resolved_histories tests.test_resolution_windows
```
