# G56　同一棵树能否满足六个处理各自的极大要求

2026-12-27 UTC　`g20261227.56`　[登记和事后增补](../../docs/research/183-choice-intersections-protocol.md) · [结果、证明及边界](../../docs/research/183-choice-intersections-results.md) · [摘要](results/summary.json) · [逐表校验值](results/manifest.json)

工作层六个分半处理各自挑一份 [G44 极大方案](../g44/README.md)，有 **50,331,648 种搭配**。1,572,864 种可在固定的泽泻目 362 单位上共用布局，**8 种**能在完整 22,005 单位上共用赋值。其中 1 种使每面各自保留最多要求。严格层完整分半要求本来就有共同解。保留到不能再加叫极大，保留最多叫最大。工作层各面原始完整要求依然无解。

事后另查 [G40 仅全体稳健](../g40/constraints/README.md)。每种搭配都恰好能与其中一份极大方案并用，两层的全体最大方案均不可并用。再查 9 份实际可用搭配，工作层有一个目标 `i10-n09915` 只在合并两方要求后变成唯一。这里没有给任何原分支改名或升级，方案数和投影位置数也不代表生物学概率。

## 读表顺序

所有整层比较均以同层的 G37 目标和 G28 条件 2 为前提。分半比较先固定各面已有的方案，合并后不再放弃任何已保留要求。编号从零起。逗号串 `plans` 按 G40、Z24 保留、Z24 收缩、Z24 原树、OneKP 未收缩、Chen 收缩的顺序，连接 [G44 方案号](../g44/results/plans.tsv.gz) 的 `panel, layer, plan`。面子集 `mask` 也按该顺序从最低位排列。节点、块、单位和材料号见 [G28](../g28/README.md)。一条要求用 `node/block/action` 表示，入为 in，出为 out。

| 要查什么 | 表及连接方法 |
| --- | --- |
| 任意面子集能否共用整图赋值 | [subsets](results/subsets.tsv) 按 layer、mask。total 是搭配总数，consistent 检查共有要求的去留是否相同，local 要求核心有共同布局，compatible 要求整层有同一赋值，maximum 另要求各面选择均为本面最大 |
| 每份单面方案出现几次 | [support](results/support.tsv.gz) 按 layer、mask、panel、plan。零次的方案也收录。domain 连 [G44 位置](../g44/results/locations.tsv.gz) |
| 局部可共用、全图不相容的负例 | [pairs](results/pairs.tsv.gz) 选 placements 大于零且 compatible 为零的行。left、right 各为对应面保留的一条要求，至相撞处的路径在 [edges](results/edges.tsv)。端点次序可能相反 |
| 共同端点去留、额外端点和每面可用的模式 | [vertices](results/vertices.tsv)、[patterns](results/patterns.tsv.gz)。pattern 列出在共同端点中弃去的项，allowed 是能复现该模式的面。这部分是首轮后的结构检验 |
| 全六面搭配和此前共同条件 | [joint](results/joint.tsv) 按 layer、plans。与 [prior](results/prior.tsv) 对照。工作层原值取各面先暂缓再合并，严格层取完整分半。两者均回查 [TEL 170](../tel_sensitivity/joint.tsv) |
| 整图变量和目标 | [delta](results/delta.tsv.gz) 和 [bounds](results/bounds.tsv.gz) 只列较 prior 新被强制的变量和收窄的目标。[effects](results/effects.tsv.gz) 汇总跨方案变化。[unique](results/unique.tsv.gz) 列全体唯一组，locked 标记 G37 已唯一，prior 标记原共同条件下已唯一 |
| 根与核心布局 | [roots](results/roots.tsv) 以同层的精确根成员 ID 计数，core 为 1 时固定 362。prior 来自 [G52 共同根](../g52/results/intersection.tsv.gz)。[domains](results/domains.tsv) 汇总整套相同位置，choices 以竖线分开多个搭配。[positions](results/positions.tsv.gz) 按 layer、id、domain、block 读取最深父目标 |

### 事后另加 G40 全体稳健

- [whole](results/whole.tsv) 逐份六面搭配列 G40 全体极大方案总数、可并用数、可并用的全体最大数及七组均最大数。min_retained、max_retained 和 [whole_hist](results/whole_hist.tsv) 只数全体方案自己的保留条数。example 按 G44 分量序号写出每分量的一个选择。选法连接 [G44 components](../g44/results/components.tsv.gz) 的 g40、all、layer、component、choice。这个整数串与分半的 plans 属不同编号。
- [whole_edges](results/whole_edges.tsv.gz) 中 split 和 whole 指一条边的两端是否都在分半并集、是否都在全体条件内。同时为零表示仅跨条件才出现。[whole_choices](results/whole_choices.tsv.gz) 的 local 只说明该分量选择与固定分半搭配相容，另查 whole 表的全体必留要求是否有冲突。[whole_coverage](results/whole_coverage.tsv) 的 matches 是同一份全体方案能配多少份六面搭配，count 是这样的全体方案数。[whole_positive](results/whole_positive.tsv.gz) 列实例的全部真变量，未列的可选变量取假。
- [seven](results/seven.tsv) 中的 retained、unique、forced_in、forced_out 和 open 是加入全体条件后的七组共同结果。extra 开头的列和 narrowed 相对于该行对应的六面搭配。both、six、whole、only_joint 分别指两方各自唯一、仅六面唯一、仅全体唯一、相交后才唯一。maximum 要求七组各自最大。split_maximum 仅问前六面。对应 [差量](results/seven_delta.tsv.gz)、[边界](results/seven_bounds.tsv.gz)、[唯一组](results/seven_unique.tsv.gz) 以本行六面搭配为原值。
- [七组根表](results/seven_roots.tsv)、[位置类别](results/seven_domains.tsv)、[挂点](results/seven_positions.tsv.gz) 的分母仍取同一 G52 原共同根，便于和六面对照。若要直接比较六面、全体与七组的各自布局，见 [seven_overlap](results/seven_overlap.tsv)。
- [只在相交后才唯一的目标](results/seven_additional.tsv)、[逐块排除](results/additional_blocks.tsv)、[该目标的 127 个子集](results/additional_subsets.tsv) 对应最后追加的来源核查。第七位数值 64 指 g40-all。子集表对已得到的全树共解取其子条件，不给各子集再挑不同方案。
- [逐条判读依据](results/sources.tsv.gz) 按 layer、scope、panel、node、block、action 连接要求。provider、question、record、unit 连 [G40](../g40/scores/profiles.tsv.gz) 或 [G41](../g41/scores/profiles.tsv.gz) 原打分。direct 为 1 代表这份材料在相应规则下直接触发。0 不等于支持相反方向。列出有研究材料的读数，完整块成员以 G28 登记为准。

## 重算与自检

在库根执行。不需外部原树包、性状补表或生成网站。研究输入和原始许可见 [G24](../topologies/README.md)、[G41 独立核查](../g41/constraints/README.md)、[NOTICE](../../NOTICE.md)。合成反例仅在 [tests/fixtures/g56](../../tests/fixtures/g56/cases.json) 使用。

```sh
python3 -SB -m tibo.choice_intersections
python3 -ISB study/g56/independent/check.py
python3 -ISB study/g56/independent/whole.py
python3 -SB -m unittest tests.test_choice_intersections
```

第一条据原输入重算，核对逐表解压字节和清单。加 `--out new-g56-results` 可写到全新目录，已有目录拒绝覆盖。第二条从另一套全图求解器反向枚举并图极大集，第三条直接为每个全体方案分配标记位。原算法见 [输入](../../tibo/choice_intersections_input.py)、[搭配计数](../../tibo/choice_intersections_count.py)、[端点与树](../../tibo/choice_intersections_members.py)、[根位置](../../tibo/choice_intersections_domains.py)、[事后结构证明](../../tibo/choice_intersections_patterns.py)、[全体条件筛选](../../tibo/choice_intersections_whole.py)、[七组复算](../../tibo/choice_intersections_seven.py) 和 [证据回查](../../tibo/choice_intersections_sources.py)。

变量和成员摘要沿用 G44 无表头 ASCII TSV、LF。依次按 node、block 排列 possible_in 与 possible_out，按 node 排列 low 与 high。两项树摘要分别是唯一组和最小完整实例按项目规则重建的 Newick UTF-8 字节摘要。全体实例正项摘要按 node、block 升序列真变量，用无表头 ASCII TSV、LF。原始输入和原软件规则有共同依赖，独立算法通过只能验证这些条件下的重算。
