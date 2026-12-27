# 查询同一版 TEL 中的历史假说

[EventAlgebra](../../tibo/event_ops.py) 接受通过校验的单个文档。查询期间把输入和返回的记录视为只读。不同发布版、不同树和不同研究的对象须先校准。所有返回值均可写为 JSON，未知标识和未取样的末端触发 `ValueError`。

```python
from tibo.research import assemble_current as assemble
from tibo.event_ops import EventAlgebra

ops = EventAlgebra(assemble())
pair = ops.compare_taxa("ma10", "s01", "s04")
print(pair["shared"], pair["mrca"])
print([(r["id"], r["both_stem"]) for r in pair["independent_origins"]])
print(ops.decompose("e01")["composition"])
```

在海草研究摘录（本地 `docs/research/01-seagrass.md`）对应的 ma10 上，s01 与 s04 的最近共同祖先是 ma10.four。两条展示路径都经过 e05 所在的 ma10.core 入边。这条边更早，`on_mrca_stem` 为假，不能以 e05 单独诊断这个末端对。s05 也在该边以下，却不在 e05 的取样外延内。r04 连接两个谱系范围的假说，r07 连接两条明确定位的发生。两条关系的证据及定位精度分别返回。

## 查询的粒度

| 调用 | 可回答的问题 |
| --- | --- |
| `compose(ids)`、`decompose(id)` | 从一个或多个根沿 includes 可以到达哪些记录？哪些组成边通往同一个子事件？ |
| `constraints(ids)` | 哪些假说被声明早于、需要或继承自其他假说？哪些条件仍需检查？ |
| `compare(left_ids, right_ids)` | 两个有序列表是否完全相同？忽略顺序后，根、递归事件、A 级发生、差分描述和缺口分别有哪些交集？ |
| `equivalence(change_a, change_b)` | 两条差分记录能否在声明的参考版本和方向下比较？ |
| `path(tree, taxon)` | 在这棵树上，从根到该取样末端经过哪些分支和定位？ |
| `compare_taxa(tree, left, right)` | 哪些发生在取样允许范围内共用同一入边？两侧各自的假说间是否有明确独立起源记录？ |

### 组合与顺序

对根列表 R，组成图取 R 在 includes 上的自反传递闭包，保留所经边的 ID。合并两个根列表的图得到对应子图的并，故图并结合、幂等。原列表的连接保序、有重复，空列表是单位元。只有图并忽略重复。A 级 `occurrences` 以发生 ID 为键；B、C 的缺口保存在 `gaps`，B 级挂接的差分另列在 `unresolved_changes`。不会沿 associated、causes 或 inherits 把其他记录纳入组成图。

`precedes`、`requires`、`inherits` 各自求可达集，允许中间点落在查询集外，`closure_edges` 给出可回查的关系 ID。可达表示一条关系链，不能把间接依赖当成直接功能证据。依赖环单列，不产生时间次序。`missing_requirements` 表示查询集合没有列入的依赖。条件边保留原断言。exclusive 和 competes 分别列为互斥冲突和备选解释。所有关系都是文档中的断言，查询不裁决证据充分性。

`order_violations` 输出与给定顺序相反的 [应先发生, 应后发生] 对。列表比较只检验调用者给出的根次序。分支比较按 `nodes` 顺序查 `branches`，同一枝内部不自行定序。simultaneous、unordered 保留原关系，不推导时间先后。未发现逆序也不能证明存在可执行的状态转移。

### 差分与映射

集合结果共用 `shared`、`union`、`left`、`right`，后两项分别是左右单侧差集。`same_path` 只比较输入的有序发生标识。差分描述键取文档内参考 ID（绑定版本）、坐标体系、区间、方向、类型和两个明示状态。每类用本次查询中字典序最小的差分 ID 标识，`members` 保存成员。两个独立的发生可以共享同一差分，结构事件的描述相等仍不能证明所有断点一致。observed 与 inferred 的语义分别列出，未确定的状态不参与确定性等价。

跨参考仅检查两参考间已有的 homologies 记录。要求两端分别唯一命中同一映射、有支持且无质疑、exact、等长、完整覆盖、字母表一致。对源区间 [s,t)、目标区间 [u,v)，正向投影平移 u−s，反向将 [a,b) 投到 [v−(b−s),v−(a−s)) 并切换描述方向。仅核对已记录的方向和字面值，不生成序列。插入间隙在相邻映射边界可能有多个命中。多个、部分、无命中及方向不合分别保留原因。通过的跨参考比较只报告 `compatible`，不做传递合并，不改变原发生 ID。

[TEL 0.2 结构差分](../tel/change-model.md)还将目标间隙、各个来源段的参考、坐标、方向和排列顺序纳入描述键。旧记录若缺少相应结构字段，集合查询单列为 `unresolved_structure`。跨参考的主区间即使可以唯一投影，也不能代替目标和所有来源段各自的同源证据。此版本对跨参考的复制、易位和重排保留未决，不据主区间判定相容。

### 祖先位置、末端观察与独立起源

`stem` 只含本树、入边命中、取样外延覆盖且属于 A 或 B 的候选发生。lineage、candidates 及 C 级定位保存在 `uncertain`。范围外、无本树定位和末端观察分别列出。沿途有网状来源的受体时保留原记录并标明继承未决。查询只列展示主干上的位置，不按 γ 分摊事件，也不把未列出的供体历史解释为缺失。

`synapomorphy_candidates` 是需要继续检查极性和传递的共有发生清单。相同末端、网状来源、质疑、逆序和竞争解释会触发未决标志。即使发生位于共同祖先入边，也没有自动证明衍生状态在两个末端仍然保持。后续逆转、替代、维持等原断言按左右侧列在 `effects`，`terminal_retention` 保持未知。

`independent_origins` 只取两侧各自定位的假说之间明示的 independent、parallel 或 convergent。支持状态仅指所附证据方向，检查直接的 inherits 或 possible_match 冲突。分支精度见 `both_stem`。缺少这些关系、拥有不同 ID、末端观察一致或得到相同差分都不足以推定独立起源。

[抽象夹具与文献回归](../../tests/test_event_ops.py)可用 `.venv/bin/python -B -m unittest tests.test_event_ops` 运行。有限符号逆像及其多解性见[状态模型](model.md)。
