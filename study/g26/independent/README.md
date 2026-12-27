# G26 的独立成员与计数核验

核对同一套取样在不同树上的可表达性。算法与[小树推导](bridge_theorem.md)只处理已登记的单位和原始末端号。全部输入均为既有数据，不增加遗传观测。即使复核通过，也不能证明旧联合拟合的额外位置或上游标本鉴定正确。

## 复算

在仓库根用 Python 3.11 以上运行，仅用标准库。把 I 设为放置脚本和摘要的目录。核验摘要时逐行重建所有明细并对照解压后的 SHA-256，不写出中间表。输出到新目录时约需 50 MB。

```sh
I=study/g26/independent
python3 -IB "$I/tiny_bridge.py"
python3 -IB "$I/bridge.py" --certificate "$I/raw.json"
python3 -IB "$I/bridge.py" --out scratch-g26
python3 -IB "$I/bridge.py" --verify scratch-g26
```

公开输入是 `study/registry/inputs`、`study/g23/inputs`、`study/g25/results` 和 `site/data` 四棵原研究树。若另有冻结工程的原资料及补编，可加 `--archive` 按 `sources.tsv` 核对两个登记表、16 个原树表和两个补编对照。逐个比较旧分支展开后的完整原记录集合，检查单位不可拆分、编码和完整计数。公开小表复算中也检查跨版相同成员、G22 原锚点复核层、原样本号及 G23 同单位匹配。每次树上比较都以同一登记为条件，跨登记另比完整原记录。

## raw.json

`views` 下按视图和 G25 层选择。视图前缀 `previous` 是 22,729 单位原登记，`expanded` 是 22,006 单位扩展登记。G25 的 `working` 与 `strict` 分别含 11,782 和 2,794 个目标。视图名中的 `strict` 指历史模型，区别于 G25 严格层。

- `relations` 按旧非根分组计数。无锚点、单个锚点、全部锚点分别记为 `empty`、`single`、`full`。非平凡投影完整重合、相容但未显示、交叉分别记为 `exact`、`compatible`、`crossing`。缺省类别的计数为零。`crossed_targets` 是受交叉阻止的目标数，`crossing_pairs` 是冲突对数。
- `no_tree_conditions` 是完全没有旧树约束时的带组号联合表达数，等于（目标数加一）的附加单位数次方。每个额外单位可以选择其所属最小目标，也可不属任何目标。这一数值和各条件的 `joint` 以十进制字符串保存，避免超出整数序列化默认限制。
- `1` 表示只去掉投影交叉旧枝，`2` 表示再去掉相容但目标层没有显示的非平凡旧枝。`kept` 是保留旧枝数。`displayed` 计算已有旧枝显示的目标数，`multiple_old` 计算有多条旧枝显示同一投影的目标数。`forced` 和 `underdetermined` 分别统计只有一种与有多种表达的目标。两个 `no_display_` 字段是其中没有旧枝显示的子集，`unique` 指唯一，`ambiguous` 指多种。
- `nonempty_min`、`nonempty_max` 分别计最小、最大表达含有额外单位的目标。`max_optional` 是单个目标可变单位数上限，`max_single` 是单个目标最多的不同表达数。`noncontiguous_possible_counts` 是最少至最多单位数间存在不可达整数的目标数，按同层直接子树块做精确子集和。
- `same_unit_set_as_anchor` 指某条旧枝的单位集合正好是锚点所对应的那些单位。`same_raw_as_anchor` 还要求这条旧枝展开后没有 Kew 以外的原记录。旧单元可以含一条 Kew 和其他研究的记录，因此两数不同。
- `joint` 是所有组同时相容的带组号表达数。`all_max_possible` 说明每个目标能否同时取最大成员集合，`conflicting_max_pairs` 是上界相互交叉的目标对数。这不是新遗传检验次数。
- 条件 2 的 `full_branches` 是保留旧枝加唯一新增的非根内部组总数，`projected_groups` 是其显示的不同非平凡锚点分组数。`joint_hash` 对非根内部组号排序，用一个 NUL 字节分隔，取 ASCII 的 SHA-256。另有完整成员及表级摘要，不能以短组号单独代替成员相等的核对。

`between` 按八种同模型、同 G25 层的条件 2 结果比较。分别从原登记或扩展登记出发，区分 `same` 完整记录相同、`split` 切开另一登记的单位、`one_unit` 整体成为另一登记的一单位、`representable` 可由另一登记完整单位表达但未在该树显示。后者没有断言一定与该树相容。`examples` 仅是可复查的最小编号见证。`tables` 保存下列六表的行数和解压后字节摘要，行数不含标题。

## 明细与恢复成员

每表为 gzip 压缩的 ASCII TSV。日期、路径和压缩库不同不影响解压后摘要。空白表示此行不适用或无对应项，0 是明确的零。

| 文件 | 一行表示什么 | 字段 |
|---|---|---|
| `historical.tsv.gz` | 一个旧枝和一个目标层 | `id` 为旧分组，`occurrences` 为原记录数，`anchors` 为 Kew 锚点数，`extras` 为不含 Kew 的单位数，`kind` 是投影关系，`target` 为重合的 G25 组号 |
| `crossings.tsv.gz` | 一个旧枝与一个目标的交叉 | `shared`、`old_only`、`target_only` 计投影到锚点后的三块大小，`x`、`old_out`、`target_out` 是对应区域各一条记录号，`node` 是 G10 号 |
| `claims.tsv.gz` | 在某历史树、层和条件下表达一个锚点目标 | `original` 和 `blocked` 列出全部原显示枝和冲突枝。`first` 和 `last` 分别为收缩后 MRCA 及首次遇到外部锚点的祖先。`minimum`、`maximum`、`optional` 为附加单位数量的最小值、最大值、差。`low_key` 和 `high_key` 指向两端集合。`sizes` 为可达的不同附加单位总数的种类数，`ways` 是不同成员集合的精确数 |
| `extras.tsv.gz` | 一套去重后的附加单位 | `key` 为内部检索键，`n` 是个数，`units` 是按编码排序的全部单位，空集也列出 |
| `consensus.tsv.gz` | 条件 2 的一条非根内部分支 | `source` 为继承旧枝 `old` 或唯一新增 `unique`，`id`、`parent` 为全材料树编号，`target` 仅标识锚点投影，`occurrences` 及 `units` 分别为原记录和单位数 |
| `registry.tsv.gz` | 从 `from_policy` 一侧的条件 2 旧或新组跨登记检查 | `state` 与汇总一致，`split` 为切开的另一版单位数，`unit`、`inside`、`outside` 给出其中一份单位及其一内一外原记录 |

先按 `target` 取 G25 树下的全部 Kew 原记录，用 `records.tsv.gz` 在本登记定位这些记录所属的完整单位。把它们与 `low_key` 或 `high_key` 对应集合取并，可分别恢复最小或最大表达，再按相同登记逐单位还原原记录。两端之差是可选单位集合，不能任意拆取。每个额外块的共同选择限制见公式。旧枝的完整原记录也可从 `clades.tsv.gz` 直接恢复。只显示了相同锚点，不能证明全材料关系相同。保守树中的旧枝继承了额外位置假设，G25 对它们仅复核锚点范围。
