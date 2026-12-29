# G40 · 在整层同时决定可选成员

[方案 161](../../docs/research/161-optional-members-protocol.md) · [总表](results/summary.tsv) · [来源](../topologies/README.md) · [独立整数](independent/README.md) · [独立约束](constraints/README.md)

以 G37 确定目标，仍用原始 G10 确定四侧。G28 的纳入按不可拆块和阶段进行，选入子组必须同时满足祖先，姊妹不能重占成员。分别从记录重建登记单位与联动块，允许同一历史组件关联多个锚点。原始无可行成员集的工作层 123 组、严格层 16 组不进入本次求解。

对同一份 e，O、I 的 B 或 C 分别给出排除、纳入要求。编号内以全部四叶为分母，含未解。编号间等权。全体及原序偶奇各半须有至少两个可测编号，任撤一个后同方向仍严格过半。每个来源先独立判，再在同块合并要求。共 35,970 个整数块、118,061,648 个四叶计数格、319,462 行判读。

| 层 | 原唯一 | 要求 | 冲突对 | 处理后唯一 | 新增 |
|---|---:|---:|---:|---:|---:|
| 工作 | 6,241 | 46,912 | 19 | 6,415 | 174 |
| 严格 | 1,081 | 39,704 | 0 | 1,468 | 387 |

工作层全硬无解。[工作层条件树](results/working_split_deferred.nwk)先暂缓 22 个冲突端点。[严格层条件树](results/strict_split.nwk)使用全部分半要求。唯一只指在该套约束下所有全局解都给同一完整成员集。各目标的可达上界不一定能同时选。见[路径](results/paths.tsv)、[新增](results/new.tsv.gz)、[局部选择对整层的影响](../g61/README.md)。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.boundary i10-n00092 --member tbm005315 --panel z24-loci --question I --locus 4471 --cells "$C"
"$P" -SB -m tibo.boundary_counts --trees "$T" --cells "$C_NEW"
"$P" -SB -m tibo.boundary_scores --cells "$C_NEW"
"$P" -SB -m tibo.boundary_results
```

T 是数值树包的 data 目录，C 为既有计数目录，C_NEW 要使用新路径。只核现存判读与分组可省略计数步骤及 `boundary_scores` 的参数。研究编号 `g20261227.40`，未改写 G37。
