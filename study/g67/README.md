# G67　撤去单份参照，哪条纳入要求还在

2026-12-28 UTC · g20261228.67 · [登记方案](../../docs/research/194-inner-references-protocol.md) · [G64](../g64/README.md) · [G43](../g43/README.md)

**只要求每次能测的单撤都通过，六种处理仍各有 11 至 18 对冲突。** 从各自原工作层出发，不取基准 A，也不以任何四叶分割方向选择编号。只检查上述两轮选出的七处 I 纳入要求。O 排除和所有其他请求固定。使用 G10 原左右子侧 L、R，待测材料 e 与姊妹侧 C，题序 LReC。先保持每个编号内的四叶等权和 U 分母，再按可测编号等权、原序分半、任撤一号后严格过半。保留原同一份记录的同一 B 或 C 方向才算复现，最后按块合并。结果不构成经校准的分类门槛。

| 原面板 | 原冲突 | 可测的单撤均过 | 还需有可测单撤 | 所有非空右侧子集均过 |
|---|---:|---:|---:|---:|
| G40 | 19 | 11 | 3 | 11 |
| Z24 retained | 50 | 11 | 3 | 11 |
| Z24 contracted | 26 | 11 | 3 | 11 |
| Z24 raw | 41 | 18 | 10 | 18 |
| OneKP uncontracted | 19 | 11 | 3 | 11 |
| Chen contracted | 19 | 11 | 3 | 11 |

[整图摘要](results/summary.tsv) 键为 panel、rule，表头从左到右为 native、testable、required、subsets。testable、subsets 都保留无法做非空单撤的 08415。七处的 L 与 C 各只有一份注册参照，R 有 1 至 5 份。若要求所有侧都可撤且仍通过（any_side），七处原有的纳入要求全数退出，整图余零对。这是因每处至少有两侧无法撤后复测而必然得到的结果，没有给出支持排除的独立观察。

* 00496 的 tbm002004 在四套 Z24 处理、每套 15 个非空右侧子集中全都保持 C。即使 08415 因不可测而退出，仍留下至少三对冲突。
* 08258 的 tbm008235 有两条不同的通过路径。右侧只留 8114 时，retained 通过、contracted 奇半未过。只留 8115 时恰好相反。raw 在两个单独右侧和两份共同使用时都通过 B。两条路径共享同一待测记录及两份固定的 L 和 C，不能当作两个独立重复。
* 在 contracted 和 raw，5716、6494 两号均因 8466 这份 e 恢复才可测，7174 对 8594 也是如此。反观 02923 的 5406 号，新增可测来自 L 的恢复。缺测来源要按具体叶查。新增可测只针对处理间比较，没有新采样的含义。

## 查询与复查

[每份记录](results/records.tsv) 的键为 panel、node、block、record。failed 列列出撤后未保持原方向的右侧编号，status 将原未通过、无法撤、实测失败和通过分开。[全部子集](results/subsets.tsv) 另按 kept 查。[各面保留](results/decisions.tsv) 使用原 G44 面板，非 Z24 替换共用 z24-loci 的读数。[参照与运行号](counts/materials.tsv) 以 tip 连接 [原四叶](counts/quartets.tsv.gz) 的 L、R、e、C。[四叶变动](results/changes.tsv) 按同一题、记录、位置及 R 与 z24-loci 比较。missing 是缺叶角色，U 为未解。未新增原件，参见[核样本](registration/samples.tsv)、[数字树 r1](../topologies/README.md)和[许可](../../NOTICE.md)。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.inner_counts --trees "$T"
"$P" -SB -m tibo.inner_references
"$P" -ISB study/g67/independent/check.py --trees "$T"
"$P" -SB -m unittest tests.test_inner_references
```

T 指向数字树 data 目录。无原树可跳过第一步、去掉第三步的 --trees 参数。主计用四点距离，复核按原树分割投影，核对 38,124 条四叶（含缺叶）、284 个子集和整图冲突数。机器核验，未修订历史版。下一步见 [G70 同运行复测](../g70/README.md)。

[登记摘录](registration/samples.tsv) 只留本题所用的 Zuntini 等[来源](https://doi.org/10.5281/zenodo.10778207)字段，row 定位原补表行。署名与 CC BY 4.0 沿原项目说明。若本地另有完整核样本母表，计算时同时核对所选各行。
