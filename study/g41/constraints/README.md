# G41 替换面板的全树约束与触发材料复核

2026-12-27 UTC。按[方案 164](../../../docs/research/164-panel-sensitivity-protocol.md)以 G40 和五次替换为六项处理，复用[独立 G40 算法](../../g40/constraints/README.md)。替换只发生在原研究内部，不能将其视为六份独立证据。

## 更换处理后还能保留多少结论

[逐条件摘要](results/summary.tsv)中的基数剔除了 G37 已唯一的工作层 6,241 和严格层 1,081 个组。严格层全硬有解，原新增 387 组中 382 组在六项处理始终唯一且成员相同。工作层全硬均无解，按暂缓处理原新增 174 组中始终相同的有 172 组。仅用排除时这两个数分别为 205/208、136/138。两边均唯一时未见同一锚点目标的完整成员不同。[逐组变化](results/transitions.tsv.gz)、[不变性](results/stable.tsv.gz)和[要求变化](results/demands.tsv.gz)保留只在某些条件下新唯一或失去唯一性的情形。

[泽泻目根逐项表](results/focus.tsv)给出每个可行策略的全部边际选择。i10-n00065 的 362 单位原低界均可选，也都未被唯一固定。工作、严格层一般分别有 64 和 512 种，最大 368 和 372 个单位。OneKP 去收缩后两层都只有两种，最大 363 个单位，余一可选单位 tbu07fccddb797fd96916a3。逐段计算时，先计全部不入的一种，再对每段的 n 个自由块计 2 的 n 次方减 1 种非空取法。选择某段时更早各段全入，更晚各段全不入。目标任选合法取法，祖先取上界，其余组取下界，就能延拓到全图。这一公式不能用于直接相乘全树目标数。

## 为什么分割增加还会让一些原要求被暂缓

在同一末端、解开部分未定分割的 z24-retained 处理中，新增的 4 条 I 纳入要求与此前可用的 25 条要求发生冲突。按既定规则，冲突双方都需暂缓。[逐对定位](results/deferrals.tsv)及[逐材料表](triggers/profiles.tsv)给出所有相关原要求、块、样本、列号、未压缩整数摘要和实测编号。四份触发材料的全体判读此前已是 B，恰有一个分半尚未通过严格过半的任撤一检验。

| 目标 | 记录 | 位点编号 | 原序分半 | U 改为 B 的四叶数 | 该半最小留一均值变化 | 触及原要求 |
| --- | --- | --- | --- | ---: | --- | ---: |
| i10-n02923 | tbm001601 | 6538 | 偶 | 1 | 429/860 → 433/860 | 7 |
| i10-n08258 | tbm008235 | 6782 | 奇 | 1 | 1/2 → 18/35 | 7 |
| i10-n08258 | tbm000084 | 6962 | 奇 | 2 | 49/100 → 51/100 | 8 |
| i10-n08258 | tbm008561 | 6782 | 奇 | 1 | 1/2 → 27/52 | 3 |

[完整分半门槛](triggers/thresholds.tsv)用各实测编号等权，扣去份额最大的一个编号再除以剩余数。恰好 1/2 不通过。位点 6782 出现两次，所涉及的样本和四叶也有复用。[11 个四叶实例](witnesses/quartets.tsv)中 5 个从 U 变为 B，其余 6 个原方向保持。此表的 old_A 至 new_C 为三种配对的单位边距离和，最小者决定方向，三者相同记 U。[14,473 行逐号整数](triggers/counts.tsv.gz)的同名列则是四叶计数。两表由 profile、locus 关联。保留所有 41 份相关判读和每份 353 个编号，含缺区与 U。

## 复核入口

从库根运行。默认逐表核对解压后带表头的 TSV 摘要。各处理只保存小表和完整 manifest.tsv，重算时同样生成并检查变量、成员、树、整图见证和跨层表。给 audit 加 `--out /path/to/empty` 可另存大表。处理名 g40 的独立复算只限本协议的三种分半策略。

```sh
python3 -SB -m study.g41.constraints.audit
python3 -SB -m study.g41.constraints.trigger
python3 -SB -m unittest tests.test_g40_constraints
```

第二条从本目录 41 份整数判读重算并校对原来源表。若已另存 G40 与 G41 完整整数目录，可用前两项参数重取对应列。在另行取得的[数字树](../../topologies/README.md) data 目录上可直接核查四叶分割。程序先核文件摘要，再从 G10 左右侧、姊妹侧和实际样本的投影枚举每个四叶。授权和分发边界见 [NOTICE](../../../NOTICE.md)。

```sh
python3 -SB -m study.g41.constraints.trigger --cells /path/to/cells --alternates /path/to/alternates
python3 -SB -m study.g41.constraints.quartets --trees /path/to/TIBO-numeric-trees-r1/data
```
