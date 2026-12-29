# G40 · 跨层合并整数和成员要求的独立复算

2026-12-27 UTC　[方案 161](../../../docs/research/161-optional-members-protocol.md) · [G39 原目标](../../g39/README.md) · [数字树档案与许可](../../topologies/README.md)

从 [G37](../../g37/README.md) 取仍保留的目标，在 [G28 的原条件 2](../../g28/README.md) 内找每层可选单位。同节点、同研究、同单位的整数只算一次。以 G10 原两子和原姊妹为 L、R、C，D 为该研究内登记到父组之外的其余锚点。每个面板按自身原编号序，再按 `tbu` 字典序。无登记对应的单位不生成被测行。

| 原研究面板 | 可测资格的组与单位对 | 有登记单位的目标 | O、I 整数合计 | 其中 G39 逐格核对 |
| --- | ---: | ---: | ---: | ---: |
| z24-loci | 136,143 | 5,924 | 96,116,958 | 97,428 |
| onekp-loci | 21,401 | 3,902 | 17,548,820 | 19,680 |
| chen-loci | 2,187 | 185 | 4,395,870 | 0 |

[范围表](context.tsv.gz)列出各组的双层角色、两层都有登记的单位数、并集、L/R/C/D 数和排序后的可选单位。工作层、严格层各有 5,370、1,656 个保留多解目标，并集 5,995 个。每组原始上下界之差只用于筛选待检单位，段内、段间和树上可行性由[约束复核](../constraints/)另验。汇总见[覆盖表](summary.json)。

## 如何得到整数

[中位点程序](ledger.cpp)读取相邻分量中的三色叶数。O 中与 e 配成一侧的参照顺序是 A、C、D，I 中为 C、L、R。在每个三叶交点上，分量 p 内的 e 若与颜色 i 同侧，则另外两色必须来自 p 外两个不同分量。三色都从 p 外不同分量汇入时记 U。方法的逐项公式见 [G39 独立推导](../../g39/independent/README.md)。每个候选交点都在 A 到 C 的路径上，可只沿 A 与 C 的祖先稀疏遍历。对 p 覆盖的实际 e 用叶序区间差分，同时核对四方向非负且和等于四区乘积。树上的多叉不补边。

[驱动](audit.py)直接读取 [G27 数值骨架](../../g27/g23/inputs/scaffold.tsv.gz) 和 [对应](../../g27/g23/inputs/matching.tsv.gz)、[G28 登记](../../g28/results/units.tsv.gz)、[G37 保留组](../../g37/results/)、[位点树来源](../../topologies/sources.jsonl)。逐树校验清单、编号和未压缩整数树摘要。每格为小端 `<4H4Q`，前四项为按问题顺序的实见大小，后四项为 A/B/C/U。缺区仍保留实见大小。逐目标逐题分别更新 SHA-256。空单位组保留空串摘要。无须保存整盘未压缩整数。

[全部 35,970 个摘要](ledger.tsv.gz)与[主算法](../counts/ledger.tsv.gz)未压缩内容逐字节一致，共 118,061,648 格。另将原始 G39 的 117,108 格逐一对照。全量比较基于独立计算和分块摘要，没有逐个保存两份完整原始整数。

## 方向和要求

[评分器](score.cpp)逐块读入主程序的无损整数。在每个编号内，以包括 U 的总数为分母。方向分数乘 2 的 28 次方，取整下界。设各编号的整数和为 S，最大值为 M，非整除的编号数为 E。任撤一后剩余的精确总和在闭区间 [S−M, S−M+E] 内。左端严格过半才直接承认多数，右端不超过一半则该方向无法通过。区间仍不能决定时，[复核脚本](grade.py)逐项用精确分数重判。三面共 958,386 个全体与分半结果，67 个区间需用精确分数，均在 Z24。缺区不投票，原清单从零起奇偶分半。

[319,462 行判读](profiles.tsv.gz)和 [152,733 行块表](blocks.tsv.gz)都与主算法逐键一致。O 的 B、C 分别可触发排除，I 的 B、C 分别可触发纳入。分半规则要求同一处理、同一单位、同一问题的全体和两半都稳健且同向。块表保留同时有两种要求的情况。[评分摘要](scores.json)的 masks 以 1、2、4、8 四个二进制位记录 `split_in split_out all_in all_out`。这些是直接或同块要求，不能替代跨目标相容性检验。

## 离线重放

从仓库根目录执行，Python 3.11 以上、C++17、小端机器。T 为 [G24 树包](../../topologies/README.md) 的 data 目录。C 为 [G40 主程序](../../../tibo/boundary_counts.py) 输出的三个 `.bin.gz` 和对应索引所在目录，文件可用第一条命令单独构建。已有整数时可省略第一条。

```sh
python3 -SB -m tibo.boundary_counts --trees "$T" --cells "$C"
P=study/g40/independent
O=$(mktemp -d)
python3 -IB "$P/audit.py" --trees "$T" --out "$O/raw"
python3 -IB "$P/grade.py" --cells "$C" --ledger "$O/raw/ledger.tsv.gz" --out "$O/score" --compare study/g40/scores
python3 -IB "$P/grade.py" --compare study/g40/scores
python3 -SB -m unittest discover -s tests -p 'test_g40_independent.py' -v
```

上述复算保留主算法的题目和数据定义。数值吻合只排查计数和判读差错。不能说明独立观测增加、基因树估计无误或材料鉴定已核准。来源和授权见[原始数值树核验](../../topologies/README.md)和 [NOTICE](../../../NOTICE.md)。原创代码 MIT。
