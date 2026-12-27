# G34 · 独立穷举两版四叶方向

按[事前方案](../../../docs/research/157-kew-transitions.md)，只核对 M 下同批四叶的联表整数和最小见证。读取 [G33 主问题及四项标记](../../g33/results/contrasts.tsv.gz)，四项分别命中 25、43、1、6 个主试验，去重得 50 项。读取[四区登记](../../g33/inputs/matrix.tsv.gz)，用[完整运行集合配对表](../../kew3_pair/README.md)的 7,239 对材料恢复四区。4.0 的叶号对应 `left`，3.0 的叶号对应 `k3_row`。跳过 3.0 的总树，按 [G33 原序](../../g33/counts/index.json)逐一核对 353 个位点号。每区只保留该位点两面均出现的配对材料。

**17,650 行中 8,267 行四区俱全，9,383 行缺区。** 逐项穷举共 31,008,734,433 次带试验、位点的四叶组合。全部 282,400 个联表格按行列求和，两面共 141,200 个边际数以及各区大小均与 G33 原整数相符。50 个试验都找到两面各自已解且方向不同的见证。例如 `g33-e951c44c1b2590d269b8` 的第一次在位点 5271，X、Z、Y、D 分别取 6800、6798、6794、6791，4.0 为 XZ，3.0 为 XY。

## 复算

从 [G24 发布页](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)取 `TIBO-numeric-trees-r1.zip`，从 [G33 发布页](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.33)取 `TIBO-G33-quartets.zip`，核验并解压两包。在仓库根目录使用 Python 3.10 以上标准库和可执行的 C++17 编译器。程序只需第一包的 `data/loci/topologies.tsv.gz` 和第二包的 `trials.json`、`pair.bin.gz`，另用仓内 [Kew 3.0 数值树](../../kew3/README.md)。如需指定编译器可加 `--cxx clang++`。

```sh
python3 -IB study/g34/independent/check.py \
  --trees TIBO-numeric-trees-r1/data \
  --trials TIBO-G33-quartets --out independent34
```

向指定目录写入两个新文件。再次运行时请换空目录。输入和结果均按 SHA-256 校验，gzip 表用解压后字节计算。两表采用 ASCII、制表符分列、LF 换行，按试验号字典序排列。

| 文件 | 定义 | SHA-256 |
|---|---|---|
| `joint.tsv` | 每试验 353 行。先列 `test gene`，再按 4.0 行、3.0 列的顺序写入 XZ、XY、YZ、U 组成的 16 格，首格 `XZ_XZ`，末格 `U_U`。缺区全零。 | `4ecba79e64f0dbe38ddfa4be25fb9c63f5c6144f6617e9260a0bec0d76615a7b` |
| `witness.tsv` | 每试验一行 `test gene X Z Y D left right`。两面方向依次为 4.0、3.0。无见证则仅保留试验号。 | `e32fcc1337e70d34b8d8fd4c6b1fb6f7790b3569003b8037d7a254ab6ed958bb` |

## 独立算法

[单线程程序](four.cpp)只接收配对、四区及两棵数值树。各边长按 1 计。相邻叶的共祖深度是分隔它们的逗号所在层，根为 0。任意两叶取其间所有分隔深度的最小数，包括跳过无配对叶时跨过的分隔。由两叶深度之和减去共祖深度的两倍得到叶间距离。每个位点只缓存用到的距离行。

对每个组合、每一面分别计算三个和。

- A = d(X,Z) + d(Y,D)
- B = d(X,Y) + d(Z,D)
- C = d(Y,Z) + d(X,D)

树距离中两个最大和相等。唯一最小和依次指示 XZ、XY、YZ。三数相等保留 U。每个四叶单独累加一次，依原位点序和四个 G10 号的数值字典序记录首个已解异向组合。

[核对脚本](check.py)另读 G33 二进制边际，逐行核对四区大小、乘积及行列和。先从联表核实见证前的位点均无已解异向格，再在首个有见证的位点直接查枝。每片叶用其所在内枝的集合表示。某枝仅含四叶中互补两对之一，即可确定该方向。按同样顺序重查至首例，累计核对 758,666 个四叶组合，包括各首例。此步不使用距离表。

多叉按原展示处理，不计额外细化。两版共用部分材料，问题之间也有复用。试验来自已知异常范围，本表不估计总体改向率，不说明某次生物演化事件。程序没有复判 G33 的筛选标记，也未计算比例。

数值拓扑源于英国皇家植物园邱园 PAFTOL [3.0](https://sftp.kew.org/pub/paftol/releases/3.0/) 和 [4.0](https://sftp.kew.org/pub/paftol/releases/4.0/)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 重算。见 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035) 与[项目署名及变换说明](../../../NOTICE.md)。本目录仅附原创程序和复查说明，代码适用 [MIT](../../../LICENSE)。
