# G33 · 旧版 Kew 树的分歧能否经受同一批取样的检验

2026-12-27 UTC · `g20261227.33`　[事前方案](../../docs/research/156-kew3-challenges.md) · [全部判读](results/decisions.tsv.gz) · [38 个严格层异议](results/retained.tsv) · [独立范围核查](independent/README.md) · [独立计数后复核](grading/README.md) · [整数包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.33)

**18 个分组和 Kew 3.0 的发表分组交叉，两版中对应的核位点比较均支持候选。** 另有 20 个此前保留的严格层异议在本次筛查后仍在。两批锚点组不重叠，合计 38 个。其中 10 组在所有登记单位上仅有一种满足 G28 条件的成员集，27 组有多种，另 1 组没有这样的共同成员集。表中 38 组是材料分组，不等于 38 个物种、38 个独立发现或 38 项分类学更名。

## 先确定哪些能比较

以 [G31 N 工作层](../g31/README.md) 11,764 个非根内组为起点。仅在[两版各自唯一、完整运行集合相同](../kew3_pair/README.md)的 7,239 对材料上比较。20,475 份锚点全部留在输出。Kew 3.0 [总树与 353 棵逐基因树](../kew3/README.md)分开使用。总树给出对手，逐位点树给出四叶方向。Kew 4.0 的位点也曾用于拟合 G10。两版共享材料和一批位点，不能解释为独立复现实验。

- 3,832 组没有匹配的后代，3,095 组只匹配到一份，1 组覆盖全部配对范围。这些组没有直接检验。4,588 组的投影在发表树上可见，仅说明所取范围的成员相同。
- 248 个工作层组有交叉，其中 53 个原属严格层。全部交叉按原枝记为 1,176 项，相同对手投影合并后 1,064 项，双方投影都去重后 1,006 项。原枝编号、原父节点和投影摘要分列在[候选](inputs/candidates.tsv.gz)、[对手](inputs/published.tsv.gz)与[交叉](inputs/cases.tsv.gz)。
- 每项取共有 X、候选独有 Z、对手独有 Y 和两边都没有的 D。候选方向为 XZ｜YD，对手方向为 XY｜ZD，另一个方向为 YZ｜XD。从 G10 原枝和发表原枝分别向上，首次遇到 D 时纳入该祖先的全部 D，得到 DA 和 DB。若误沿已经收起部分内枝的工作树上溯，会改变 615 项 DA。全 D、DA、DB 是主检验。DA 和 DB 相同的有 280 项。交集 C 另作诊断，428 项为空。
- 仅看拓扑。M 在每个同号位点用两版都实际可见的配对材料。N 用每版各自可见的全部合格材料和有四区可测的位点。S 用 M 的位点、各版各自的材料。E 仅取 N 在 S 之外的位点。缺一区无方向。未解保留在分母，逐位点等权。至少两个位点，去掉任何一个后仍严格过半才定向。分半按原序奇偶，另行报告，不用来重新选择结果。

## 哪些原来的分组被收起

[工作层](results/working.nwk)在任一主检验有稳健 XY 或 YZ 时收起候选。[严格层](results/strict.nwk)在原严格组中要求全部新增主检验稳健支持 XZ。没遇到新交叉的沿用原有状态，不能计作通过新检验。两层分别收起 29 和 35 组。每次收起仅把后代接到最近保留祖先，未移动或重新命名材料。

| 附加条件 | 248 组全支持 | 未决 | 有反向 | 工作层 | 严格层 | 严格层与 3.0 交叉 | 原 24 异议留下 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 仅 M | 61 | 168 | 19 | 11,745 | 2,761 | 26 | 20 |
| 仅 N | 41 | 180 | 27 | 11,737 | 2,754 | 19 | 20 |
| 同时 M、N | 38 | 181 | 29 | 11,735 | 2,753 | 18 | 20 |

在 53 个原严格候选中，18 个获支持、28 个未决、7 个有反向。旧异议 `i10-n17211`、`i10-n21038`、`i10-n21510`、`i10-n37845` 都因未决收起，仍在工作层。`21510` 的 [桃金娘目外部材料核查](../myrtales/README.md)另有 321 个可对应编码，作者是否合并多个运行尚不明，未据此再计票。旧异议中还保留 4 个与 Kew 4.0 交叉的候选和 17 个与其他来源交叉的候选，两者共有 1 个。没有新增交叉的旧异议不算被 3.0 复现。

[G28](../g28/README.md) 的历史成员条件不变。保留其中成员唯一且通过新条件的组，22,005 个单位的[工作层](results/whole_working.nwk)显示 6,241 组，[严格层](results/whole_strict.nwk)显示 1,081 组。分别比 G31 N 少 15、9 组。相邻树表中 `source` 标记 G10 锚点，`target` 标记锚点成员集，`id` 标记全材料成员集。根和末端不计入上述组数。`i10-n40515` 仍是 38 个异议中唯一没有统一成员解的候选。

## 三个可以查到原位置的例子

**支持与材料依赖可以并存。** 石蒜科 `i10-n01423` 有 22 份锚点，3 个对手投影，8 个有向主问题。它是 18 个新异议中唯一同时在 G11 通过、所有主比较的两个分半均通过且 G28 严格成员唯一的组。有两项用同一批四叶，实际仅有 7 套不同的四区。每套都需要 727 号 *Leptochiton quitoensis*（`SRR11927318`）。对 `r3-n01355` 取近邻 719 号 *Pyrolirion tubiflorum*，23 个共同位点在 4.0 和 3.0 的 XZ 比例分别为 78.7% 和 69.4%。没有 727 时，这些直接问题都无法检验。

**同一范围可给出相反方向。** 柳叶菜科 `i10-n20653` 对 `r3-n07396` 的近邻比较，Z、Y、D 分别是 6798 号 *Gongylocarpus rubricaulis*、6794 号 *Fuchsia excorticata* 和 6791 号 *Ludwigia octovalvis*。同号且共同可测的位点仅有 6 个，4.0 的 XZ 占 65.56%，3.0 的 XY 占 80.95%。删一最低值分别为 58.67% 和 77.14%。在位点 5271，两版均有四区 15、1、1、1 份，15 个四叶方向全部相反。换到 N，3.0 的近邻有 50 个位点，未决。该组因 M 反向在两层均收起。分组周围仅能精确配对的一小部分取样不能替代整个科。

**扩大可测位点能改变同一版的判断。** 夹竹桃科 `i10-n38131` 对 `r3-n06412` 的全 D 结果中，3.0 在 23 个共同位点上 XZ 占 56.85%，恢复本版材料后仍为 56.77%。另 130 个可测位点的 XY 占 55.73%，合计 153 个位点的 XY 占 52.96%，删一最低 52.65%。3.0 的近邻在这 153 个位点上未决。候选在只加 M 时满足严格条件，同时加 N 时收起。这里能定位范围变化，不能据此认定具体处理、缺失原因或生物过程。

## 对照的复用与局限

[问题登记](inputs/tests.tsv.gz)以有序四区为键。2,837 项中有 2,746 项用于主判定，91 项只用于交集诊断。另行[把四区排序](reuse/queries.tsv.gz)发现有 112 对只是排列改变。以四区中最小编号的次序重排，并相应变换三个方向后，两面两种范围共 158,144 对逐位点计数完全一致。剩余 2,725 种四区也有重叠，不能当作独立测量。

[保留表](results/retained.tsv)中 18 组新异议的主比较涉及 326 个有向问题，311 种不同四区。13 组的每个主问题都含有相同的单份材料区，见[这些材料的运行号](reuse/required.tsv)。这些行共涉及 18 份不同运行。这里的必需是指该份材料所在区没有替代材料。其余 5 组也可能有某个问题依赖单份材料。所有 248 组见[依赖表](reuse/targets.tsv.gz)。复用统计是对结果的额外诊断，未修改先行阈值。分半和 G11 也涉及相同数据，均不独立。

在 2,746 个主问题中，M 下两面各自稳健且方向不同的有 25 项，N 下 43 项。固定版本时 M 与 N 两者均稳健却方向不同的有左面 1 项、右面 6 项。见[方向转换](results/contrasts.tsv.gz)和[直接阻断项](results/blockers.tsv.gz)。单一外侧、单个位点、多叉、可测范围或重复取样都可能影响判读。以原树为对照，结果只能筛减本次起点的候选，不能证明这里已找到全局最佳分类。

## 查询与复查

在本资料版源码根目录运行。`r3-n` 从总树的左括号按出现顺序编号，根为 1。`left` 是 G10 原序，从 1 开始。投影摘要为升序十进制编号以英文逗号连接、不加换行后的 SHA-256。[四区表](inputs/matrix.tsv.gz)中的 `include` 明列 D，`exclude` 储存从 U 除去 X、Z、Y 后还要排除的成员。`--members` 返回实际使用的完整四区。候选查询也可使用锚点组号 `tbc…`。

```sh
python3 -m tibo.kew_compare i10-n01423
python3 -m tibo.kew_compare i10-n01423 --branch r3-n01355 --members
python3 -m tibo.kew_compare --test g33-99790164a589571c0e38
python3 -m tibo.kew_compare --verify
python3 -IB study/g33/independent/check.py
python3 -IB study/g33/independent/verify.py
```

[计数汇总](counts/panels.tsv.gz)以 `test, side, window` 为键。`left` 为 4.0，`right` 为 3.0。[覆盖串](counts/coverage.tsv.gz)沿用 G31 的 `M B K Z .` 五个标记，依次为共同可测、两面可测却没有共同可测四区、仅左可测、仅右可测、两面均不可测。此处 Z 字符对应右面 3.0，和命名为 Z 的分区以及其他研究名称分开。每串 353 个位置，按[位点序](counts/index.json)。[差值表](counts/effects.tsv.gz)用终点减起点。方向用整数决定，比例输出 17 位有效数字。

从[本版发布页](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.33)取 `TIBO-G33-quartets.zip` 和同名 `.sha256`，核验并解压后执行。包内 4,005,844 个小端 `<4H4Q` 记录含未测格，实际共同可测位点与问题的组合为 237,265 种。每个组合有两面。N 下左右分别有 283,509 与 443,409 个可测组合。`--verify` 不加 `--trials` 只核对已发表的投影、表内一致性和树，不重判整数格。

```sh
shasum -a 256 -c TIBO-G33-quartets.zip.sha256
unzip TIBO-G33-quartets.zip
T=TIBO-G33-quartets
(cd "$T" && shasum -a 256 -c CONTENTS.sha256)
python3 -m tibo.kew_compare --verify --trials "$T"
python3 -m tibo.kew_compare --test g33-e951c44c1b2590d269b8 --locus 5271 --trials "$T"
python3 -IB study/g33/grading/check.py
python3 -IB study/g33/grading/grade.py --counts "$T" --out graded33
python3 -IB study/g33/grading/compare.py --graded graded33
```

从 [G24 发布页](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)另取 `TIBO-numeric-trees-r1.zip`。解压后配合本目录上一级的 [Kew 3.0 数值树](../kew3/README.md)，采用两种独立的 C++17 数法。比较解压后的整数及摘要，压缩字节可能随库版本变化。

```sh
python3 -IB tools/kew3_replay.py --trees TIBO-numeric-trees-r1/data --out replay33
python3 -IB tools/kew3_replay.py --trees TIBO-numeric-trees-r1/data --recount replay33
python3 -m tibo.kew_compare --verify --trials replay33
python3 -IB tools/archive_panels.py --g33 replay33 --out bundles
```

数值源自英国皇家植物园邱园 PAFTOL [3.0 和 4.0](../kew3_pair/README.md)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提取并重算，版本、变换和署名见 [NOTICE](../../NOTICE.md)。原创软件 MIT。
