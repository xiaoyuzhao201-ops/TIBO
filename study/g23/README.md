# G23 · 让交叉分组接受同一批四叶检验

2026-12-27 UTC　·　`g20261227.23`　·　[研究方案](../../docs/research/146-challenge-protocol.md)　·　[逐枝判读](controls.tsv)　·　[结果摘要](results/summary.json)　·　[资料及许可](../../NOTICE.md)

A conflict with a published tree prompts a direct comparison. It carries no veto by itself. The three trees below use exactly the same 20,475 sampling records. Their internal nodes are hypotheses about those records. Names are attached for navigation after selection.

## 主要发现

在 Kew 4.0 的 353 个核位点上重估的候选树中，11,963 个非根分支通过原有的多起点、局部多数及全量逐一撤回检验。其中 322 个与其他已发表核树的分组交叉。过去直接排除这些交叉。现在逐一查原始位点是否也给出了反对意见。

| 新的层次 | 非根内部组 | 仍与至少一棵发表树交叉 | 使用条件 |
|---|---:|---:|---|
| [工作树](results/working.nwk) | 11,849 | 208 | 原条件通过，原四侧检验和新增的直接比较均无稳健反向。包括缺少外部观测的分支 |
| [跨研究位点同向](results/replicated.nwk) | 2,846 | 44 | 另要求至少一项研究的指定处理均支持原四侧。材料可能复用 |
| [严格复核](results/challenged.nwk) | 2,833 | 31 | 若有交叉，还要求每次直接比较的两个面板都稳健支持候选。没有对手不代表经过了直接挑战 |

**关键分母是 94。** 原有跨研究位点同向却与发表树交叉的 94 组中，31 组获得全部直接比较支持，13 组仍未分清，50 组有一项或多项直接反证。50 组中仅 14 组有至少一场比较的两个面板都稳健支持发表树的方向。其余 36 组也不能凭单侧反向就认定作者的整树更可靠。原先重点关注的 48 组同运行分歧中，三类对应 25、8、15 组。

从所有 322 组看，16 组因原四侧的位点反向而排除，98 组因新增反证而排除，余下的 208 组含 86 组所有直接比较都支持候选、122 组仍待区分。这里的 86 项中有的只在更窄的四叶条件下获支持，不能替代原四侧检验。两项要求同时通过的为上述 31 项。

这 31 组涉及的 231 场直接比较全部针对 Z24。同一登记单位占 130 场，进一步限于相同运行号占 101 场，后者的材料包含在前者中。Kew 4.0 的发表物种树没有列入此轮对手。另见 [G11 独立重拟合与留出检查](../g11/README.md)。

## 对手如何确定

沿用 G10 的固定数值候选与 G20 的登记规则。把候选 A 和发表树的每个不同分组 B 投影到一一对应的材料，投影相同的连续原枝只测一次。取 X 为共有材料，Z 仅在 A，Y 仅在 B，D 同时在两者以外。同一位点从四区各选一片实见叶，穷尽组合。

| 原始统计名 | 可见的四叶分割 |
|---|---|
| `xz` | XZ 与 YD 分开，符合候选 A |
| `xy` | XY 与 ZD 分开，符合发表分组 B |
| `yz` | YZ 与 XD 分开，为第三种关系 |
| `unresolved` | 未解多分叉，保留在分母 |

严格登记在 Zuntini 等 2024（Z24）、Chen 和 OneKP 上分别有 1,512、14、2 个交叉。Z24 再受限于完全相同运行号时有 692 个，共 2,220 项主比较。每条候选可以对应多个分组及多个范围。各自的结果为 732 项双方支持、969 项至少一面稳健反向、517 项未决、2 项观测不足。计数不能解释为相互独立的试验次数或物种数。

Kew 与 Z24 逐位点取两树都可见的登记对。Chen 和 OneKP 采用共同登记的范围，两边的基因集各自计算。每个位点对四叶比例等权贡献。至少两个四区完整的位点且任删一个之后同向比例仍严格超过一半，才标记稳健。每侧都有单独票，任一侧支持 `xy` 或 `yz` 时暂缓接纳。无反证与双面板支持分列。未引用科目名和传统等级作分组条件。输入仍可能受到原研究选样与引导树影响。

## 对照、反例与共享证据

- **弱枝处理。** 改用未收缩的 Z24 树，分别固定原共同取样及放开到原树可见叶集。31 组全都仍获支持，50 组仍有反证。13 组未决中，`i10-n12803` 改为双方支持，`i10-n37369` 改为有反证。主检验按原规则保留为未决。
- **较少位点。** 依输入顺序交替分半，各半独立再做撤一检验。31 组中有 20 组的全部比较两半都获支持，11 组有一半或多项缺少稳健多数。分半减少观测数，未过不等于发现负面证据。
- **固定见证。** 第 145 项所选三条记录固定后，再与该次交叉 D 的全部材料比较。48 个案例中有 27 个双方同向、12 个遇到反向、9 个未决。`i10-n16096` 是见证支持但完整范围中仍出现反证的例子。个别三叶不能代表整条分支。
- **关联。** 在 322 个候选上，按共享发表原枝或非 D 记录分别连边，再求连通分量。上述 31 个候选只落在 22 个原枝分量和 13 个材料分量。即使属于不同分量，仍可能共享位点和 D 区样本。
- **示例。** `i10-n01283` 对 Z24 的 `z24-7613bf9929fd6764`。完全相同运行号下，X、Z 各 1 份，Y 有 6 份，D 有 7,264 份，四区共同可测 24 个位点。两面的候选方向平均值分别为 0.8333 和 0.6389，撤一最低为 0.8261 和 0.6232。第一半 Z24 未稳健过半。它是受到条件支持的交叉，不能把数字读作后验概率。

未检验每个标本的真实鉴定。复用运行、同源误配、某些材料的缺测、分区规模及原树拟合选择都可能影响结果。此轮没有把发表年代或事件直接转移给新分组，也没有据此修订植物名称。

## 公开复算

在仓库根目录执行。第一级无需取得本地大型数据文件。

```sh
python3 -m tibo.challenge --verify
python3 -m tibo.challenge i10-n01283
python3 -IB tools/g23_controls.py
python3 -m unittest discover -s tests -p 'test_challenge.py'
```

[候选与取样](inputs/)包括 G10 的数字树、原筛选字段、投影集合及配对。`scaffold.tsv.gz` 的 left 是原 Kew 数字位点树的取样序号。`matching.tsv.gz` 以 left 和 right 对照材料。`matrix.tsv.gz` 给出三种非 D 叶和应排除的材料。`results/evidence.tsv.gz` 分列每项的两侧观测，`results/comparisons.tsv.gz` 合并双侧判断。`controls.tsv` 的 `by_branch`、`by_material` 是所在分量的最小原枝号，只是检索键。

第二级可用 [GitHub Release](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.23) 的逐位点计算表，从原始计数重新计算全部 23,818 条面板记录和每棵树。安装好 GitHub CLI 后运行，亦可浏览器下载并解压。

```sh
gh release download g20261227.23 --repo xiaoyuzhao201-ops/TIBO --pattern 'TIBO-G23-quartets.zip*'
shasum -a 256 -c TIBO-G23-quartets.zip.sha256
python3 -m zipfile -e TIBO-G23-quartets.zip .
python3 -m tibo.challenge --verify --cells TIBO-G23-quartets
```

`trials.json` 记录对应树文件摘要、试验顺序及各压缩表解压后的字节摘要。每个表先按 loci 再按 tests 排列。pair 交替存左、右，left 或 right 只存相应一面。每记录小端 `<4H4Q` 共 40 字节，依次为 X、Z、Y、D 的数量和 xz、xy、yz、未解四叶数。共有 8,428,960 条位点面板记录，其中 3,840,682 条四区均可观测。记录相互重叠。

第三级从[可下载的数字树面板](../topologies/README.md)或同版本本地树重计四叶，需要 C++17。输入目录分别为 `loci`、`z24-loci`、`z24-raw`、`chen-loci`、`onekp-loci` 下的 `topologies.tsv.gz`，列为 `locus`、`tree`。各面板的数字叶序、去枝和来源条件见提取程序和 [NOTICE](../../NOTICE.md)。正式归档含计算结果，没有另发上游完整原始资料。

```sh
python3 -IB tools/g23_replay.py --trees data --output .work/new-trials
python3 -IB tools/audit_g23.py --trees data --cells .work/new-trials
python3 -m tibo.challenge --verify --cells .work/new-trials
```

本轮已在小树上以四点距离穷举复核，另以不同解析器复核 17 项处理中 610 条真实单元，184 条可测、426 条存在缺侧。全部一致。此后以另一种算法重数了所有处理和记录，另发现 141 项主比较完全复用既往检验。见[核对表与方法](../audits/README.md)。验证程序和输入都可另作检查。研究为 AI 辅助分析，尚待独立复审。
