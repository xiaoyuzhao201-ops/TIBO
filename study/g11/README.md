# G11 · 重新拟合后，哪些取样组依然存在？

2026-12-27 UTC · `G11-r1` · [原方案](../../docs/research/98-g11-protocol.md) · [汇总](summary.json) · [逐枝核对 G23](comparison.tsv) · [留出位点](heldout.tsv) · [来源及许可](../../NOTICE.md)

G11 re-estimates relationships from Kew 4.0 gene trees. It searches over an expanded finite set of splits and checks every tied optimum of two separate half-data fits. The G23 comparison below uses exact sampled descendant sets, with no name-based interpolation. The two analyses reuse genetic observations.

## 先看不利结果

G11 在完整面板的训练分数很高，但两半分别拟合、在未参与拟合的位点计分后，尚无理由替换 G10。以每个训练集规范排序的第一棵最优树计，合并两份留出结果为 1,093,621,168,354,750,974 / 1,200,614,067,304,025,975。G10 在相同分母上为 1,093,633,315,638,541,994。

| 训练半集 | 另半实测位点 | G11 获较高分的位点 | 合并四叶数之差，G11 减 G10 | 等权位点比例之差 |
|---|---:|---:|---:|---:|
| 0 | 176 | 96 | +7,998,079,518,023 | +0.000013526 |
| 1 | 177 | 91 | −20,145,363,309,043 | −0.000014825 |
| 合计 | 353 | 187 | −12,147,283,791,020 | −0.000000690 |

胜负次数没有反映差异的大小。即使取每组并列解中留出计分最高者相加，G11 也未超过上述 G10 结果。表中没有按留出分数择树。数值是同样本、同位点的描述性比较，未推断显著性。

## 带边界的重建

353 棵 Kew 核位点树，20,475 个被子植物取样，10 个外部取样。只预设内外部分开的边界。完整条件拟合有 198,129 个候选簇、582,220 个三分区，局部相邻交换缺口为零，3 棵最优解并列。候选内最优分数为 1,093,835,104,601,151,921 / 1,200,614,067,304,025,975。末端重接未找到正增益。停机条件不证明全局最优，也不证明预设的内群天然单系。

完整解分别检查 40,947 个根位置。每个解有 336 个有效位点、2,241 条外部观测。按各自的遍历号，全量与归一化都选 1。两个半集分别选 40 和 1。汇集单外部取样等诊断后每棵有 3 个相关位置，合计造成 4 个候选组方向不稳。还有 1 个候选组未在全部并列解出现。这些组在更早条件下已经失去资格。

| 累积条件 | 保留非根内部组 |
|---|---:|
| 规范树中全部候选 | 20,473 |
| 并列树均有，固定候选重解时所有逐一删位点、两半和十个删桶都必选 | 16,939 |
| 规范树、各并列树和五种搜索终点，均在各自的相邻四侧通过局部要求 | 11,972 |
| 经全部指定根位核对 | 11,972 |
| 单独拟合两个半集，各自所有并列最优树的训练和留出检验均通过 | 10,820 |
| [其他核研究的原四侧未发现跨处理一致的稳健反向](locus_review.nwk) | 10,813 |
| [按原方案再排除发表树交叉](original_rule.nwk) | 10,680 |

训练半集 0 有 9 棵并列树，半集 1 有 3 棵。检查每棵实际出现的相邻四侧，不能把某一棵上的支持借给同一后代集合在另一棵上的不同邻居。共享 16,275 个分割，其中 10,851 个通过两向检查。数字再交完整面板候选和前序门槛才得到表中的 10,820。

最后一行记录原方案。项目现允许有证据的发表树分歧，另存前一行供检验。该行的 10,813 组并未全部通过 G23 直接挑战。外部位点按早期共同取样表计算，见 [inputs.json](inputs.json) 中的 panels。发表树拓扑按 G10 登记标识投影，见 projection。两者覆盖范围不同。

## 与 G23 交叉检验

[G23](../g23/) 的 31 个严格复核交叉组中，29 个在 G11 规范拟合中精确重现并通过根与起点条件，24 个通过两次半集重建和留出检验，也通过 G11 原四侧位点复核。其中只有 2 个通过旧方案最后的发表树筛选。旧登记范围不同，不能将余下 22 个自动改记为有遗传反证。

- `i10-n14108`、`i10-n17127` 未在 G11 规范树重现。
- `i10-n21038`、`i10-n21211`、`i10-n39210` 在两个半集重建中都缺失。`i10-n33324`、`i10-n37845` 在第二个半集中缺失。
- G23 另有一项固定四区、交替撤去半数位点的敏感性检验。31 组中 20 组通过这一项。与 G11 通过到位点复核阶段的 24 组取交集，剩 **16 组**。两项检查重用位点。16 组是事后核对结果，没有获得独立采样的含义。

这 31 组的 231 项 G23 主比较全部以 Zuntini 等 2024 为对手，130 项按共同登记单位，101 项进一步要求完全相同的运行号。后者是前者的取样子集。24 组中有 20 组在 G11 另有原四侧全处理同向，4 组仅未见跨处理一致反向。16 组交集中有 15 组全处理同向，例外是 `i10-n16075`。该例仍保留在交集中，以区分通过筛选与获得正面支持。

## 复算与可追踪性

克隆项目后只用 Python 标准库即可从 [G11 数值树](tree.tsv.gz)、[分支测量](measurements.tsv.gz)、[成对留出计数](heldout.tsv)及 G23 登记表重算 [判定表](decisions.tsv.gz)、两棵 Newick、交叉表和摘要。编号以 `i11-` 开始的内部节点只在本次候选内有效，跨版用全体后代登记号的集合核对。Newick 中叶标是 `tbm` 登记号。

```sh
python3 -IB tools/g11_compare.py
python3 -m unittest discover -s tests -p 'test_g11.py'
```

`ties` 是两个并列替代解，`endpoints` 依次是 guided、average、nj、search、internal。P 表示该范围的相邻侧通过撤一位点多数，W 为未通过，横线为集合缺失。`train0` 和 `train1` 区分 pass、weak、incomplete、absent。`broken` 按代表树和根位置记录，absent 是集合缺失。`tree_` 开头列为发表物种树交叉状态。外部位点列中 ab 支持当前分组，ac、bc 支持两种替代方向。sister 表示相邻侧改变，不用于裁定。没有完整材料、位置不一致和测不到多数分别保留。

[分件归档](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g11-r1)提供搜索轨迹、定根表、拟合分区、各位点省略、交替半集留出和外部研究计算。各 ZIP 都可单独读取。所有分件解压到同一个新目录可恢复 G11 工作记录。[校验清单](TIBO-G11.zip.sha256)逐一核对整个 ZIP，每个包另含文件摘要。

```sh
gh release download g11-r1 -R xiaoyuzhao201-ops/TIBO -D proofs
cd proofs
shasum -a 256 -c TIBO-G11.zip.sha256
for f in TIBO-G11-*.zip; do python3 -m zipfile -e "$f" .; done
for f in FILES-*.sha256; do shasum -a 256 -c "$f"; done
```

从来源重算还需同版本的上游基因树、G10 数据和登记材料，未把这些上游库随 ZIP 重发。具备完整研究环境时，从项目根目录执行以下命令。程序在临时目录重算并核对档案。最后两步需指定尚不存在的输出目录。

```sh
A=proofs/G11
for f in solution alternative-1 alternative-2; do
  python3 -IB tools/root_votes.py "$A/crown/full/step2/$f.nwk" --verify "$A/rooting/$f"
done
python3 -IB tools/omit_inference.py --expanded --archive "$A"
python3 -IB tools/score_inferred.py --expanded --archive "$A"
for f in 0 1; do python3 -IB tools/half_checks.py "$f" --archive "$A"; done
python3 -IB tools/peer_loci.py --base "$A/scores/candidate.tsv.gz" --roster data/extent/roster.tsv.gz --verify "$A/peers"
python3 -IB tools/g11_screen.py --archive "$A" --out new-inputs
python3 -IB tools/g11_compare.py --source new-inputs --output new-inputs
```

本轮在 360 份存档原件的副本上继续拟合，保留原件，三组根检验、全部省略、两半并列检查、局部位点和外部面板均经重复运行核对。初始搜索沿用前次轨迹。重新执行同一实现检验可重现性，仍需独立审查。
