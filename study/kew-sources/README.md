# G24 八个分歧组的取样、原树和骨架

2026-12-27 UTC · g20261227.24 · [G24 统计与协议](../g24/README.md) · [来源和复算](SOURCES.md) · [逐枝结果](results/crosses.tsv)

**先核对原树上是哪几份材料。** G24 严格层仍有八组与 Kew 4.0 交叉。六个小组的全部 15 份取样都能在 Zuntini 等 2024 年的数据中逐一找到相同运行号，五组在该研究发表的全树上恰好成组，另一组没有。两个大组只能比较部分取样。这里的交叉按后代集合识别，名称用于说明结果。

## 同一组材料在树上占多大范围

下表是各树中容纳目标全部末端的最小有根分支所含末端数。数字等于目标数才表示该组在完整树上单独成组。数字较大时，最小共同祖先还包含其他材料。不能用两个版本的数字相减推断演化距离。Kew 旧版按发布目录标示，旧树标有 † 的两行各有一份通过 OneKP 样本代码关联。其他小组均按完整单一运行号对应。见[原树逐组键](sources/history.tsv)、[取样登记](sources/registration.tsv)与[完整投影](results/groups.tsv)。

| G10 组 | 比较的材料 | 目标数 | Kew 2.1 | Kew 3.0 | Kew 4.0 | Zuntini 全树 |
|---|---|---:|---:|---:|---:|---:|
| i10-n12370 † | *Stackhousia spathulata*、*S. minima* | 2 | 108 | 2 | 110 | 2 |
| i10-n29304 | *Corymbium cymosum*、*C. glabrum*、*C. villosum* | 3 | 3 | 3 | 1,672 | 3 |
| i10-n14108 † | *Muntingia calabura*、*Cytinus sanguineus* | 2 | 540 | 1,154 | 140 | 222 |
| i10-n14780 | *Camptostemon schultzii*、*Howittia trilocularis*、*Lagunaria patersonia* | 3 | 3 | 3 | 150 | 3 |
| i10-n18353 | *Daniellia ogea*、*Neoapaloxylon tuberosum*、*Brandzeia filicifolia* | 3 | 3 | 3 | 29 | 3 |
| i10-n21510 | *Kjellbergiodendron* sp.、*Whiteodendron moultonianum* | 2 | 188 | 147 | 288 | 2 |

旧版和新版的取样范围差异很大。若只看 Kew 3.0 和 4.0 间一一对应的 7,239 个单一运行号，*Corymbium* 三者在旧树上仍单独成组，在新树的最小共同祖先下仍额外包含 153 个共有末端。对 *Stackhousia* 补入下述 MFEA 样本对应后，两树各额外包含 0 与 88 个共有末端。即使把新加入的取样从成树上剪掉，分歧仍在。加入取样后重新估树可能改变已有成员间的关系，这种影响仍未分离。[跨版共同取样](sources/shared.tsv)

### 两份 Stackhousia

| Kew 4.0 | Zuntini 样本及补表 1 行 | 运行登记 | 样本登记 |
|---|---|---|---|
| k4-s09674 · *S. spathulata* | s17707 · 4418 | [ERR3487348](https://www.ebi.ac.uk/ena/browser/view/ERR3487348) | SAMEA5881854 · ERS3670315 |
| k4-s09680 · *S. minima* | s08547 · 4417 | [ERR7619745](https://www.ebi.ac.uk/ena/browser/view/ERR7619745) | SAMEA11053122 · ERS8702831 |

旧版 Kew 为 *S. spathulata* 标 MFEA。ENA 的[运行报告](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR3487348&result=read_run&fields=run_accession,secondary_sample_accession,sample_title&format=tsv)在样本标题给出 MFEA，样本号 ERS3670315 也与 OneKP 的 MFEA 相合。可以追踪到同一份登记材料，旧版输入与新版输入的加工状态仍有差别。OneKP 缺另一份 *S. minima*，不能单独复核这一对。

四条 Kew 交叉枝每条各有 81 个可测位点。全取样 XZ 的位点等权均值约 0.998741–0.999997。同运行比较每条各 75 个可测位点，Zuntini 面板均值约 0.8710–0.8786。四条枝大量复用观测，不能把位点数相加。结论限于这两份材料的相对位置。

### 三份 Corymbium

| Kew 4.0 | Zuntini 样本及补表 1 行 | 运行登记 | 样本登记 |
|---|---|---|---|
| k4-s15148 · *C. cymosum* | s24347 · 534 | [SRR6072274](https://www.ebi.ac.uk/ena/browser/view/SRR6072274) | SAMN07661072 |
| k4-s15820 · *C. glabrum* | s24405 · 535 | [SRR6072271](https://www.ebi.ac.uk/ena/browser/view/SRR6072271) | SAMN07661073 |
| k4-s15821 · *C. villosum* | s21173 · 536 | [SRR6072272](https://www.ebi.ac.uk/ena/browser/view/SRR6072272) | SAMN07661074 |

三者出自同一个[登记项目 PRJNA407681](https://www.ebi.ac.uk/ena/browser/view/PRJNA407681)，有三个不同样本号。两研究逐一复用相同的三个运行。Kew 标本清单、Zuntini 补表及本次 ENA 报告中均未找到可互核的凭证条码，不能从三个登记号推出三个独立馆藏来源。

两条 Kew 交叉枝各有 299 个可测位点，全取样 XZ 均值约 0.9301 与 0.9314。同运行比较各 292 个可测位点，Zuntini 面板均值均约 0.897。还要单独问三者内部如何排列。Kew 2.1、3.0 和 Zuntini 全树把 *cymosum* 与 *glabrum* 并在一起，Kew 4.0 把 *glabrum* 与 *villosum* 并在一起。[逐对共同祖先](sources/pairs.tsv)可复查。G24 主处理中内部二元组 i10-n29305 未分清，保留三元组不代表内部次序已经确定。

## 骨架约束能解释差异吗

**现有资料能定位约束所在的步骤，不能判定某个冲突由该约束造成。**

- [Kew 4.0 发布说明](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)说明各位点的骨架树约束 FastTree 的初始引导树，随后还估计并合并子树，最后由 weighted ASTRAL 估计物种树。说明没有把最终物种树规定为某个固定分类骨架。本次未取得能逐叶核验的 Kew 4.0 骨架成员表，不能拿其他版本的名单代替。
- [Zuntini、Carruthers 等的原文 Methods](https://repository.naturalis.nl/pub/800677/Zuntini-2024-Phylogenomics-and-the-rise.pdf#page=9)分别说明骨架物种树用于划分分析组、相应骨架基因树约束全局基因树。将[作者补表 1](https://doi.org/10.5281/zenodo.10778207)的 AB 列与作者骨架树的 1,336 个末端逐一比对，两者相合。上述两份 *Stackhousia* 和三份 *Corymbium* 均不在该骨架。缺席排除了直接用这五个骨架末端固定其相互次序的解释，仍不能排除其他末端、分组或引导的间接影响。
- i10-n14108 两份恰好都在 Zuntini 骨架中，最小共同祖先覆盖 28 个骨架末端。两份材料的位点方向、原树分歧、共同可见位点少和馆藏记录差异须一起读。[原始材料复核](../material/README.md)

还有一层更直接的区别。G24 把候选 A 和 Kew 分支 B 的交集记为 X，仅属 A 的记为 Z，仅属 B 的记为 Y，其余被子植物为 D。每区各取一份，在每个可测位点计算 XZ 与 YD 相对的比例，保留未解，再对位点等权。Kew 原枝的 q₁ 描述原枝局部划分。[weighted ASTRAL 的方法论文](https://doi.org/10.1093/molbev/msac215)也说明了加权与普通四叶计数的区别。

**20 对中有 19 对的四区与 Kew 原枝相邻的四个子树不完全相同。** 这包括上述两个焦点组的全部六对。即使某条原枝的局部后验很高，也不能把它与 G24 的 XZ 当作互补概率。[四区逐枝核对](results/crosses.tsv) · [原始支持值](sources/supports.tsv)

唯一在去掉外群后四区吻合的是 i10-n06073 对 k4-n06713。Kew 的 weighted ASTRAL 树文件给该枝标 0.98，同一拓扑经 ASTRAL-IV 另计，默认树标 0，详细表的 localPP 为 0.000253338。原枝 q₁ 为 0.418157，q₂ 为 0.560412。G24 全范围的 XZ 均值 0.560411799875061 四舍五入后与 q₂ 相合。这里保留原始列名，不能仅凭数值接近给所有枝的 q₂ 指定方向。仅靠这些文件还不能分离加权、搜索、位点处理和引导各自的影响。

## 两个大组丢掉了哪些取样

| 候选及 Kew 对手 | 范围 | X | Z | Y | D |
|---|---|---:|---:|---:|---:|
| i10-n00057 · k4-n09512 | Kew 全范围 | 3 | 20,444 | 1 | 27 |
| 同上 | 同单位 | 1 | 8,113 | 1 | 8 |
| 同上 | 同运行 | 1 | 7,264 | 1 | 6 |
| i10-n06073 · k4-n06713 | Kew 全范围 | 208 | 1 | 64 | 20,202 |
| 同上 | 同单位 | 67 | 1 | 14 | 8,041 |
| 同上 | 同运行 | 65 | 1 | 14 | 7,192 |

**i10-n00057。** 三个对手均以 *Trithuria filamentosa* 为唯一 Y。最小的对手 k4-n09512 有三份 *Ceratophyllum* 属于 X，只有 *C. demersum* [SRR9651191](https://www.ebi.ac.uk/ena/browser/view/SRR9651191) 能同运行对应。另两份为 ERR16922351 和 SRR6374676，后者的 [ENA 名称](https://www.ebi.ac.uk/ena/browser/view/SRR6374676)与 Kew 清单不同，仍按原登记分别保留。

Kew 2.1、3.0、Zuntini 全树及其骨架都把 *T. filamentosa* 与 *T. austinensis* 配成一对。Kew 4.0 的 *T. austinensis* 同时登记 ERR16916968 和 ERR4179984，Zuntini 只有后者。因此它属于 D 区同单位比较，退出同运行比较。另两条较大交叉枝在同运行的 Zuntini 面板各有一半位点未分清，G11 也未找回该组。Zuntini 全树容纳 7,265 份同运行候选的最小分支有 9,491 个末端，额外末端都在本次匹配范围外。不能说它完整重现 20,447 份材料的候选。

**i10-n06073。** 唯一的 Z 是 *Dupontiopsis hayachinensis*，[ERR7621075](https://www.ebi.ac.uk/ena/browser/view/ERR7621075) 对应 s14281，双方均有 K001418192。209 份中只对应 68 份同单位，进一步限同运行后剩 66 份。差额为 *Puccinellia tenuiflora* 和 *Lolium perenne*，两边各自同用 GCA_012064385.1 和 GCA_001735685.1，属于组装登记号。Zuntini 全树容纳这 66 份的最小分支含 89 份，其余 23 份在同运行匹配范围外。全范围与同运行比较分别只有 89 和 73 个可测位点。

[逐样本缺口](results/gaps.tsv)列出上述两对中较小的三区。对另外三组还须注意，i10-n18353 的 ERR5084321 在 Kew 4.0 [订名表](https://sftp.kew.org/pub/paftol/releases/4.0/revised_specimen_nomenclature.txt)由 *Brandzeia* sp. 更新为 *B. filicifolia*，Zuntini 保留旧名，该组未通过全部分半。i10-n14780 虽通过分半和 G11 复核，最弱同运行比较的撤一位点均值仅约 0.518。i10-n21510 的 *Kjellbergiodendron* 只鉴定到属，G11 找回成员但未过位点复核。没有据此补画或改动分支。

本次属于对已选结果的事后核查，未独立重估任何树，也未复核实体标本。优先补证应寻找其他凭证的同种独立取样，以及带有逐位点成员标识的 Kew 骨架树和中间树。现有结果可定位差异，尚不能裁定具体机制。[复算范围、许可与出处](SOURCES.md)
