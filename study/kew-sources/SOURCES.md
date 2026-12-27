# 复算八组的来源核对

版本 g20261227.24 · 2026-12-27 UTC · [结果札记](README.md) · [代码](audit.py) · [原件摘要](sources/originals.tsv)

## 只用仓库

在仓库根目录用 Python 3.10 或更新版本。仅使用标准库，无网络请求。默认只读，输出模式要求目标目录尚不存在。

```sh
python3 -IB study/kew-sources/audit.py
python3 -IB study/kew-sources/audit.py --out new-source-audit
```

程序从 [G24](../g24/README.md) 的 decisions 筛出严格且与 Kew 交叉的组，从 [G23](../g23/README.md) 的 scaffold 取成员，从 [公开树表](../../site/data/) 的 kew4、nuclear、catalog 取树和样本身份。先枚举所有交叉，再核对 G24 的 checks、matching、projections、matrix 和主处理 evidence。只重算成员、投影、覆盖和邻接关系，票数读自既有证据表。逐位点重计见 [G24 的复核命令](../g24/README.md)。

此模式把本目录 sources 中的摘录当作输入。程序还交叉检查其中能从仓库恢复的成员、取样身份、支持字段和共同祖先范围。旧版原树、ENA 的登记内容、骨架成员来源等需用下述原件模式重查。两种模式都不会接触序列或估计新树。

| 输出 | 范围 |
|---|---|
| [groups.tsv](results/groups.tsv) | 八组。A 为 Kew 取样数。K 为 Kew 4.0，Z 为 Zuntini 2024。unit 与 runs 分别表示同单位、同一完整运行号。mrca 是匹配成员在原树的最近共同祖先，mrca_tips 为全部后代数，extra_matched 是同一匹配范围内额外的后代数。backbone 计本次匹配到的 Zuntini 骨架成员。 |
| [crosses.tsv](results/crosses.tsv) | 20 个对手各有 full、unit、runs 三行。adjacent_in_angiosperms 只检查全取样的结构，三行重复标明。Kew 枝的两个直接子组须恰为 X 和 Y，姐妹组须恰为 Z 或 D，余下的一区由全体被子植物取补集。left 是 Kew，right 是 Zuntini。usable 为可测位点数，xz 为等权均值，min_xz 是逐一撤去可测位点后的最低均值，half0、half1 为交替分半判定。 |
| [focus.tsv](results/focus.tsv) 与 [registration.tsv](sources/registration.tsv) | 六个小组共 15 份，另列 k4-n09512 的 X、Y 和 k4-n06713 的 Z，共 20 份。K_line 与 K_voucher_line 分别是两个清单的物理行号，含表头。Z_line 是补表 1 的工作表行号。ENA_voucher_present 为查询当日凭证字段是否有值。空白表示缺项或不适用，原表的短横线保留。 |
| [gaps.tsv](results/gaps.tsv) | 两个大组各取指定对手四区中不超过 500 份的区，逐行列出取样、对应登记及缺口。其余大区可由脚本中的 crosses 和 matching 重建。 |
| [history.tsv](sources/history.tsv) 与 [pairs.tsv](sources/pairs.tsv) | 在每棵原树单独找最小覆盖分支。前者含六个小组，后者为文中涉及的七对材料。只有当两者都有对应取样才给出数字。*Trithuria austinensis* 在 Kew 4.0 复用旧版运行的一部分，pairs 的对照仅追踪重叠材料。 |
| [shared.tsv](sources/shared.tsv) | 每个旧版与 Kew 4.0 单独匹配。限两边一一对应的单一运行号，排除多运行、组装号、重复号和仅凭名称的推定。小组自身需要时补入一份有双重编号证据的 OneKP 对应，单列 in_A_OneKP。old_extra 与 K4_extra 各计该范围内在候选最近共同祖先之下、候选之外的末端。两个额外数相同不能推知额外成员相同。 |
| [supports.tsv](sources/supports.tsv) | Kew 三棵树按完整后代集合对齐。astral_iv 与 wastral 为两棵简表树的原始标注，q1、q2、q3、localPP 为详细树字段，保留原精度。 |
| [backbone.txt](sources/backbone.txt) | 将作者骨架叶名与补表 1 的 AE 栏唯一匹配，核对 AB 栏后，列出能在公开目录中定位的 1,324 个被子植物 ID。原树另有 12 个外部末端。 |

## 用原件重查

```sh
python3 -IB study/kew-sources/audit.py --pristine ORIGINALS --extra ADDITIONS
```

用本地路径替换两个目录名。可加 `--out new-source-audit` 输出到新目录再比较。未加时要求原件摘要和全部输出与存档一致。ENA 在线记录可能更新，优先逐字段核对差异。摘要为 SHA-256，ZIP 内文件取解压后的指定成员，其他文件取原始字节。程序不下载原件。

1. 在 `ORIGINALS/kew/` 放 [4.0 清单目录](https://sftp.kew.org/pub/paftol/releases/4.0/) 中的 `sequence_manifest.txt` 和 `specimen_manifest.txt`，以及[物种树目录](https://sftp.kew.org/pub/paftol/releases/4.0/tree/species/) 的 `treeoflife.4.0.tree`、`treeoflife.wastral.4.0.tree`、`treeoflife.all_support_values.4.0.tree`。第一份清单只含登记元数据。另把同版 `revised_specimen_nomenclature.txt` 存入 `ADDITIONS/revised_specimen_nomenclature.4.0.txt`。
2. 在 `ORIGINALS/` 放 [Zuntini、Carruthers 等归档](https://doi.org/10.5281/zenodo.10778207) 的 `Figures_tables_files.zip` 与 `Trees.zip`。仅读取前者的 Supplementary_Tables.xlsx 和后者的 1_backbone_tree.tre、2_global_tree.tre、2_global_tree_original_label.tre。用具名全树检查有根后代集合，数字标签版的树根不同，允许以补集匹配无根分割。
3. 在 `ADDITIONS/` 放 [2.1 树](https://sftp.kew.org/pub/paftol/releases/2.1/tree/species/treeoflife.2.1.tree)和 [3.0 树](https://sftp.kew.org/pub/paftol/releases/3.0/tree/species/treeoflife.3.0.tree)，保留原文件名。[2.1 清单](https://sftp.kew.org/pub/paftol/releases/2.1/sequence_manifest.txt)和 [3.0 清单](https://sftp.kew.org/pub/paftol/releases/3.0/sequence_manifest.txt)分别保存为 `sequence_manifest.2.1.txt` 和 `sequence_manifest.3.0.txt`。2.1 目录内的说明正文写作 2.0，本表以实际目录、文件名和摘要定位。2.1 树含两组重名重复末端，按各次出现分别计数，重复号不进入跨版匹配。
4. 按 registration.tsv 的 run_accession 在 `ADDITIONS/` 放 20 份 ENA 登记报告，各用运行号加 `.tsv` 作文件名。沿用[报告示例](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR3487348&result=read_run&fields=run_accession,study_accession,sample_accession,secondary_sample_accession,scientific_name,sample_title,specimen_voucher&format=tsv)的参数和字段顺序，逐项替换 accession。只保留必要的登记事实、凭证字段是否有值及可核对的 OneKP 代码。

## 来源和许可

- Board of Trustees of the Royal Botanic Gardens, Kew，Plant and Fungal Trees of Life。[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)，Systematic Biology 71，301–319。Kew Tree of Life Explorer [2.1 目录说明](https://sftp.kew.org/pub/paftol/releases/2.1/kew_tree_of_life_release_notes_2.1.txt)、[3.0](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)、[4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)。按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 摘录登记与支持字段，重排并计算后代集合。另参阅提供方关于预发表资料的使用建议。
- [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)，Nature 629，843–850。[Zenodo 归档](https://doi.org/10.5281/zenodo.10778207)按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 摘取表格定位、对齐样本和树，重算成员范围。论文与数据分列。
- [One Thousand Plant Transcriptomes Initiative 2019](https://doi.org/10.1038/s41586-019-1693-2) 的 [CyVerse 归档](https://doi.org/10.25739/8m7t-4e85)按 [ODC PDDL](https://opendatacommons.org/licenses/pddl/1-0/) 核对样本号。ENA 仅引[登记报告](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)中的核查事实，不转授档案数据库权利。
- 脚本按项目 [MIT 许可](../../LICENSE) 使用。研究材料各依原许可，见[项目来源说明](../../NOTICE.md)。本次对照和解释由 TIBO 整理，不代表原作者采用这些分组。
