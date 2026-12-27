# G33 新异议的材料与外部树来源调查

2026-12-27 UTC。范围为 [G33 保留表](../g33/results/retained.tsv)中 `status=crossing` 且 `disputed=0` 的 18 个候选及 113 项交叉。另查 `i10-n20653` 三个单叶位置的材料。没有判读新树分组方向或支持数字，也没有据此改动任何配对、候选或现行结论。

**目前最具体的新线索是石蒜科作者逐基因树。登记可覆盖两项全 D 问题，但未取得可核对的树末端。** 其他已查来源中，Kew 2.1 可覆盖 16 个候选，涉及同平台和同运行的版次复用。尚未核实一份同时满足可取得、可精确对应、四区齐全且为独立遗传取样的外部树。本次仅调查所列来源，尤其前两科，未穷尽文献。

## 1　石蒜科 i10-n01423

[Meerow、Gardner 和 Nakamura 2020](https://doi.org/10.3389/fpls.2020.582422)的[补表 1，Figshare v1](https://doi.org/10.3389/fpls.2020.582422.s011)取 A 列实验室编号、F 列登记号，与 [PRJNA635412 的 ENA 运行登记](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA635412&result=read_run&fields=run_accession,sample_accession,secondary_sample_accession,study_accession,scientific_name,sample_alias&format=tsv) 中的 `sample_alias`、`sample_accession`、`run_accession` 对照。F 列实为 BioSample 号。原表行号含标题、列名两行。

| 原表 | 样本别名 | F 列 | ENA 反查别名后对应的 BioSample | 运行与 G10 |
|---|---|---|---|---|
| 77 | M769 | SAMN15066182 | [SAMN15066182](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN15066182) | [SRR11927318](https://www.ebi.ac.uk/ena/browser/view/SRR11927318) · 727 |
| 81 | M740 | SAMN15066117 | [SAMN15066186](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN15066186) | [SRR11927314](https://www.ebi.ac.uk/ena/browser/view/SRR11927314) · 723 |
| 12 | M735 | SAMN15066117 | [SAMN15066117](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN15066117) | [SRR11927401](https://www.ebi.ac.uk/ena/browser/view/SRR11927401) · 不在 7,239 对内 |

D 列凭证数字与按别名核到的样本登记相符，77、81、12 行分别为 5411、5795、3517。81 行 F 号与 12 行相同，而在 ENA 它只对应 M735。不能据此把两份材料合并，亦不能擅改原表。[2023 勘误](https://doi.org/10.3389/fpls.2023.1151864)处理的是分类学补充文本格式，未提供上述表号的更正。

100 行均能按别名逐一定位，89 行所列 BioSample 号与 ENA 一致。另 11 行包括 13–15、34–40 和 81。再要求原 F 号不被其他行使用，剩 88 行。[逐行摘记](amaryllis.tsv)只列与调查相关的行、冲突行及重复号两端。与[冻结的配对](../kew3_pair/README.md)相交，按项目运行号得到 19 份，进一步核验为 18 份，差一份 M740。这里的 `eligible` 同时要求进入本项目配对。没有根据物种名补行。

下表给出**潜在四叶数**，按原项目 19 份 → 双标识核验 18 份。完整对手键在[逐项表](scope.tsv.gz)的 `B`，由 `node` 和 `B` 共同定位 [G33 原始分区](../g33/inputs/cases.tsv.gz)。

| B 前缀 | 核验后 X/Z/Y/D | 全 D | DA | DB | C |
|---|---:|---:|---:|---:|---:|
| `00950e59` | 12/1/4/1 | 52 → 48 | 0 | 0 | 0 |
| `6cda0f19` | 1/12/0/5 | 0 | 0 | 0 | 0 |
| `81c53f61` | 12/1/1/4 | 52 → 48 | 0 | 39 → 36 | 0 |

727 是首、末项的唯一 Z 和中间项的唯一 X。719 的 `ERR5034006` 未在该项目中，恰为中间项唯一 Y，也是首、末项唯一 DA。首项全 D 仅 691。重复使用同一份样本或同一运行产生的四叶不能当成独立重复。

[Dryad 数据](https://doi.org/10.5061/dryad.573n5tb4j)标 CC0 1.0，[API 版本 5，88247](https://datadryad.org/api/v2/versions/88247/files)列 `ASTRAL_Analyses.zip`，文件 459717，7,712,319 字节，[清单](https://datadryad.org/api/v2/files/459717)给出 SHA-256 `2a87a0261f0166047f6a239eb492bf331566be69077ec0f24ac511def0546cf9`。说明列出四组逐基因树。查阅时页面明确要求登录，未下载。摘要只来自目录，未校验本地包，树叶是否带 M 号、是否逐位点含四区均未核实。即便将来核实，也涉及与 Kew 复用同一运行。

## 2　兰科与禾本科

- [Pérez-Escobar 等 2024](https://doi.org/10.1111/nph.19580) 的 [Figshare v1](https://doi.org/10.6084/m9.figshare.22245940.v1) 中 `Tabs_v3_R3_vSUB.xlsx`、`SuppMat_S1` B 列有 450 次运行号，448 个不同号。两处重复号全部排除。230 个与本项目配对一致，在 10 个兰科候选中能覆盖 7 个的至少一项全 D，共 50 项。另查 `10.PPtrees.AAR.rar` 里的 10 个无序末端集，均为同样的 1,938 个标签，不含显式运行号。论文图 2 和方法说明这些树把 Sanger 资料按属嫁接到核资料树。不能将 S1 的核取样号码直接移给嫁接后的叶。Figshare API 许可字段空，[DataCite v1](https://api.datacite.org/dois/10.6084/m9.figshare.22245940.v1)列 CC BY 4.0。仅发布核查数字。
- [Pérez-Escobar 等 2021](https://doi.org/10.1002/ajb2.1702) 的 [Zenodo 6779447](https://zenodo.org/records/6779447) 标 CC BY 4.0，著录中同时列比对和基因树。目录只见 `nuc.rar`、`NoDups.rar`，未能事先确认哪份仅含树，未取附件。另核 [Dryad 397866](https://datadryad.org/api/v2/versions/397866/files) 与 [384506](https://datadryad.org/api/v2/versions/384506/files) 两份兰科目录，均未认出可单取的树文件。
- 禾本科 `i10-n07817` 的 4147、4149 运行分别为 `SRR16103875`、`SRR16103874`。项目 [PRJNA756291](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA756291) 的 293 条运行中有 115 条精确相交，唯 `c62b8645` 可覆盖全 D，尚未核实其原作者的可用树。[Grass Phylogeny Working Group III](https://doi.org/10.1111/nph.20263) 的 [Zenodo 13778480](https://doi.org/10.5281/zenodo.13778480) 是另一组资料。按样本表的 `repo_accession` 和唯一 `analysis_ID` 对照 `astralpro_trees.zip` 的三个无序叶集，分别有 429、429、428 个相同运行的精确对应，均无四区齐全的问题。样本表中同名的 1625 行为另一运行 `SRR5121191`，1679 行未给运行。数据记录标 CC BY 4.0，不重发原件或上游程序。

## 3　同平台的早期版次

将 [Kew 1.1](https://sftp.kew.org/pub/paftol/releases/1.1/) 和 [2.1](https://sftp.kew.org/pub/paftol/releases/2.1/) 的 `sequence_manifest.txt` 同整棵总树的无序末端核对。只取完整唯一运行且末段唯一对应的行。1.1 目录的树文件名仍为 1.0。与 7,239 对相交后分别有 1,565 和 6,099 份。前者有 1 个候选、5 项全 D，后者有 16 个候选、108 项全 D，未覆盖石蒜科和禾本科。2.1 另有 108 项 DA、108 项 DB、45 项 C 可测。只能作为旧版处理对照。遵照 [Kew 数据使用说明](https://treeoflife.kew.org/data-access)引用 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)及各版，许可 CC BY 4.0。

## 4　另查柳叶菜科 i10-n20653

[三份材料号和原枝键](onagraceae.tsv)中的 3.0、4.0 行号均不计表头。三运行在 Kew 两版逐一复用，彼此运行和 BioSample 均不同。没有根据位点结果重新指定材料。

| G10 与位置 | 直接核证 | 缺口或复用 |
|---|---|---|
| 6798 · Z · *Gongylocarpus rubricaulis* | [SAMEA7755948](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7755948) 与两版均有 K001275303。[K 馆记录](https://www.gbif.org/occurrence/5183509522)采集号 2519，1936 年相符。 | 未在现有跨库目录发现第二条同运行记录。 |
| 6794 · Y · *Fuchsia excorticata* | [SAMEA7755419](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7755419) 为 K 活体收藏，2006-1708。4.0 补列 `*1`，两版均无标本条码。 | Z24 第 6066 行 R 及 [GBIF 引文](https://api.gbif.org/v1/occurrence/4527471163/verbatim)均能定位 s09165，共用 ERR5034437。 |
| 6791 · DA、DB、C · *Ludwigia octovalvis* | [SAMEA7754380](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7754380) 的采集号为 2245，年份 2005。3.0 与 Z24 第 6069 行列 K。4.0 列 NH0132060-0，[NH 馆记录](https://www.gbif.org/occurrence/2005449005)号、年均相符。 | [GBIF 引文](https://api.gbif.org/v1/occurrence/4527473446/verbatim) 指向 s04313 及同一 ERR5033400。[PRE 另一记录](https://www.gbif.org/occurrence/3708931081)同名同号但 1937 年，不能按号并入。 |

Z24 指 [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0) [Zenodo v1](https://doi.org/10.5281/zenodo.10778207) 补表 1，A 为标识，P/Q/R 为凭证、馆与专项收藏，U 为运行号。馆藏登记差异仍待原始标签或转存记录说明。重复引用没有增加独立取样。本核查不以这些登记解释任何位点的方向或缺测。

## 复查

[逐候选统计](coverage.tsv)按来源汇总四区齐全的问题数。[输入摘记](matches.tsv.gz)只列 G10 号。`am_project`、`grass_project` 是项目运行名册，`am_checked` 另核别名与 BioSample，`orchid_S1` 是核取样表。它们都只是材料名册上限。其余五项经过总树标签核验。不同来源不可相加。[来源索引](sources.tsv)含公开地址、局部文件名与原始字节摘要，覆盖数据和元数据。没有随附第三方表格、凭证图或树。原项目许可各自保留，ENA 见[公开登记原则](https://www.ebi.ac.uk/training/online/courses/ena-quick-tour/get-help-and-support-on-ena/)，GBIF 馆藏与 Z24 资料按 CC BY 4.0，Dryad 两份兰科目录标 CC0。

从仓库根目录运行，第一条只用标准库和公开摘记复核编号、分叉键及各区计数。第二条另取来源索引所列文件重建配对，`--z24` 独立核作者表，`--tar` 可选，要求支持 RAR 的 bsdtar。动态元数据若变更会停止并提示复核。程序不联网。

```sh
python3 -IB study/hold34/check.py
python3 -IB study/hold34/check.py --archive /path/to/sources --z24 /path/to/Figures_tables_files.zip --tar bsdtar
```
