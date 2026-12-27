# 同一批材料，为什么能给出不同分组？

2026-12-27 UTC · G23 交叉候选材料核查 · [逐组统计](groups.tsv) · [逐条定位](trace.tsv) · [逐位点观测](visibility.tsv) · [复算程序](audit.py)

**31 组中，只有 12 组的全部成员都能与 Zuntini 等 2024（Z24）严格配对。** 其中 9 组的全部成员在两边都有完全相同的运行号。其余各组的直接比较只能检验投影到共同材料之后的关系。例如 `i10-n33324` 的 1,312 份 Kew 记录中，470 份能严格配对，438 份运行号完全相同。局部比较可以支持这些共同材料，余下 842 份在 Z24 的位置仍待核查。

这里还查到一例具体的分歧。固定两份铃兰与 Z24 给它们各自配的近邻，Z24 自己的 47 个共同可见位点中，39 个把两份铃兰放在同一侧，4 个符合其发表整树的分割。这个结果涉及四份指定材料，不能推及所有铃兰。

本札记是在看过 [G23](../g23/) 和 [G11](../g11/) 结果之后提出的**事后探索**。候选和对手已经确定，未按名称改树、挑选胜者或订正原始登记。登记按研究中的末端记录核算。一个末端可能含多个运行，一个运行也可能来自混合材料。以下三例均在两套研究中复用相同的运行号。

## 1　铃兰的两个对手 · `i10-n01605`

以 Z24 归档物种树中两份铃兰**各自直接相邻的末端**补齐四份材料。原始来源为 [Kew 4.0 运行表](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt)及 [Z24 补表 1](https://doi.org/10.5281/zenodo.10778207)，行号含表头。各运行链接可查 ENA。表中 K4、Z24 数字为相应位点树的末端序号，Z24 的 s 号是作者标签。

| 代号与原表名称 | K4 序号／表行 | Z24 序号／标签／表行 | 运行号与 BioSample |
|---|---|---|---|
| A · *Convallaria pseudomajalis* | 810／4617 | 8709／s31534／8887 | [SRR8298305](https://www.ebi.ac.uk/ena/browser/view/SRR8298305) · SAMN10534251 |
| B · *Convallaria keiskei* | 811／4616 | 8727／s20207／8886 | [SRR8298304](https://www.ebi.ac.uk/ena/browser/view/SRR8298304) · SAMN10534250 |
| C · *Aspidistra fenghuangensis* | 817／1740 | 8710／s31531／8871 | [SRR11190988](https://www.ebi.ac.uk/ena/browser/view/SRR11190988) · SAMN14167760 |
| D · *Aspidistra saxicola* | 818／1741 | 8728／s21157／8872 | [SRR919298](https://www.ebi.ac.uk/ena/browser/view/SRR919298) · SAMN02203545 |

**凭证回查。** A、B 在 K4 与 Z24 的凭证栏都没有给出可用值。它们来自同一叶片转录组项目 [PRJNA508825](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA508825)，原研究本就将其列为一个地理间断分布的比较对。[Dong 等 2019，表 1 和数据说明](https://doi.org/10.7554/eLife.45199)的[补表 11 第 10、11 行](https://cdn.elifesciences.org/articles/45199/elife-45199-supp11-v4.xlsx)通过 I 列 BioSample 可分别定位到 B、A。B 记为 *C. majalis* var. *keiskei*，E 列列出 FMNH 凭证。A 记为 *C. majalis* var. *montana*，E 列带星号，第 1 行说明有照片凭证。查到了凭证出处和类型，尚未看过凭证本身。四份运行的 ENA 登记均为 RNA-Seq，Z24 补表 T 列对 B、D 仅标为未细分的 SRA 数据。不能从这一列推出鉴定质量较差。

**整树给出两种分法。** Z24 把 A 与 C、B 与 D 分成两对。对应原枝 `z24-8486388d4a5c04c5` 与 `z24-34c8db2a8b3d721e` 的 `q1` 分别为 0.463432、0.522257，`pp1` 分别为 0.981567、0.995927。K4 将 A 与 B、C 与 D 配对，原枝为 `k4-n01624`、`k4-n01637`。G11 规范拟合的 `i11-n33992` 也只含 A、B。各原枝的相邻取样范围不同，原树支持值不计入下面的固定四叶票。

**每个位点给一票。** 先各取四叶均在树上的位点，再按共同位点号配对。只在原树存在明确的二对二分割时记录方向。AB 表示 AB 与 CD 分开，AC、AD 同理。这里的 A 至 D 为本例四份材料的代号，区别于 G23 遍历的四个区域。

| 面板与范围 | 位点 | AB · 候选 | AC · Z24 整树 | AD · 其他 | 未解 |
|---|---:|---:|---:|---:|---:|
| K4 所有可见 | 66 | 58 | 8 | 0 | 0 |
| Z24 主处理所有可见 | 60 | 51 | 5 | 2 | 2 |
| K4 共同范围 | 47 | 42 | 5 | 0 | 0 |
| Z24 主处理共同范围 | 47 | 39 | 4 | 2 | 2 |
| Z24 较早处理，同一批 47 个位点 | 47 | 40 | 5 | 2 | 0 |

47 对里，35 对两边都支持 AB，1 对都支持 AC，另 11 对不一致或有一侧未解。撤回一个支持 AB 的位点后，前两套共同范围的 AB 仍分别占 41/46、38/46。Z24 较早处理也保留 AB 多数，因而主处理中的弱枝收缩不能单独解释这项结果。这里比较的是归档内 `07_treeshrink` 与更早的 `06_gene_trees`，两者的变化还可能包括删叶。**同一组 47 个位点不构成 94 次独立重复。**

这四份记录能检验整树的局部分割，尚不足以判断 Z24 在哪一步产生分歧。尤其是 D 在 Z24 补表 X 列仅占 79 个位点。四者同时可见的子集未必代表全部核位点。另一取样范围内，[Lu 等 2022 图 7](https://doi.org/10.3390/genes13101724)的叶绿体树将 *C. keiskei* 和 *C. majalis* 放在一起，*C. montana* 位于两者外侧。那项研究增加了本例未纳入的同属材料，又更换了遗传载体，不能用本例宣称 A、B 所代表的种必然互为最近亲。

## 2　锦葵目的一条分歧 · `i10-n14108`

| K4 名称与序号 | K4 表行 | Z24 标签／表行 | 两边复用的运行与登记 |
|---|---:|---|---|
| *Muntingia calabura* · 11525 | 12529 | s17023／5109 | [ERR2040459](https://www.ebi.ac.uk/ena/browser/view/ERR2040459) · SAMEA104170503 |
| *Cytinus sanguineus* · 11584 | 5389 | s01306／4950 | [ERR4180156](https://www.ebi.ac.uk/ena/browser/view/ERR4180156) · SAMEA6863551 |

**馆藏字段有一处未解。** K4 [标本清单](https://sftp.kew.org/pub/paftol/releases/4.0/specimen_manifest.txt)第 5389 行与 Z24 第 4950 行都记 K。[ENA 归档元数据](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR4180156&result=read_run&fields=run_accession,sample_accession,scientific_name,sample_title,specimen_voucher&format=tsv)的凭证字段记 NBG，采集键经格式统一后相合。其 `scientific_name` 是泛称 *spermatophyte root*，`sample_title` 明载 *Cytinus sanguineus*。三方未能提供可互核的馆藏条码，馆代码差异可能涉及复份、来源与保管馆的区别或录入差异。目前没有证明错采、错鉴或宿主混入的证据，也无法仅凭标题排除它们。

**共同可见范围很小。** 在 353 棵 K4 位点树中，*Muntingia* 出现 323 次，*Cytinus* 仅 36 次，二者同现 33 次。Z24 主处理分别为 339、129、123 次。取相同位点号后，两边同时看到二者的只剩 30 个。缺席不等于基因丢失。六项 G23 主比较都依赖这批共同位点。G23 分半仍同向，G11 扩大候选重新拟合后未恢复该组，K4 及 Z24 的发表整树也没有这对直接近邻。

**另一篇研究保留了这对近邻，材料仍有复用。** [Colli-Silva 等 2025 图 2 及讨论](https://doi.org/10.1002/tax.13300)的[作者附件 v3](https://doi.org/10.6084/m9.figshare.27220920.v3)中，`AppendixS1_R1_5nov2024.xlsx` 第 14、304 行 M 列指向 ERR4180156 和 OneKP ATFX。后者在 [OneKP 补表 1 第 1091 行 B、E 列](https://pmc-oa-opendata.s3.amazonaws.com/PMC6872490.1/41586_2019_1693_MOESM3_ESM.xlsx)对应 ERS1829521，再查 [ENA 的运行登记](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR2040459&result=read_run&fields=run_accession,secondary_sample_accession,sample_title&format=tsv)即 ERR2040459。附件 S6 的 `ASTRAL_species_tree.tre` 中该枝 `q1=0.528367`。S1 第 14 行的 I、K 列为 304、263 个基因，Z24 第 4950 行 V、X 列为 143、129。前者统计恢复与修剪后保留，后者统计恢复与联合分析占位，不可相减当作基因丢失。此处能确认另一套取样和处理支持这个分组，尚未获得新标本复现。

[Nickrent 2007](https://doi.org/10.2307/25065907)以核小亚基 rDNA 等比较支持两个较宽类群相邻，寄生植物在该研究缺少三项叶绿体观测。[Hernández-Gutiérrez 等 2022，拼接结果及补图 S1](https://doi.org/10.3389/fpls.2022.850521)用另一种 *Bdallophytum americanum* 与 *Muntingia calabura* 得到相邻关系。这些结果使较宽的亲缘假说值得继续检验，均不能直接填补这里缺的 *Cytinus* 观测。

## 3　枇杷这一份究竟是什么 · `i10-n17127`

| K4 名称与序号 | K4 表行 | Z24 标签／表行 | 两边复用的运行与登记 |
|---|---:|---|---|
| *Rhaphiolepis indica* · 7931 | 16292 | s18819／3954 | [ERR7621724](https://www.ebi.ac.uk/ena/browser/view/ERR7621724) · SAMEA11055373 |
| *Eriobotrya japonica* · 7986 | 6962 | s20355／3953 | [SRR4195881](https://www.ebi.ac.uk/ena/browser/view/SRR4195881) · SAMN05730867 |

第一份在 K4、Z24 和 ENA 的条码均为 [K001393263](https://records.data.kew.org/occurrences/search?q=catalogue_number:K001393263)。第二份在 Z24 标成 *Rhaphiolepis bibas*，ENA 与 K4 标成 *Eriobotrya japonica*。运行号完全相同。[Jiang 等 2016 的材料和运行登记两节](https://doi.org/10.3389/fpls.2016.01924)明确将该运行列为 T7，取自三倍体枇杷栽培品种 ‘Danhe’ 处理后第 7 天的花果材料，每个文库混合三个生物学重复。该末端不能解释为一株已核过凭证的野生二倍体，也不能把三个重复拆成三个独立树端。

这两份材料有 307 个共同可见位点，覆盖远高于上一例，但 G11 没有恢复这一对。G23 交替分半后，针对 Z24 原枝 `z24-2d8e35bd87f8c734` 的 292 个可测位点，第一半未形成双面板稳健多数。把异名改成同一拼法不会改变这两项结果。混样、不同遗传材料类型及推断方法都值得复核，未证明倍性或处理导致分歧。

[Liu 等 2020](https://doi.org/10.3389/fpls.2019.01731)在质体与核糖体资料中观察到嵌套，[Dong 等 2022](https://doi.org/10.3389/fgene.2022.831206)扩展取样后在核糖体资料中得到分别成支。两项研究讨论的是更广的类群边界。这对被选中的材料不能决定是否应合并两个属。要区分混样效应和方法效应，需要另有可定位到独立凭证的枇杷材料，并在相同位点与相同邻近取样下比较。

## 4　31 组的覆盖范围与反例

[逐组表](groups.tsv)的末行 `union` 按 K4 末端去重，排除仅作为对手或外侧的材料。31 组包含嵌套分支，各行不可直接求和。所有 231 项主比较都已逐项核对 X 与 Z 的并集，确为该候选在指定政策下可配对的全部成员。能配对不保证每个位点都能看见。

- 1,549 个末端中，607 个有严格登记对应。细分为完全相同运行 562、复合运行中共享一项 27、不同运行但同登记 5、涉及组装号 8、其他标识 5。最后一类含四个 OneKP 代码与一个 ERS 号。另有 942 个末端未严格配对。
- 在 G23 分半和 G11 位点复核都通过的 16 组里，5 组全部成员可严格配对。其中 `i10-n01605`、`i10-n02906`、`i10-n07750`、`i10-n17211` 四组全员同运行。`i10-n35158` 另含一个组装号。全员同运行最适合检验处理差异，不能据此声称取得四次独立采样。
- 607 对里 24 对两表名称不同。942 个未配对末端中，79 个能在 Z24 找到逐字同名的行。例如 `i10-n06671` 内的 *Chionochloa macra*，K4 第 3949 行 [SRR3105314](https://www.ebi.ac.uk/ena/browser/view/SRR3105314) 和 Z24 第 7870 行 [SRR3105318](https://www.ebi.ac.uk/ena/browser/view/SRR3105318)分属 SAMN04418076 与 SAMN04418078。二者保留为不同登记。是否来自不同植株还有待查证。
- 反过来，`i10-n40515` 的两端均不满足运行完全相同。K4 第 11707 行 [ERR16917460](https://www.ebi.ac.uk/ena/browser/view/ERR16917460) 与 [ERR7621656](https://www.ebi.ac.uk/ena/browser/view/ERR7621656)共用 SAMEA11055305、K001393229，Z24 第 7315 行只列后一运行。K4 第 12840 行 [ERR16917496](https://www.ebi.ac.uk/ena/browser/view/ERR16917496) 与 Z24 第 7318 行 [ERR7621706](https://www.ebi.ac.uk/ena/browser/view/ERR7621706)虽不同，却共用 SAMEA11055355、K001393246。这个例子能检验严格登记条件，完全同运行条件下无可用比较。
- 原有 PAFTOL 凭证筛查覆盖其中 883 个 K4 末端。馆代码有 24 个文字差异。材料号或凭证尾号有 14 个文字差异，逐个都表现为同一 MEXU 馆号在 K4 多出 `.0`，ENA 两字段彼此相等。这个规律支持先复核格式，未据此自动订正。其余 666 个末端不在该项既有筛查内。没有据这些字段确认误采、误鉴或样本调换。

## 5　复算与来源

从 TIBO 仓库根目录执行。默认只用 Python 标准库及公开表重算各组覆盖、共同位点和票数。它核对公开摘录的摘要，不能代替上游档案复核。

```sh
python3 -IB study/material/audit.py
```

完整研究环境另可从现有数字位点树、发表树和筛查表复算。程序先由树边两侧的四端分布判定，再独立按四点路径距离复核。此轮三套各 353 项均一致，含未测与未解。用 `--sources` 可再核原表行、附表标识和附件 S6 指定分支。参数为一个或多个存放下列七份文件的目录。程序离线读取并校验文件 SHA-256，不读取序列，不下载附件，也不覆盖结果。

```sh
python3 -IB study/material/audit.py --data data
python3 -IB study/material/audit.py --sources /path/to/metadata
```

- [Kew 4.0 版本说明](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)与 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。`sequence_manifest.txt` 和 `specimen_manifest.txt` 取上文两表，按唯一原名连接同版的两个表，仅用于凭证字段。K4 的骨架约束、材料筛选及多运行合并规则仍会影响输入。
- [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)的 [Zenodo v1](https://doi.org/10.5281/zenodo.10778207)，[Figures_tables_files.zip](https://zenodo.org/records/10778207/files/Figures_tables_files.zip) 内 `Supplementary_Tables.xlsx` 的 `Suppl. Tab. 1`。A、J、P、Q、T、U、V、X、AA 分别为取样标签、名称、凭证、馆、资料类型、来源号、恢复基因、联合占位与异常标记。上文八份记录的 AA 均为短横，该栏不足以排除鉴定问题。
- [OneKP 2019](https://doi.org/10.1038/s41586-019-1693-2)的 `41586_2019_1693_MOESM3_ESM.xlsx`，Dong 等 2019 的 `elife-45199-supp11-v4.xlsx`，以及 Colli-Silva 等 [Figshare v3](https://doi.org/10.6084/m9.figshare.27220920.v3) 中的 `AppendixS1_R1_5nov2024.xlsx` 与 `Appendix_S6/ASTRAL_species_tree.tre`。最后两件只读取归档 50223993 内对应成员，未访问表中序列链接。[附件 v3 的许可](https://api.datacite.org/dois/10.6084/m9.figshare.27220920.v3)为 CC BY 4.0，文章另计。仅引用定位与核对事实，未附第三方图表和树原件。
- 运行与 BioSample 回查使用 [ENA 登记报告](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)，重点登记于 2026-12-27 UTC 在线核对，逐条入口见各例。默认脚本使用既有 G23 映射，不重新查询 ENA。原有凭证字段来自 `data/registrations/registry-eval/vouchers.tsv.gz`，`--data` 复算其在本次名单内的覆盖与差异。
- [逐条表](trace.tsv)按 G23 `scaffold.left` 索引。以 `matching.tsv.gz` 的 `peer=nuclear` 两套政策投影。K4、Z24 两表分别记行号、来源号、学名与凭证有无。`same_name_only` 只记没有严格配对的同名行号。`site`、`material`、`voucher_id` 分别比较馆、材料号、凭证尾号，`outside` 为筛查未覆盖，`missing` 为对应字段不够。`decimal_only` 仅标记上述 MEXU 格式现象。未附采集人和个人联系信息。
- [观测表](visibility.tsv)每行一个原位点号，列出八个指定末端中实际出现的 K4 序号。`loci` 为 K4，`z24-loci` 为 Z24 主处理，`z24-raw` 为较早处理。后两套已由 `matching.tsv.gz` 的 `right` 反查为可比较的 K4 序号。`_split` 只对上述四叶，`star` 为未解，`missing` 为缺叶。K4 与 Z24 资料依 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)节选、重编号、投影和计数。[其他来源与许可](../../NOTICE.md)另列。第三方材料未随项目软件改用 MIT。

本轮未审阅实体标本与原始测序资料。研究为机器辅助核查，仍需独立复审。后续最有区分力的资料是能将 *Cytinus* 的 K 与 NBG 记录连到具体馆藏的条码、不同凭证的枇杷及铃兰同属材料，以及可在同一四份材料上追踪 Z24 整树选择的中间拓扑。
