# 泽泻目 Maundia 的两份取样

2026-12-27 UTC 核查。以下只处理已发表的材料登记、图表对应和树的无序末端名单。未读取序列、重新估树或判读新树的支持方向。

**现有三条核研究记录都用同一运行。Kew 3.0 还有一份带馆藏号的材料，两份同时出现在 66 棵逐基因树中。** 这给出了固定在同一版内比较取样的机会。66 是候选位点数的上限，须另查各项对照的其他末端是否齐全、四叶能否分辨。

## 从当前登记追至原表

[材料清单](materials.tsv)按标识类型区分运行号、论文代码和质体登记。学名 *Maundia triglochinoides* 只用于检索。三份原始表中明确相同的号是 [SRR18139173](https://www.ebi.ac.uk/ena/browser/view/SRR18139173)，对应 [SAMN26138334](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN26138334)、SRS12104959、PRJNA809041。样本别名为 `maunchen`。登记的 `specimen_voucher` 明列 `no voucher`，`collection_date` 为 2016-04。

| 记录 | 定位与依据 |
|---|---|
| `tbm014176` · `c22-maunchen` | [Chen、Lu、Morales-Briones 等 2022](https://doi.org/10.1093/molbev/msac079) [补表包](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/msac079_supplementary_data.zip) S1 第 66 行。B 名称，C 生活型，D 别名，E 无凭证，H 为带美元符号的运行号。第 108 行注将该符号定义为本研究生成。[正文图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/PMC9070837.1.pdf#page=5) 为 ASTRAL 汇总树，原库第 57 叶。图 1 及图 2 对应不同推断方法。 |
| `tbm009128` · `s31015` | [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0) [Zenodo v1](https://doi.org/10.5281/zenodo.10778207) 补表 1 第 8777 行 A、J、U，表中 P、Q 未给凭证。原库第 9238 叶。 |
| `tbm014955` · `k4-s00043` | [Kew 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/) 的 `sequence_manifest.txt` 记录第 11708 行 `Sequence_ID`，总树完整标签末段一致。原库第 43 叶。 |

资料版 `r20261226.20`、[初始与扩展登记](../registry/README.md)、[修订范围](../voucher2/README.md)和 G28 的三条记录都归入 `tbuc596ab43cf23829a536d`。G27 两层的锚点均是 `tbm014955`。G28 两层各列同一个单位，单位成员恰为上述三条。[生活型定位](../marine_inputs/locators.tsv)中另两条也复用 Chen 第 66 行。不能将这三条累计成三份生物取样或三次生活型观测。[G29](../g29/README.md) 既有的 G27 工作层原多叉遮盖试验在遮去这项后代价仍为 4，新增同分的 (2,2)。那是性状输入的敏感性，不能推得鉴定或采集错误，更没有提供该样本的实测盐度。

## 带馆藏号的另一份

[PRJEB38536](https://www.ncbi.nlm.nih.gov/bioproject/PRJEB38536) 的 [ERR4180185](https://www.ebi.ac.uk/ena/browser/view/ERR4180185) 指向 [SAMEA6863580](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA6863580)、ERS4591157、`PAFTOL_Sample_002748`。其 `bio_material` 和 `isolation_source` 均可精确定位 K 馆 `K001275069`，采集号 20053。Kew 的样本表也有这个馆藏号。核查时 ENA 的物种号 871927 精确查询仅返回上述两个运行。这个范围不涵盖其他分类号、未公开样本或其他类型的档案。

- [K 馆 GBIF 原记录](https://api.gbif.org/v1/occurrence/1830963345/verbatim)的 `catalogNumber`、`institutionCode`、`recordNumber` 相符，无 `eventDate`。ENA 的 `collection_date` 为 2003。
- [BRI AQ0174094](https://api.gbif.org/v1/occurrence/2418518248/verbatim) 的日期为 1956-11-16，[CANB 264769.1](https://api.gbif.org/v1/occurrence/2828504413/verbatim) 无日期。三个馆的登记名、采集号及去除标点空格后的采集者字段相符，馆藏号不同。尚未由原标签或交换记录确认是否为同一次采集的复份。保留日期疑点，不向 K 馆回填日期，也不把馆藏号转给 Chen。
- 两个运行分别有独立的登记链。现有凭证足以区分两份研究取样，未证实生物个体之间的亲缘、取样代表性或鉴定准确度。

## 哪版发布了哪份材料

[Kew 发布史](https://treeoflife.kew.org/release-history)及[逐版行号](kew.tsv)按版本号排列。2.1 的发布日期晚于 3.0。表格以表头为第 1 行，按 TSV 逻辑记录计数。0.1 的凭证表叫 `species_manifest.txt`，其后叫 `specimen_manifest.txt`。运行表与凭证表有时行序不同，按 ENA 的馆藏号定位相应标本。3.0 同名两行中的无馆藏号项只可按排除法定位到占位符。

- [0.1](https://sftp.kew.org/pub/paftol/releases/0.1/) 有 ERR4180185 的清单，本次目录未见总树，覆盖留空。[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035) 说明其 1.0 物种树也见[补图 S2](https://doi.org/10.5061/dryad.ns1rn8ps7)。本次直接核了 Kew [1.0 总树](https://sftp.kew.org/pub/paftol/deprecated_releases/1.0/tree/species/treeoflife.1.0.tree) 的末端，未取到 Dryad 原附件做逐字节对照。1.0、1.1、2.0、2.1 的此名末端都仅有 ERR4180185，其中 1.1 目录树文件名仍写 1.0。
- [3.0 总树](https://sftp.kew.org/pub/paftol/releases/3.0/tree/species/treeoflife.3.0.tree) 明列两份，运行表第 6175 行为 SRR18139173、第 6176 行为 ERR4180185。4.0 仅余前者。[4.0 删除清单](https://sftp.kew.org/pub/paftol/releases/4.0/deleted_sequences.txt)第 2139 行明确写明 ERR4180185 首用 0.1、删除于 4.0，`Deletion_reason` 为 `Other`。没有可据以指认的删除原因。
- [3.0 清单](https://sftp.kew.org/pub/paftol/releases/3.0/gene_manifest.txt) 的 353 个 `Gene_ID` 均有 `In_tree=Y`，与[文件目录](https://sftp.kew.org/pub/paftol/releases/3.0/tree/gene/)及 [4.0 清单](https://sftp.kew.org/pub/paftol/releases/4.0/gene_manifest.txt) 的编号集合相同。相同编号不保证数据、取样或处理相同。两版复用运行和位点，不能视为独立遗传重复。
- [逐位点表](loci.tsv)汇总 2,912,295 个末端，每树 1,253 至 10,583 个。3.0 总树 10,709 个标签唯一，各树内无重名，全部完整标签均在总树中。两份都在 66 棵，仅 ERR4180185 在 2 棵（6660、7583），仅 SRR18139173 在 266 棵，两份均缺 19 棵。缺席不说明遗传缺失。`alismatales` 仅数标签前缀，未按目名增补材料。
- 独立检查 3.0 总树到运行表，须按下划线加完整 `Sequence_ID` 后缀匹配，先清理字段两端空白。10,708 个末端唯一命中。唯一例外为 *Cremnothamnus thomsonii* 的末段重复拼接八次 `80047`，表中只有一个 `80047`，保留为未匹配。逐基因树到总树直接用完整标签，不受此差异影响。

## 两份质体标识仍未打通

[Li 等 2021](https://doi.org/10.1186/s12915-021-01166-2) 的[表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC8555322.1/12915_2021_1166_MOESM1_ESM.xlsx) 第 4591 行 E、G、H、I 给出学名、代码 `FC216_3`、来源 PPA I、凭证栏 `Yi14538`。资料版补图 S4 的对应项为 `p21-s0215`。未核到可与馆藏条码唯一连接的登记。

[Li、Lehtonen 和 Chen 2023](https://doi.org/10.1186/s12870-023-04125-x) 的[表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9985265.1/12870_2023_4125_MOESM1_ESM.docx) 第 30 个数据行对应[图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9985265.1/PMC9985265.1.pdf#page=4)第 32 叶 `li23-s32`，登记号 `N_001484967`，凭证栏为横线。论文列 CNGB 项目 `CNP0003742`，项目内样本元数据未独立核实。它与 Chen 的州级来源信息相符，尚无共用运行号、样本号或凭证号的证明。两份质体登记与上述核研究材料之间维持未知。

## 复核

Python 3 标准库，从仓库根目录运行。程序不联网。第一条检查公开目录、登记、材料定位、G27–G29 对应项和已存计数。第二条重算 353 棵树的逐行表。第三条另核作者原表及归档文件。具备旧资料版的工作区可再加 `--local` 复核历史摘录。

```sh
python3 -IB study/maundia/check.py
python3 -IB study/maundia/loci.py /path/to/3.0
python3 -IB study/maundia/check.py --papers /path/to/papers --archive /path/to/archive --kew3 /path/to/3.0
```

[来源表](sources.tsv)列出 URL、文件名、SHA-256 与需单独取出的压缩包成员。按 `set` 和 `path` 放置文件。另按 [3.0 原目录](https://sftp.kew.org/pub/paftol/releases/3.0/) 保留 `gene_manifest.txt`、`tree/species/treeoflife.3.0.tree` 和 `tree/gene/<Gene_ID>.tree`。逐位点表中的两列摘要分别对应原文件字节与完整标签按 Unicode 码点排序、每行含 LF 的 UTF-8 文本。仅处理这里无引号、无注释的 Newick 标签，不解析内部边。动态网页、ENA 及 GBIF 回应可能更新，若摘要不同须复核版本。仅在副本中用 `--rebuild` 重写所选表。表中原文行号和图号由来源记录给定，未重新判读图上位置。

Kew 的[数据使用要求](https://treeoflife.kew.org/data-access)和[3.0 发布说明](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)列 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，引用 Baker 等及各版号。GBIF 三条馆藏记录、Zenodo v1 和两篇 Li 论文按 CC BY 4.0 注明来源，第三方另有声明者从其声明。Chen 论文及补表按 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 对待，仅列事实与定位。[ENA 公开登记使用原则](https://www.ebi.ac.uk/training/online/courses/ena-quick-tour/get-help-and-support-on-ena/)另见原站。这里仅提供原创程序、核验数值和来源指引。上游文件不随附，项目许可不改变上游条件。
