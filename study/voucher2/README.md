# 同一个 BioSample 覆盖了两处采样

2026-12-27 UTC · [原表行号](terminals.tsv) · [登记回查](archive.tsv) · [馆藏及材料引用](occurrences.tsv) · [配对增量](matching_delta.tsv) · [复算程序](voucher.py)

**蜡梅属的三条记录中，只有两条复用同一次运行。** 项目原来见到同一 BioSample 下有两个 Kew 候选，按一一对应规则保留三条单例。这次找到了原研究对两批取样的直接区分，足以恢复一对运行级对应。四心木、*Heisteria* 与 *Olax* 及禾本科仍有凭证缺口，各自保留原映射。

本项是看过旧冲突后做的登记复核。它检验 [G20 的配对](../registry/)和 G21 的联合单位。与[材料核查](../material/)和[同运行反向检验](../contrary/)分别保存，不改冻结的候选、名称与树。这里的结论仅及登记与取样范围，分支是否变化需要另算。

## 1　为何能恢复蜡梅属的一对

| 来源 | 数字树末端 | 原表行 | 原标签 | 引用标识 |
|---|---:|---:|---|---|
| Kew 4.0，k4-s04368 | 4368 | 3935 | *Chimonanthus nitens* | [GCA_013350335.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_013350335.1/) |
| Kew 4.0，k4-s04369 | 4369 | 3937 | *Chimonanthus salicifolius* | [SRR11109040](https://www.ebi.ac.uk/ena/browser/view/SRR11109040) |
| Zuntini 等 2024（Z24），s31858 | 9468 | 7132 | *Chimonanthus salicifolius* | [SRR11109040](https://www.ebi.ac.uk/ena/browser/view/SRR11109040) |

三行都通向 [SAMN13895404](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN13895404)。Kew 组装行的原名与 NCBI 登记名称不同。名称不参与以下判定。

1. [Lv 等 2020 的取样说明](https://www.xhhuanglab.cn/uploads/publications/Csali_genome_PJ2020.pdf#page=9)和[原文](https://doi.org/10.1111/tpj.14874)明确区分了浙江莲都来源的一株基因组材料和开化野生群体的转录组材料。论文结果的组织表达小节还说明每种组织涉及三株。无法从一个公共样本号推出这些材料来自同一个体。
2. 论文的数据可用性声明把组装标为 `JAAGOE000000000`，把转录组标为 `SRR11109013` 至 `SRR11109042`。[NCBI 组装登记](https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_013350335.1/dataset_report)在同一项目 PRJNA602413 下给出 `JAAGOE01` 及主记录版本 `JAAGOE000000000.1`，由此定位组装行。
3. [按项目](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA602413&result=read_run&fields=run_accession,sample_accession,study_accession,library_source&format=tsv)及[按样本](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SAMN13895404&result=read_run&fields=run_accession,sample_accession,study_accession,library_source&format=tsv)两次查询得到同一组 42 条运行。全部共用这个 BioSample，12 条基因组、30 条转录组，逐个符合论文列出的区间。[单次运行登记](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR11109040&result=read_run&fields=run_accession,sample_accession,study_accession,library_source,experiment_title,experiment_accession&format=tsv)确认目标属于转录组，关联 SRX7746594，标题指向衰老叶第二份重复。核对结果见[归档范围](scope.tsv)。一条组装不再计为第 43 个运行。
4. Kew 与 Z24 原表分别只出现一次这个运行号。三条记录在原表中都只有单一来源号。只对这三行限定到各自的完整来源号，保留共同样本号作为来源信息。组装行单列，另外两行在一一对应检查中相配。**不把其他 29 条转录组运行并到目标，也不把这次运行等同于一张标本。**

这条规则有可推翻的条件。若有勘误更改论文列出的编号区间、项目另给出同时覆盖两批材料的来源清单、原表单号实际代表合并资料，或有额外等价候选，应先撤回本次局部例外并重做完整性和唯一性检查。不按资料类型普遍拆分 BioSample。仅凭同名、同地点、不同资料类型或哪一条与树更接近均不足以采用本例处理。

### 对全部登记重算

| 条件 | 原扩展登记 | 新对照 |
|---|---:|---:|
| 原研究末端记录 | 30,770 | 30,770 |
| 完整登记集合相同的分区 | 22,006 | 22,005 |
| 允许非空交集的分区 | 21,950 | 21,949 |
| 上述两个分区的共同细分 | 22,006 | 22,005 |
| Kew × Z24 严格配对 | 8,123 | 8,124 |
| 其中完整运行号集合相同且两端唯一 | 7,272 | 7,273 |

[新旧对照](changes.tsv)的三种分区中，原组装单位均保持单例。仅 `tbm019281` 与 `tbm009489` 改归 `tbu34d4d46f76cace77e2b7`，这两条也曾在较早登记条件下配对。其余 30,768 条的单位编号逐条不变。数字树使用的序号是 Kew 4369 和 Z24 **9468**，不能把记录号尾数 9489 当成树末端。除 Kew × Z24 外，其余五组研究间的严格配对数均保持不变。[完整数字](counts.tsv)中的 `pairs` 是恰含两份记录的单位数，跨研究配对另含三份或四份单位内的成对关系。

## 2　*Heisteria* 与 *Olax* 的重复证据

Kew 6299 与 Z24 s16847 都用 [ERR7621626](https://www.ebi.ac.uk/ena/browser/view/ERR7621626)。Kew 6300 与 Z24 s06430 都用 [ERR7618693](https://www.ebi.ac.uk/ena/browser/view/ERR7618693)。两份材料在不同参考科界下出现的两次交叉指向同一对记录。

- *Heisteria parvifolia* 的[样本登记](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11055275)为 GC 馆、采集号 251、2010 年。按同名同号检得的 [K001412642](https://api.gbif.org/v1/occurrence/4849421407/verbatim) 在 1992 年，[Meise 第一份](https://api.gbif.org/v1/occurrence/1840396370/verbatim)与[第二份](https://api.gbif.org/v1/occurrence/1840396440/verbatim)在 1913 年。馆与年份都不同。[GC 251 这一条](https://api.gbif.org/v1/occurrence/4527475404/verbatim)实际是 Z24 s16847 的材料引用。这里仍缺 GC 的独立实物登记与可追踪条码。
- *Olax benthamiana* 的[样本登记](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11052167)指向 K 的 DNA 库和采集号 21378，缺实体条码。[K005708656](https://api.gbif.org/v1/occurrence/5060801221/verbatim) 和 [PERTH 7002742](https://api.gbif.org/v1/occurrence/2853654825/verbatim)同号，均为 2004 年 9 月 28 日，采集文字也相符。K 份值得追查，但数据库未将库中材料唯一连至该张标本。[Z24 引用行](https://api.gbif.org/v1/occurrence/4527469078/verbatim)同样缺条码。
- [Anderson 等 2025 图 1 及第 12 页讨论](https://www.publish.csiro.au/sb/pdf/SB24026#page=12)再度得到这对分组。作者说明与 Z24 共用样本，并提出复核 *Heisteria* 的鉴定。[作者存档 v1.1.0](https://doi.org/10.5281/zenodo.15496487)对应的[样本索引第 79、91 行](https://github.com/bmichanderson/Santalaceae/blob/2264f879c3a79bfd7c284b3f0f5453846bfafc34/files/samples.tab#L79-L91)记为 K24 与 K37，均标 PAFTOL。索引本身没有给运行号。不能据此再算一次独立取样，也不能把作者的疑问写成鉴定已错。
- [Su 等 2015](https://doi.org/10.12705/643.2) 的[图 1A](https://nickrentlab.siu.edu/NickrentPDFs/Su2015Taxon.pdf#page=4)将两者分开。但附录 1 第 [503](https://nickrentlab.siu.edu/NickrentPDFs/Su2015Taxon.pdf#page=13)、[504](https://nickrentlab.siu.edu/NickrentPDFs/Su2015Taxon.pdf#page=14) 页分别列 K 馆采集号 5985（DLN 4166）与 2176（DLN 4168）。那份研究的采集号和遗传证据范围都有变化，不能用来裁决 GC 251 与 K 21378 是否配对错误。

## 3　禾本科的馆藏支持哪套采集号

[Z24 的 s13113](https://api.gbif.org/v1/occurrence/4527476155/verbatim)和 [s13341](https://api.gbif.org/v1/occurrence/4527468110/verbatim)在 GBIF 都带 `MO-3044558`。这两条来自[论文自身的数据集](https://www.gbif.org/dataset/4195e042-b632-47ba-9545-32a5e3033ff7)，记录类型均为材料引用。核到实物时，另一组交叉关系才看得清。

| 运行 | Z24 的物种、馆与采集号 | ENA 的馆、采集号与年份 | 馆方公开记录 |
|---|---|---|---|
| ERR7620769 | s13113，*Sphenopholis obtusata*，US 24420 | [MO 43491，2018](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11054087) | [Tropicos 101049382](https://api.gbif.org/v1/occurrence/2268946318/verbatim)，MO 43491，2018 年 5 月 19 日，*S. obtusata* var. *obtusata* |
| ERR7620881 | s13341，*Triplasis purpurea*，MO 43491 | [US 24420，2012](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11054199) | 史密森尼 [标本](https://api.gbif.org/v1/occurrence/1320388722/verbatim)与[材料样本 AJ5RR36](https://api.gbif.org/v1/occurrence/3028070313/verbatim)，均为 US 24420，2012 年 8 月 17 日，*T. purpurea* |

**两边馆藏都支持 ENA 的名称、采集号、馆和年份组合。** Z24 同次运行的名称与 ENA 相同，馆与采集号却指向对行。[Peterson 等 2014 附录](https://repository.si.edu/server/api/core/bitstreams/43fee36d-d97c-4dbd-9c07-32dc4a9ffb2a/content#page=14)也把 US 24420 列在 *T. purpurea* 下。Kew 3795 复用 ERR7620769，却把 *T. purpurea*、US 24420 与 MO-3044558 写在一起。

这种交叉足以要求在凭证层保留异议。Tropicos 的目录号与 MO 材料号属于不同字段，上述记录没有把实际送检材料逐一连回任一运行。仅靠文字无法知道变化发生在整理、登记、鉴定还是更早。保留现有运行映射，不互换运行、不更改两个属的名称，也不把 Kew 3560 另一运行 SRR16483075 合并进来。

## 4　四心木的两次采集仍不能合并

- Kew 6578 为 [SRR8844649](https://www.ebi.ac.uk/ena/browser/view/SRR8844649)。[Folk 等 2019](https://doi.org/10.1073/pnas.1817999116) 数据声明给出 PRJNA492276。核 [Table S6 第 78 页表头与第 119 页原行](https://pmc-oa-opendata.s3.amazonaws.com/PMC6561174.1/pnas.1817999116.sapp.pdf#page=119)，四心木来自澳大利亚，采集号 898，当时尚无登录号。[MO 的 Tropicos 1319112](https://api.gbif.org/v1/occurrence/1258535337/verbatim)为同姓、同采集号，1997 年 12 月 23 日在澳大利亚，馆方鉴定仅到 *Tetracarpaea* 属。[运行的样本记录](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN11334120)却标南非且缺号。馆藏能支持澳大利亚有此采集，仍连不到该运行。
- Z24 s03957 为 [ERR4180176](https://www.ebi.ac.uk/ena/browser/view/ERR4180176)。[样本记录](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA6863571)列 2008 年、澳大利亚、487、K001275021。[塔斯马尼亚馆 HO548358](https://api.gbif.org/v1/occurrence/2430743499/verbatim)有相同采集号、年份和相符的采集文字，原记录为 *Tetracarpaea tasmannica*。HO 和 K 是不同馆，不能把 HO 份当作 K 份。[K 条码的这次命中](https://api.gbif.org/v1/occurrence/4527468252/verbatim)亦来自 Z24 自己。

因此无法靠同名、澳大利亚地点或一条论文引用取消两份四心木的分歧。最有用的新资料是作者直接连接 898 与项目别名 `rf199` 的登记，或能追到实际取样材料的 K 馆凭证。既有局部四叶结果继续保留。

## 复算、来源与界限

在仓库根目录用 Python 3.10 或更新版运行。默认离线读取公开资料，输出新旧统计。样本查询只显示本次核查的 13 个末端中的命中。

```sh
python3 -IB study/voucher2/voucher.py
python3 -IB study/voucher2/voucher.py --sample SAMN13895404
python3 -IB study/voucher2/voucher.py --online
```

[登记对应表](incidence.tsv.gz)逐行保留项目记录、研究、样本和表内序号，另存完整登记集合与来源号集合。除本例三个关键标识外，其余键按首次出现次序重编号，前缀 `r` 表示运行，`x` 表示其他标识。相同编号只表示原键相同。空集合不能匹配。这里的序号仅用于追查各表行序，数字树末端复核限 Kew 与 Z24。

1. 按研究对展开有任意公共键的关系，两端都只有一个候选才进入配对。再分别保留全部这样的配对、仅保留两端完整集合相同的配对。核每个连通组内两两相配且每个研究最多一条。两种分区取共同细分。单位编号沿用项目算法，对排序后的记录号以空字节连接取 SHA-256 的前 20 位十六进制字符，加 `tbu`。
2. 完整同运行对另在原始来源号上重做两端唯一与集合相同的检查，仅保留全是运行号且属于联合单位中的配对。逐行核对[公开登记表](../registry/inputs/records.tsv.gz)原有的 30,770 条记录及 [G23 两套配对](../g23/inputs/matching.tsv.gz)。逐项比较新旧输出，发现额外变动即报错。公开表的 `previous` 比较仅用于蜡梅属这三条。未重建发表树、G21 联合树或后续位点支持度。
3. `--online` 按[查询地址](urls.tsv)读取 35 项公开元数据，优先用系统 curl，也可用 Python HTTPS。核对 ENA、NCBI、GBIF 原字段、Anderson 等样本表和预存结果。若有现存响应，按地址表的 `item` 文件名放入一目录，以 `--metadata /path/to/responses` 离线复核。程序不写入响应。实时档案可能更新，返回不同要先复阅。原论文的采集范围和凭证判断是人工可查的阅读结果，程序只核验编号范围与字段。
4. [馆藏表](occurrences.tsv)是为这四个问题选择的 15 条记录。以发表的馆、采集号、日期、名称及目录号定位，读取 GBIF 的原提供方字段。可复查[251 号同名命中](https://api.gbif.org/v1/occurrence/search?scientificName=Heisteria%20parvifolia&recordNumber=251)、[21378 号](https://api.gbif.org/v1/occurrence/search?scientificName=Olax%20benthamiana&recordNumber=21378)与[重复材料号](https://api.gbif.org/v1/occurrence/search?catalogNumber=MO-3044558)。`compared_sample` 是供比较的档案，可能刻意选取对行，不能当作对应关系。`cited_run` 才是论文引用的运行。末四列分别比较采集文字中有无相同的至少四个英文字母的完整词、号码、年份、馆。1 为相符，0 为不同，缺任何一边留空。文字仅作弱线索，未发布个人信息。目录号缺失时 `catalog` 可列材料实体号。未进行馆藏穷举或实物重鉴。

完整研究环境可加下列两项。第一项从冻结 G20 完整集合及四研究来源表重建登记对应表，逐条比对 G20 两种分区和 G21 记录归属。第二项核对下列三份原始元数据的 SHA-256、13 个来源行及本次两个关键标识的全表唯一性。

```sh
python3 -IB study/voucher2/voucher.py --data data
python3 -IB study/voucher2/voucher.py --sources /path/to/kew4 /path/to/z24
```

- 英国皇家植物园邱园，Plant and Fungal Trees of Life，[Kew Tree of Life Explorer 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。Kew 行号按 [sequence_manifest.txt](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt) 含表头计算。仅在同版 [specimen_manifest.txt](https://sftp.kew.org/pub/paftol/releases/4.0/specimen_manifest.txt) 中唯一原名定位凭证栏，不用名称连不同研究。
- [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0) 的 [Zenodo v1](https://doi.org/10.5281/zenodo.10778207)，[Figures_tables_files.zip](https://zenodo.org/records/10778207/files/Figures_tables_files.zip) 内 `Figures_tables_files/Supplementary_Tables.xlsx` 的 `Suppl. Tab. 1`，核 A、J、P、Q、T、U 栏的相关字段。两研究元数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 节选、重编号并比较。
- 馆藏原提供方为密苏里植物园 Tropicos、塔斯马尼亚馆及西澳馆的澳大利亚虚拟标本馆数据、邱园、Meise 植物园和史密森尼国家自然史博物馆。各行保留提供方数据集号和可查 GBIF 号。PERTH 与两条史密森尼记录标 [CC0](https://creativecommons.org/publicdomain/zero/1.0/)，其余所用馆藏及材料引用标 CC BY 4.0。其他四研究登记来源及数据库条件见[许可与署名](../../NOTICE.md)。MIT 适用于本项目原创软件及软件文档。未附原始论文、标本影像、整张第三方表或序列。
