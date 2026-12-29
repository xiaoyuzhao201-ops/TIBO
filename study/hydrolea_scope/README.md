# i10-n36051 的两份 Hydrolea 在哪些比较里可见

2026-12-27 UTC。这里复查 [G33 的既定分区](../g33/inputs/)和 [G36 的四版取样](../g36/README.md)，只取已发表数值树的无序叶集。没有计算方向或修改登记。

**在仅用 16882 作 Y 的对照中，2.1、3.0、4.0 同位点同材料交集可测的 181 个位点，Z 全部只有 18512。** 18513 到 3.0 才出现。只比较 3.0 与 4.0 时可测 289 个，其中 66 个只有 18512，108 个只有 18513，115 个兼有两者。1.1 虽有同名的 *Vahlia capensis*，没有 16882 的运行，故此题缺区。这些覆盖差异不能说明分组差异的原因。

## 六份材料

[按运行号核对](bridge.tsv)的 Kew 与 Z24 记录每一对都共用同一运行，也在[既有扩展登记](../registry/inputs/records.tsv.gz)中共用一个单位。六对之间运行及 BioSample 各不相同。Kew 多个版本和 Z24 在这里不能充作重新取样。

| G10 原号与 Kew 标签 | 运行 | ENA 凭证中的编号 | Z24 表 1 行 | 四版各自可见位点数，依次为 1.1、2.1、3.0、4.0 |
| --- | --- | --- | ---: | --- |
| 18509 *Montinia caryophyllacea* | SRR12034803 | L97 | 2647 | — / 343 / 345 / 334 |
| 18510 *Grevea eggelingii* | ERR4180037 | 3643 | 2646 | 293 / 297 / 295 / 223 |
| 18511 *Sphenoclea zeylanica* | SRR12034780 | L64 | 2775 | — / 305 / 305 / 267 |
| 18512 *Hydrolea* sp. | ERR4180195 | AP5 | 2644 | 327 / 335 / 331 / 189 |
| 18513 *Hydrolea spinosa* | SRR11947067 | L115 | 2645 | — / — / 266 / 243 |
| 16882 *Vahlia capensis* | SRR11994212 | HM2786 | 2776 | — / 345 / 347 / 353 |

破折号表示该运行未见于该版清单和总树。[运行清单](run_index.tsv)与[凭证清单](specimen_index.tsv)各自从表头后的第一条计 1，Excel 用原行号。Kew 的六份记录在 4.0 均未给出标本条码。凭证中的编号不能单独定位同一张标本。[ENA 样本表](ena.tsv)和[逐版总树与位点可见性](exposure.tsv)另列三条同名运行以便反查。

- [NCBI 的 AP5 记录](https://ncbi.nlm.nih.gov/sra/ERX4143619%5Baccn%5D)中 Sample 写 *Hydrolea* sp. 和 AP5，Organism 写 `spermatophyte root`。[ENA 同一样本](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA6863590)亦用后者，编号 2738895。保留字段差别，不能据此定种或判定取错材料。
- [两张清单的同行名称](ordering.tsv)在 1.1 仅 820/3,109 一致。2.1、3.0 虽全部一致，同名行仍会交换。2.1 的 K 5885 与 SRR11994212 都在第 9466 行，3.0 的 K 5885 却与 SRR7451105 同在第 10329 行。[前一运行](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN15161047)的凭证含 HM2786，[后一运行](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN09510430)才含 5885。*Sphenoclea* 的 K 6864 也有类似换位，无法仅凭行序分配。
- *Grevea* 的 ERR4180037 和 ERR5010320 在 1.1 同见于 163 个位点，在 2.1 同见于 169 个。[SAMEA6863433](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA6863433) 与 [SAMEA7732189](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7732189)的凭证全文、采集号 3643 和年份 1991 一致。两条运行分列。GBIF 的 [Tropicos 3044912](https://www.gbif.org/occurrence/1260421046)也标 K 和 3643，年份却是 1983。[另一条](https://www.gbif.org/occurrence/4527471981)是 s05443 的文献引证。未确定对应馆藏。[八次限定检索](catalog.tsv)只覆盖所列名称及记录号，零命中不表示无标本。

## 402 份叶如何缩小

在 [G10 骨架](../g27/g23/inputs/scaffold.tsv.gz)上取 `i10-n36061` 原有 402 份，按 [3.0 与 4.0 的共同运行](../kew3_pair/README.md)投影余 138 份。另 205 份没有 3.0 对应运行，59 份为非运行标识，其中 2 份跨版同码。[逐份见证](members.tsv)中的科名沿用 Kew 4.0 的来源标签，只在选定编号后统计。

| 范围 | 茄科标签 | 旋花科标签 | 叶次 | 每个位点可见份数中位数 |
| --- | ---: | ---: | ---: | ---: |
| 4.0 全 402 份 | 269 | 133 | 116,148 | 326 |
| 4.0 限 138 对 | 93 | 45 | 30,346 | 82 |
| 3.0 限 138 对 | 93 | 45 | 32,333 | 92 |
| 34 同位点交集 | 93 | 45 | 26,692 | 71 |
| 134 同位点交集 | 27 | 0 | 2,722 | 5 |
| 234 同位点交集 | 77 | 35 | 18,303 | 48 |

[分组统计](tags.tsv)与[范围统计](scope.tsv)用至少出现一次的不同叶数。叶次按材料与位点的组合计。中位数取全部 353 个编号的可见份数，缺文件记可见数零并在[逐位点表](loci.tsv)单列。单个版号指在 G33 登记内取当版可见叶，多版号逐位点取交集。原始 4.0 全范围另标 `full4`。

[六个对照](contexts.tsv)中 X 为这 138 份加 18509、18510、18511，Z 为两份 *Hydrolea*。三个对手的 D 各列 `base`，每题 DA、DB、C 恰好相等，合列 `common`。Y 仅含 16882 的是 `r3-n05513`。另两题的 D 在 1.1 各有 322 个位点四区齐备，134 各有 178 个。其中分别有 2 个和 8 个位点的 X 只剩 18510。表内 `complete` 为四区齐备数，`L` 列和 `without402` 限这些位点，`quartet_count` 仅累加四区可选份数的乘积。

## 复核

在仓库根目录使用 Python 3.10 或更新版，无额外依赖。第一条只需仓库的公开目录和 G27 骨架等资料。带有原资料版的研究档可加 `--local`，交叉核对两个本地摘录。材料相连仅依据登记，名称只用于检索和回查来源。第二条复查 [40 份来源索引](sources.tsv)所列的本地原件及登记摘录。请使用默认解释器模式以保留程序中的断言。两条默认比较现有表，可加 `--out` 指向空目录另写所生成的表。

```sh
python3 -B study/hydrolea_scope/check.py
python3 -B study/hydrolea_scope/archive.py --raw "$ARCHIVE"
```

按索引的 `file` 保存原件。带井号的两个链接指包内单个文件，SHA-256 针对该文件。4.0 用 [G24 数值树包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)的 `data/loci/topologies.tsv.gz`。[位图](full402.tsv)最低位为 18514，依原号递增。实时服务返回内容可能更新，`--live` 可显示 ENA、GBIF 或 PMC 响应摘要变化并继续核验字段。1.1、2.1 另三条同名运行的叶次取自 [G36 未入配对明细](../g36/presence/refused.tsv.gz)，3.0 从[完整数值树](../kew3/README.md)的标签取出。程序不读序列。

[Z24 表 1](https://doi.org/10.5281/zenodo.10778207)用 A、J、P、Q、U 列。[Chen 表 S1](https://doi.org/10.1093/molbev/msac079)用 B、E、H 列的 101 条，[OneKP 补表](https://doi.org/10.1038/s41586-019-1693-2)用 B、C、E 列的 1,178 条。[九个运行的检索](search.tsv)分开查运行、次级样本号、属名索引和凭证全文。后两表没有直接命中，OneKP 此表没有可比凭证列。另在 402 份中，[139 份](links.tsv)与 Z24 唯一单运行相同，其中 131 份进入 138 对。402 份中另有 6 份仅可接 OneKP 项目代码，未纳入共同运行。

[Kew](https://treeoflife.kew.org/data-access) 四版清单与树归英国皇家植物园邱园董事会，见 [Baker 等](https://doi.org/10.1093/sysbio/syab035)。Kew、[Zuntini 等](https://doi.org/10.1038/s41586-024-07324-0)归档和两条 GBIF 记录均按 CC BY 4.0 标注。[ENA](https://www.ebi.ac.uk/training/online/courses/ena-quick-tour/get-help-and-support-on-ena/)为公开登记。[PMC 记录](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/PMC9070837.1.json)标 Chen 文为 CC BY-NC，[OneKP](https://pmc-oa-opendata.s3.amazonaws.com/PMC6872490.1/PMC6872490.1.json)为 CC BY。本目录只给出核验事实、来源定位和自写程序，不附原表、采集人信息或图像。上游许可各自保留。
