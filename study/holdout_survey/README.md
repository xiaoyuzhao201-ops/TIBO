# 31 个异议组还能用哪些已发表树复查

2026-12-27 UTC · [全部比较](scope.tsv) · [覆盖结果](coverage.tsv) · [固定四叶示例](fixed.tsv) · [样本定位和反例](examples.tsv) · [来源及摘要](files.tsv) · [复核脚本](survey.py)

**无患子科的两个候选可以在另一套已发表逐基因树上重做材料子集比较。** 对四个候选与对手的组合，能用同一批 25 行。两篇研究复用了相同运行，不能由此宣称获得独立取样或新的独立位点。另有三个候选只能暂按样本编号推定对应，两个候选在项目已经接触的资料中能找到部分比较。本次未找到能直接核定取样且来自独立遗传数据的新增四区证据。

从 G27 严格层旧异议名单出发，逐一恢复 31 组、121 个候选与对手的组合、229 个比较情境。同单位 121 项、相同运行 94 项、Kew 全材料 14 项。主查 G28 工作和严格层都唯一且成员相同的 8 组，以及与 Kew 原树交叉的 5 组。其余 18 组以相同规则扫描本批资料。本文是定向可行性调查，未穷尽世界文献。

只提取外部树末端标识的无序集合，不读取分组方向、枝长或支持大小。X 是两者共同侧，Z 为候选独有侧，Y 为对手独有侧。DA、DB 沿用 G27 两树分别指定的近邻外侧。共同 D 仅取二者交集。外部树同一行中 X、Z、Y 和指定 D 都至少有一个对应，才记作一次覆盖。缺失、分支未解和反向是三件不同的事。本次只能判别其中的取样缺失。

## 可用的资料复查

[Buerki 等 2021](https://doi.org/10.1002/ajb2.1693)及[更正的资料声明](https://doi.org/10.1002/ajb2.16049)对应 [Zenodo 6616570](https://doi.org/10.5281/zenodo.6616570)。其中 [2_Sapindaceae_gene_trees.nwk](https://zenodo.org/records/6616570/files/2_Sapindaceae_gene_trees.nwk) 为 343 行，另有两份汇总树，合计出现 137 种末端标签。用[正式附件 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC8361682.1/AJB2-108-1234-s002.xlsx)的 A、B 栏原样加下划线，只与**该研究自身**唯一的树标签相连。D 栏给出 ERX，核 ENA 登记中的运行号，再对 Kew 清单完整单一运行，得 114 份可定位材料。早期 [GitHub 附表](https://github.com/svenbuerki/Angio353_Sapindaceae/blob/0241f274e2764d10531bd5fd27a43d218c8d83f6/Tables/Appendix_S1_SapindaceaeFamily_gene_recovery_stats_final.xlsx) 缺失关键 D 栏值，不能代替刊本。下表采用同单位比较，分子为上述 114 份与该侧交集，分母保留原规模。

| 候选 | Z24 对手标识前缀 | X | Z | Y | DA | DB | 共同 D | 共同四区逐基因树行数 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| i10-n12952 | 22923683 | 32/38 | 1/1 | 9/9 | 28/30 | 1/1 | 1/1 | 25 |
| i10-n12972 | 22923683 | 25/31 | 1/1 | 16/16 | 28/30 | 1/1 | 1/1 | 25 |
| i10-n12972 | 6e8fa510 | 25/31 | 1/1 | 2/2 | 5/5 | 5/5 | 5/5 | 25 |
| i10-n12972 | bf1ad700 | 25/31 | 1/1 | 7/7 | 9/9 | 9/9 | 9/9 | 25 |

四行的 Z 都只有 Kew 10990，*Lepiderema sericolignis*。附表第 70 行的 [ERX4841070](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERX4841070&result=read_run&fields=run_accession,experiment_accession,sample_accession,scientific_name&format=tsv) 对应 ERR5034722 和 [SAMEA7755705](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7755705)，材料号 L0784796，采集号 7045。该行 J 栏有 171 个基因，树文件仅有 25 行包含该末端。四个[固定四叶例](fixed.tsv)各自的可用行恰为这 25 行，不能将四次 25 相加当作位点数。未核到外部逐行编号到项目位点的可靠对照，不按文件顺序对位点配票。

例如第一行可以用 10952、10990、10942、11045，附表行号依次为 39、70、98、126。共同 D 只有 11045，*Tristiropsis* sp.。[SAMEA7802009](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7802009) 的登记名称仅为 spermatophyte root，采集号 367，仍能按运行 ERR5084253 核对应。名称的不确定性保留。

### 不能凭名称加入的材料

两个目标的 X 同缺六份。以下两份提供直接反例。

- 10992 *Lepiderema punctulata*。研究附表第 69 行 ERX4839839 对应 [ERR5033492、L0784535、4264](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7754472)，Kew 使用 [ERR5033493、L0784798、29953](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7754473)。
- 10991 *Dictyoneura obtusa*。第 35 行 ERX4839838 对应 [ERR5033491、L0312883、1233](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7754471)，Kew 为 [ERR5034030](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7755011)，[凭证栏](https://sftp.kew.org/pub/paftol/releases/4.0/specimen_manifest.txt) 号码 315。

10987–10989 的对应运行可在附表第 71–73 行找到，但原表名称与树文件末端字串不一致。10983 的运行未据此表定位。都留在本次匹配范围外。若能补齐作者标签转换记录、复用说明或更正编号，应该重做定位。上表不是整个目标所有成员的复验。

## 编号支持对应，仍需核实合并

[Maurin 等 2021](https://doi.org/10.1002/ajb2.1699) 的桃金娘目资料，[首份归档](https://doi.org/10.5281/zenodo.4268317)与[后续归档](https://doi.org/10.5281/zenodo.6382185)所列 `3_Tree_files.tar.gz` 摘要相同，均为 MD5 `2144bb72d35cfdb13074d343d4e4eb91`。实际核的是[首份 395,231 字节树包](https://zenodo.org/records/4268317/files/3_Tree_files.tar.gz)，八份汇总树各 492 个末端。未按八批独立取样计算。

暂时只接受三项编码吻合。例如树标签 `06244_L001`、ENA 别名 `PAFTOL_006244` 和 Z24 的 `s06244` 共享 06244，后两者和 Kew 6991 又同指 ERR5033918。按这套条件能定位 285 个 Kew 末端，下列每例的四个编号均在八份名单出现。

| 候选 | 对手 | X、Z、Y、共同 D 的 Kew 末端 |
|---|---|---|
| i10-n21038 | z24-91be5b0c84ee65e3 | 6990、6991、7020、6992 |
| i10-n21211 | z24-1342948a543ca6f1 | 7091、7089、7095、6951 |
| i10-n21510 | k4-n14569 | 7283、7227、7284、7286 |

[论文的附件 S1 说明](https://bsapubs.onlinelibrary.wiley.com/doi/10.1002/ajb2.1699#support-information-section)指出灰色行有多次记录合并。本次未能取得[该表原件](https://bsapubs.onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fajb2.1699&file=ajb21699-sup-0001-AppendixS1.xlsx)检查合并范围，编号规则也未经该表逐行证实。因此先保留为查证方向，不能声称这三组已精确复查。

## 旧资料及未通过的来源

- **已接触的锦葵目树**。[Colli-Silva 等 2025](https://doi.org/10.1002/tax.13300) 的 [Figshare v3](https://doi.org/10.6084/m9.figshare.27220920.v3) 已见于项目的材料核查。以附件 S1 第 M 栏所列标识对应 S6 的 ASTRAL 末端。只核表中标识，不打开表内数据链接。i10-n14108 对两个 Kew 对手可共用第 304、14、320、331 行。第 304 行 ATFX 沿用项目此前经 [OneKP 附表 1 第 1091 行](https://pmc-oa-opendata.s3.amazonaws.com/PMC6872490.1/41586_2019_1693_MOESM3_ESM.xlsx)和 [ENA](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR2040459&result=read_run&fields=run_accession,secondary_sample_accession&format=tsv) 核到的 ERR2040459。i10-n14780 对 k4-n23728 可取第 58、57、155、276 行。对 k4-n23727 缺唯一近邻 D 的对应。不能将旧资料整体标成首次留出。
- **山龙眼科的三个唯一组**。i10-n09361、09383、09385 都有一个侧面只含 5159，*Gevuina avellana*，[SRR2787826](https://www.ebi.ac.uk/ena/browser/view/SRR2787826) 所在[登记项目](https://www.ncbi.nlm.nih.gov/bioproject/299715)仅标转录组或表达资料。查到 [Macadamieae 研究](https://pubmed.ncbi.nlm.nih.gov/21632410/)及 [Hakeinae 数据](https://doi.org/10.5061/dryad.6t1g1jx6b)，未核到同一材料和其余三侧的直接证据。未取大型原包。
- **伞形科的唯一组**。i10-n26911 对 z24-dbe1483e0cc91050 的唯一 Z 为 13943，*Sanicula epipactis*，ERR5034512。DA 有 1 份、DB 有 198 份，交集本来就为空。[Clarkson 等](https://doi.org/10.1002/ajb2.1701)的[更正归档](https://doi.org/10.5281/zenodo.6631246)列出混合压缩包，[预览](https://zenodo.org/records/6631246/preview/Apiaceae.zip)因文件数过多未给出内部名单。未下载混合包。无法声称无覆盖。
- **另两项 Kew 异议**。i10-n12370 需要 *Stackhousia minima* 的 ERR7619745 与 *S. spathulata* 的 ERR3487348 同时在场。未核到四大来源外还有能对应双方及近邻的材料表。i10-n29304 需要 *Corymbium cymosum* 的 SRR6072274。[种子项目](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA407681)本身不能提供四侧对照。[菊科归档](https://doi.org/10.5281/zenodo.16111839)所查汇总树只见 *Corymbium* sp.、*C. villosum* 相关标签，未把未定种补成所需材料。
- **其余组的部分命中**。[GPWG III](https://doi.org/10.1111/nph.20263) 的 [Zenodo 样本表和三份汇总树](https://doi.org/10.5281/zenodo.13778480) 以单一运行号定位到 530 个 Kew 末端。i10-n06671 可对上 6 个 X、69 个共同 D，未对上 Z 和 Y。i10-n07750 所需 *Capillipedium parviflorum* 和 *Microstegium fasciculatum* 在该表第 278、993 行分别缺运行号、只给另一项目号。[龙胆目资料](https://doi.org/10.5281/zenodo.6555898)的小型树文件可按 PAFTOL 别名定位 i10-n39210 的 X，未对上 Z。[非洲野牡丹族](https://doi.org/10.5281/zenodo.14857876)的改名索引中可定位 21 个 Kew 运行，但不覆盖本次目标。其余无记录项仅说明这批来源中未获所需直接证据，未作逐组穷尽检索。

## 复核和许可

在项目根目录运行，Python 3.10 及以上。第一条只需公开的数值材料，第二条重建外部树末端与 Kew 的交集。第二条使用[文件表](files.tsv)所列外置文件名，最后两件是项目已核过的 Figshare 附件，可用 `--prior` 另给目录。

```sh
python3 study/holdout_survey/survey.py
python3 study/holdout_survey/survey.py --sources /path/to/files --prior /path/to/previous
```

1. [取样交集](presence.tsv.gz)只记 Kew 数字末端，保留各来源中逐条记录的索引和原标签数量。索引按树文件非空行或归档文件名排序，`african_index` 是材料索引，`aster_labels` 只有名称、未纳入任何对应。核验程序只对本表固定版本的文件格式适用。各 ENA 运行表按整行排序、LF 结尾后校验，其余文件按原字节校验。只核所查登记范围内的一一对应。不会把组合号拆成等价运行。
2. [覆盖结果](coverage.tsv)只列 X 或 Z 至少命中一个成员的情境。各侧列为整个来源的并集大小，`co_da`、`co_db`、`co_common` 才逐行核四侧同在。各侧最小编号示例不保证共同出现，另见按行核定的[固定示例](fixed.tsv)。示例由取样范围事后选取，不预设后续检验的成员。
3. 英国皇家植物园邱园 PAFTOL，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)，[Kew Tree of Life 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)。[Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)及 [Zenodo v1](https://doi.org/10.5281/zenodo.10778207)。这些研究和本次用于取样交集的 Zenodo 归档、[Figshare v3 登记](https://api.datacite.org/dois/10.6084/m9.figshare.27220920.v3)均标 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。保留出处，提取末端集合并重编号。[EMBL-EBI 登记使用条件](https://www.ebi.ac.uk/about/terms-of-use/)另计。Buerki 等的[论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8361682/)标 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)，其正式附表仅供原件核对，不随附或改发。无患子科树的 Zenodo 许可另列。项目原创脚本与文档按 MIT，未附第三方树文件、整表、个人信息、影像或序列。
