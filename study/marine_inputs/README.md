# 泽泻目 576 条取样的性状输入

2026-12-27 UTC。基线为 TIBO 资料版 `r20261226.20` 的 `spectrum.g10`、同批材料的扩展登记及 G27 取样修订。这里仅核对输入，未据新树推算任何转变。

**259 条记录有狭义海草标签。** 其中 91 条来自 Chen 等的原取样，114 条复用原取样的运行号，32 条按同名借用，22 条另有种级依据。这些记录包含重复来源。合到扩展登记后，有标签的单位为 137 个，其中 91 个可以连到 Chen 原样本或同一运行。直接对应只说明取样可追溯，原表生活型不能当作该份材料采集地的实测水质。

## 复算

使用 Python 标准库，从仓库根目录执行。无作者原件也能核对公开的[逐条定位](locators.tsv)、[条件编码](conditions.tsv)和[摘要](summary.json)。完整计算需另取 [Chen 等 2022 的补充包](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/msac079_supplementary_data.zip)。程序只读其中 `Supplementary Tables S1-8.xlsx` 第一张表的样本标识、生活型及来源号，亦可直接传入这份 XLSX。按下文的来源许可处理本地输出。

```sh
python3 -IB study/marine_inputs/inputs.py
python3 -IB study/marine_inputs/inputs.py --chen /path/to/msac079_supplementary_data.zip --out /path/to/new-directory
```

[程序](inputs.py)不联网。第一条只核登记与证据对应，不产生任何不完整的状态表。第二条核验工作簿 SHA-256，再验证 576 行完整输入和三套单位编码的摘要。指定 `--out` 时新建目录，输出 `records.tsv` 与 `previous.tsv`、`expanded.tsv`、`g27.tsv`。后面三份的列与旧档 `coding.tsv` 相同。输出按 UTF-8、制表符、LF 和一行表头计算摘要。Python 调用 `load(root, chen)` 返回按 `record` 排列的完整记录，`coding(rows, "g27")` 返回合并后的编码。可另加 `chen_only=True` 仅取 Chen 的 91 条对照。

- `--originals /path/to/originals` 另核 Kew、Z24、OneKP 的原表位置、名称与来源号。目录内放下文的 `kew/sequence_manifest.txt`、`Figures_tables_files.zip` 和改名为 `table.xlsx` 的 OneKP 补表 1。
- `--local` 需同时给出 `--chen`，并在具备原资料版的完整研究档中运行。按历史 TEL 摘要核验三张性状表、四份取样表与旧登记编码，另核 `data/registrations/marine/` 的重登记。两版各八套完整输入和一套 Chen 对照共 28,448 行编码均已逐行一致。这些复用的编码不增加独立证据。程序不打开各情景的最优历史结果表。

## 如何逐条查证

先在 `locators.tsv` 按 `record` 查原记录。以此键连接[公开登记](../registry/inputs/records.tsv.gz)和[公开目录](../../site/data/catalog.json.gz)的 `rows`。后者从 0 起第 0、1、2、3、4、9、10 列分别为记录、来源样本、扩展单位、研究、项目检索名、目录疑点、公开来源号。不能按现行接受名重新配对。

原始范围按[历史成员表](../registry/inputs/clades.tsv.gz)中 `tbg9001cf3c9c7a34b7321b` 的完整成员固定。程序检查三套登记的全体单位都与各自成员计算的编号相符，并排除跨出本组的单位。编号以成员号排序、用零字节连接，取 SHA-256 前 20 位十六进制，加 `tbu` 或 `tbg`。旧登记 388 单位、扩展登记 362 单位。G27 根据[变更表](../voucher2/changes.tsv)的 joint 行定位不属于这 576 条的三份记录，其中两份配成一组。此处 576 条的扩展单位与 G27 单位逐一相同。这里只验证取样划分，不据此假定任何分类树必有对应分支。

`row` 是该记录自己的来源表行号，含表头。`figure` 只给 Chen 条目，按图 2 内群从上往下计。`donor` 另指所用的 Chen 记录，原条目指自己。按该号回查同表即可定位借用值。`source` 仅对另列的种级依据填下文代码。

| 研究 | 原始取样定位与数据许可 |
|---|---|
| Kew 4.0，301 条 | 英国皇家植物园邱园，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。[运行表](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt) B 号、D 名，Kew 样本号由项目给定。多运行的分隔符统一后比较完整字段。[发布说明](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)，CC BY 4.0 |
| Z24，178 条 | [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)，[Zenodo v1](https://doi.org/10.5281/zenodo.10778207)，CC BY 4.0。[压缩包](https://zenodo.org/records/10778207/files/Figures_tables_files.zip) 中 `Figures_tables_files/Supplementary_Tables.xlsx` 补表 1 A 样本、J 名、U 来源号 |
| Chen，91 条 | [Chen、Lu、Morales-Briones 等 2022](https://doi.org/10.1093/molbev/msac079)，S1 B 原名、C 生活型、D 样本码、H 来源号。另与[正文第 5 页图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/PMC9070837.1.pdf#page=5)的着色对照。论文许可 CC BY-NC 4.0，补表按同等限制处理 |
| OneKP，6 条 | [One Thousand Plant Transcriptomes Initiative 2019](https://doi.org/10.1038/s41586-019-1693-2)，[补表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6872490.1/41586_2019_1693_MOESM3_ESM.xlsx) B 样本、C 名、E 来源号，CC BY 4.0。原版没有这项研究的性状矩阵，六条均保留缺测 |

## 取样、标签与筛选

| 研究 | 原条目 | 复用同一运行 | 同名借用 | 另据种级资料 | 无编码 |
|---|---:|---:|---:|---:|---:|
| Chen | 91 | 0 | 0 | 0 | 0 |
| Kew | 0 | 55 | 25 | 16 | 205 |
| Z24 | 0 | 59 | 7 | 6 | 106 |
| OneKP | 0 | 0 | 0 | 0 | 6 |

- `author_sample` 与 `shared_run` 可进入直接对应层，后者要求目标的完整字段等于 S1 H 列中的唯一运行号。`same_name` 要求在 Chen 中只有一个项目检索名逐字相同的候选。其余明确命中的名称按[条件表](conditions.tsv)赋值。该表只列本批实际使用的规则，不能直接外推至新材料。
- `missing` 区分无性状矩阵 `no_matrix` 6 条、开放名称 `open_name` 22 条、同名候选不唯一 `ambiguous_name` 1 条、未命中规则 `no_rule` 288 条。缺测保留空串。个别有海草标签的材料仍缺沉水或四类生活型。无编码的单位不写入单位编码表，须通过原记录表保留其树上位置。
- `issue` 是旧生态表的筛选标记。可同时含 Chen 原条目有疑点的 `chen`、同运行异名的 `name` 和 *Ruppia* 定义分歧的 `definition`。19 条 Chen 标记随引用传递，同运行异名有 12 条，定义分歧有 2 条，去重后共 56 条。Kew、Z24 自己在公开目录中的疑点字段不能代替这里的标记。
- `all` 保留全部已知值，`screened` 排除有标记者，`direct` 仅限直接对应，`direct_screened` 同时要求二者。先按原记录筛选，再按单位合并，不以票数裁决。若二元值冲突，程序停止。若四类生活型冲突，保留记录和各自编码，单位状态留空。本批 16 种字段与筛选组合都未见编码冲突。
- 四类 `author_form` 按 Terrestrial、Emergent、Submersed、Marine 顺序编码 0、1、2、3。Chen 行两种海草标签只在 Marine 时为 1，主要沉水在后两类为 1。其他来源写的 seagrass 或 non-seagrass 不投成四类。这里的沉水 0 也不排除某阶段有沉水叶。

**三处不能自动合并的例子。** `tbm014985` 的检索名 *Alisma plantago-aquatica* 在 Chen 中有两个候选，未转值。`tbm014138` 的 S1 第 42 行与图 2 第 63 端的 *Aponogeton* 种名不一致，按排除法配对仍有疑点，它和两个同运行借用者在排除标记时都不计值。`tbm014191` 和 `tbm014977` 都写作 *Potamogeton octandrus*，运行号分别是 SRR6655610 和 SRR6655609，虽在扩展登记合为一个单位，后者仍只按同名转用。此合并使有狭义标签的单位从 138 降为 137，四类生活型从 119 降为 118。

## 另 16 个名称的条件来源

以下为 TIBO 依原有规则编排的 22 条间接赋值。条件表中的 `marine`、`marine_broad` 和 `submerged` 都是项目判读。生境介绍中列出的某地淡水或内陆水域，只用于旧版判断非海草，不能推出所有同名材料都不能耐盐。空白不补 0。这里没有使用其他扩展试验的物种名录生活型。

| 代码 | 可回查的原始位置与边界 |
|---|---|
| MA | [Ma、Vanneste、Chang 等 2024](https://doi.org/10.1038/s41477-023-01608-5) 图 2 菱形及图注、图 3a 颜色图例。`Thalassia testudinum` 作海草，另两项作漂浮非海草。采用 [CC BY 4.0 作者稿](https://escholarship.org/content/qt9c36v1w9/qt9c36v1w9.pdf) |
| CL | [Guidebook for Seagrass Ecological Restoration in China 附表 1，印刷页 69](https://www.tio.org.cn/OWUP/u/cms/www/202611/10120634e2so.pdf#page=74)。左栏 *Amphibolis* 与两种 *Halophila*，右栏 *Phyllospadix* 和 *Zostera*，均按条件表内具体种名。该表还收录 *Ruppia*，整张名录口径比项目狭义口径宽 |
| RM | [川蔓藻输入审计](../ruppia/README.md)列出狭义、宽义与沉水的三处出处。两个末端共用一个运行，原始鉴定带保留，未建立采集水体或生活史证据 |
| CA | [加拿大渔业与海洋部](https://www.dfo-mpo.gc.ca/species-especes/profiles-profils/european-frog-bit-hydrocharide-grenouillette-eng.html)的 Description、Habitat。内陆静缓水，漂浮 |
| IN | [Herbarium JCB](https://indiaflora-ces.iisc.ac.in/FloraPeninsular/plants.php?name=Nechamandra+alternifolia) 的 Comments / notes。池塘、水库及湖泊，旧表未据此判定是否沉水。[另一个馆藏索引](https://indiaflora-ces.iisc.ac.in/FloraPeninsular/herbsheet.php?cat=7&id=4857)可对读 |
| NSW | [新南威尔士植物志](https://plantnet.rbgsyd.nsw.gov.au/cgi-bin/NSWfl.pl?lvl=sp&name=Ottelia~ovalifolia&page=nswfl)的 Description 与 Distribution and occurrence。淡水，浮叶和沉水叶兼有 |
| OH | [Ohio DNR](https://ohiodnr.gov/discover-and-learn/plants-trees/flowering-plants/thread-like-naiad) 的 Habitat。软水湖。检索索引仍可查到该机构原文片段，本次直接请求返回 404，未核到现行完整页 |
| TX | [Texas A&M](https://txmarspecies.tamug.edu/vegdetails.cfm?scinameID=Vallisneria+americana)的 Habitat 与 Characteristics。淡水及低盐海湾，沉水 |
| VN | [Global Ecology and Conservation 24，e01330](https://doi.org/10.1016/j.gecco.2020.e01330) 题名与摘要。长江洪泛平原湖泊，沉水 |
| ZA | [SANBI](https://redlist.sanbi.org/species.php?species=2051-1) 的 Habitat and ecology 下 Major system。淡水 |

旧版 `data/habitat/` 三表的所有 570 行已与 `tools/habitat_chen.py` 在内存中重取的结果核对。图 2 颜色与 S1 的 91 项生活型一致，不能据此消除物种鉴定疑点。公开脚本使用 S1 内容，不读取图像，也不自动重查机构网页。原版研究档中可另查 16、23、130、133、144 号札记。

## 署名和再使用

原创软件依[仓库 MIT](../../LICENSE)。上列 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 来源按所注明版本提取取样定位、重排并与项目编号连接。[陈等论文首页](https://academic.oup.com/mbe/article-pdf/39/5/msac079/43900133/msac079.pdf#page=1)列明 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)。其 [Figshare 第 9 版](https://doi.org/10.6084/m9.figshare.16967767.v9) 归档的许可不延伸到论文补表。公开材料仅提供项目的对应关系、出处、条件判读与校验摘要，未随附工作簿、作者逐条生活型、图版、原数据库或采集者信息。另行生成的完整性状表和按单位整理的状态含源自补表的内容，请按来源限制用于非商业研究并保留署名。其他馆藏、网站和名录只作事实查证，未转授原站权利。另见[项目署名说明](../../NOTICE.md)。
