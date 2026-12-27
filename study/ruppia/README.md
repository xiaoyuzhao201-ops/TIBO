# 一条复用的取样怎样影响海生化次数

2026-12-27 核对。基线为 TIBO `r20261226.20` 的 `spectrum.g10` 和同一批记录的重登记。这里只追溯输入、对读已存结果，无新增树、性状赋值或祖先复原。

**两棵树都用了同一运行号 SRR4272220。** 两条 *Ruppia maritima* 记录也沿用了同一组按种名赋予的标签。原始取样保留了 `cf.`，可以追到葡萄牙 Faro 的成株叶片及盐度条件组。现有证据不足以判定这份材料的确切物种、天然水体、现场盐度或原种群能否在全盐度海水中完成生活史。后续按材料研究时，建议保留树上位置并将这些问题各记未知。旧版按名称编码的结果仍可作为敏感性对照。

## 从树末端追到一次登记

| 树与 TIBO 记录 | 原表位置，行号含表头 | 能查到的凭证信息 |
|---|---|---|
| Kew 4.0 的 `k4-s00046`，`tbm014958` | [运行表](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt)第 16762 行 | 同版[标本表](https://sftp.kew.org/pub/paftol/releases/4.0/specimen_manifest.txt)按唯一原名查到第 16762 行，采集、标本与凭证三栏均为短横 |
| Zuntini、Carruthers 等 2024 的 `s31885`，`tbm009509` | [作者存档 v1](https://doi.org/10.5281/zenodo.10778207) 的 Suppl. Tab. 1 第 8784 行，A 号、J 名、U 运行号 | P 凭证栏为 `AR-2016`，Q 馆栏空白 |

跨表依靠运行号连接。Centre of Marine Sciences 在 [ENA 项目 PRJNA342623](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA342623) 中登记的物种为 *R. maritima*（29652），标题留有 `cf.`。六条运行的样本科学名都为 *Ruppia cf. maritima* AR-2016（1902782）。目标运行对应 [SAMN05791027](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN05791027)（SRS1704462，RuppHS1）。`AR-2016` 也出现在样本科学名末尾，单凭这个字符串无法确认馆藏条码、采集年份或某一株。两个分类编号可在 [DDBJ 属下索引](https://ddbj.nig.ac.jp/tx_search/16365) 分查。

[六份样本登记](registration.tsv)均记 2014 年 7 月、Portugal: Faro、Ria Formosa area、37.03°N 7.99°W、成株枝条及叶。项目说明提到不同盐度条件下的驯化，表中 `group` 取自样本标题。高、低两组各三份，共用定位。`RuppHS1` 的 high 只指组别，28.8 在 `temp` 栏。登记里未见盐度实测值或采集水体，不能把高组读成天然海水。在公开目录按完整运行号查找，六份中只找到 RuppHS1 的上述两条记录。共用运行足以识别重复取用，不能凭此推断个体数。

## 三个标签的依据

[两条旧矩阵记录](traits.tsv)分别在 `matrix.kew4` 第 17 行和 `matrix.nuclear` 第 152 行。原转换程序 `tools/habitat_chen.py` 以完整名称命中同一规则。两行都是 `match=species_definition`、`material_direct=0`，附有疑点。与 Chen 匹配的 `shared_run` 为空，这和 Kew、Z24 之间共用运行可以同时成立。`author_form` 为空，不能据此补四类生活型。

| 旧字段 | 编码依据与适用范围 |
|---|---|
| `marine=0` | 佛罗里达博物馆以不见于全盐度海水为由，将这个名称排除在其真海草定义之外。[Widgeon Grass 末段](https://www.floridamuseum.ufl.edu/southflorida/habitats/seagrasses/species/) |
| `marine_broad=1` | 美国切萨皮克湾草床研究将它计入海草覆盖与管理范围。[Hensel 等 2023，摘要](https://doi.org/10.1073/pnas.2220678120) |
| `submerged=1` | 南卡罗来纳州自然资源部门描述其为沉水植物，并提及淡水和高盐水体中生长的实例，后者达 77 ppt。[Description 及 Preferred Habitat and Biology](https://www.dnr.sc.gov/marine/mrri/acechar/speciesgallery/Plants/WidgeonGrass/index.html) |

这些资料分别涉及名录定义、管理范围和生长习性。一次高盐生长记录不保证整代繁殖，也不能据此把 77 ppt 赋给 Faro。狭义的 0 只复述旧规则，无法证明所有同名种群均无海生能力。

## 三个能检验推断范围的例子

1. **地名不能确定水体。** Costa、Lousã 和 Espírito-Santo 在 Ria Formosa 记载了封闭水道、三处废弃盐田和溪流中的群落。冬末至春季，雨水使废盐田积水，余盐使其带咸味。该记录可以解释为什么“滨海地区”仍可能有半咸水生境，不能定位 2014 年 7 月取样。[1996，印刷页 83 第 4 节](https://gredos.usal.es/handle/10366/73929)
2. **同一天和同一坐标不能确定名称。** 2008 年 8 月 12 日 Forte Novo 的 [LISI-IBER 832/2009-1](https://www.gbif.org/occurrence/3014190832) 与 [833/2009-1](https://www.gbif.org/occurrence/3014203387) 坐标相同，分别登记为 *R. cirrhosa* 和 *R. maritima*。另一份 [COI00112233](https://www.gbif.org/occurrence/6529296312) 记 2024 年 Fuseta 盐田蓄水池，名称为 *R. spiralis*，GBIF 接受名为 *R. cirrhosa*。POWO 接受 [*R. maritima* L.](https://powo.science.kew.org/taxon/224565-2)，把 [*R. spiralis*](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:30417880-2) 和 [*R. maritima* subsp. *spiralis*](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:77147328-1) 都列为 *R. cirrhosa* 的异名。截去种下名可能误配。取样名中的 `cf.` 表示鉴定有保留，不能作异名替换。
3. **成株存活不能确定完成生活史。** 在美国 Everglades 与佛罗里达湾交界，偏海一端的幼苗和成株存活率分别为 13% 和 25%，该研究各站均未见有性繁殖。[Strazisar 等，论文摘要](https://doi.org/10.1007/s12237-014-9807-4) 另一次对 Long Lake 草床的观察却记录到生长季可育种子库增至四倍，八月已无地上植被。[2017 South Florida Environmental Report 卷一，6-53 至 6-54 页，图 6-27](https://www.sfwmd.gov/sites/default/files/documents/2017_sfer_florida_bay.pdf#page=10) 两项观察各有地点与时间范围，不能拼成同一群体的连续史，也不能单独归因于盐度。

[三条馆藏元数据](vouchers.tsv)来自 GBIF。在葡萄牙境内查 2014 年 7 月本属保存标本得 0 条，另取 36.9–37.2°N、8.2–7.5°W 的扩大区域不限年份得上列三条。两次检索都未建立目标样本与馆藏的连接。数据库会更新，未覆盖未上线、缺日期或缺坐标等情况。这里未检视标本实物或扫描件。

**什么证据会改变判断？** 若补到与 RuppHS1 明确互指的馆藏或采集簿及鉴定记录，可另评名称。若有同次取样的水体记录及带时间、单位的现场盐度，可只更新该时地的状态。若要问天然全盐度海水中能否完成有性世代，须先规定水体与盐度时段，再追到同一已核定种群各期环境、开花结实和下一代建成。若更新依赖低盐期，该次记录就不能支持全程海水条件。一次未见繁殖也不足以推断整个物种不能繁殖。

## 对最优历史的实际影响

[逐情景摘录](profiles.tsv)对应 `tbg9001cf3c9c7a34b7321b` 的 576 条记录，含 Kew 301、Z24 178、Chen 91、OneKP 6。旧登记（old）388 单位，重登记（current）362 单位。两次登记中目标均为 `tbu857cb71ee9bc11cea8b1`。下表只比较各八套全范围约束，取全部已知标签、根固定为 0、进入与退出代价 1∶1。单独 Chen 对照不含本材料。

| 情景 | 有值单位，旧 / 重登记 | 阳性 | 最小代价 | 同分转变次数，进入 / 退出 |
|---|---:|---:|---:|---|
| 狭义，目标为 0 | 138 / 137 | 28 | 4 | 2/2、3/1，部分细化另允许 4/0 |
| 狭义，单独遮掉目标值 | 137 / 136 | 28 | 3 | 2/1、3/0 |
| 宽义，目标为 1 | 138 / 137 | 29 | 3 | 2/1、3/0 |

在每套约束中逐一遮掉狭义值，只有这个单位改变了最优次数集合。逐单位对比狭义和宽义，也只有它的值不同。遮掉和改为阳性得到同一组次数，不能据此判定现场生态。另问沉水时，同样约定下为 3 次转入、1 次转出。表中 `4=2/2 3/1` 表示代价 4 的两组并列次数，竖线分隔不同树细化产生的最优集合。每棵树分别取最优，未按性状择树。

这和强制只进一次时 G8、G18 至少需要 10 或 11 次退出的问题有别。后者涉及 *Stratiotes*、*Hydrocharis*、*Thalassia* 三者的关系，此表不检验该分歧。完整研究记录见本地研究档 `docs/research/` 的 130、133、144 号札记。

## 核对范围与取得方式

[核对脚本](audit.py)只用 Python 标准库，在仓库根目录运行。默认核对公开目录 `site/data/catalog.json.gz` 的记录与运行、单位编号和四张表内部约束。默认模式无法独立验证论文、远端数据或重算历史。以下附加模式可以单独选用。

```sh
python3 -IB study/ruppia/audit.py
python3 -IB study/ruppia/audit.py --registries /path/to/metadata
python3 -IB study/ruppia/audit.py --pristine /path/to/originals
python3 -IB study/ruppia/audit.py --local
```

- `--registries` 读下列十个登记查询响应。按链接另存到同一目录即可，脚本不联网。检索日为 2026-12-27 UTC。若结果改变，先核查数据更新和分类键变化。
  - [项目 XML](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA342623) 存为 `project.xml`，[运行登记选列](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA342623&result=read_run&fields=run_accession,study_accession,secondary_study_accession,sample_accession,secondary_sample_accession,scientific_name,tax_id,study_title,sample_title,specimen_voucher,country,collection_date,location,isolation_source,environment_biome,environment_material&format=tsv) 存为 `ena-all.tsv`。在 [ENA 样本 XML](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN05791027) 链接末尾依次填入登记表中的六个 SAMN 号，各存为相应 `SAMN号.xml`。仅用登记字段。
  - GBIF 取 [*Ruppia* 属键 2863983](https://api.gbif.org/v1/species/match?name=Ruppia&rank=GENUS&kingdom=Plantae)。[按月](https://api.gbif.org/v1/occurrence/search?taxon_key=2863983&country=PT&basis_of_record=PRESERVED_SPECIMEN&limit=300&year=2014&month=7) 存为 `gbif-month.json`，[按区域](https://api.gbif.org/v1/occurrence/search?taxon_key=2863983&country=PT&basis_of_record=PRESERVED_SPECIMEN&limit=300&decimal_latitude=36.9,37.2&decimal_longitude=-8.2,-7.5) 存为 `gbif-region.json`。
- `--pristine` 读取目录下 `kew/` 内上列两份 4.0 清单及目录根部的 [Figures_tables_files.zip](https://zenodo.org/records/10778207/files/Figures_tables_files.zip)，核对其中 `Figures_tables_files/Supplementary_Tables.xlsx` 第一张表的目标行。
- `--local` 需要本地完整研究档。按 `data/history/r20261226.20.tel.json.gz` 内摘要绑定原取样表、性状表和 `data/marine/g10/` 的编码、遮盖及二元结果。另读 `data/registrations/marine/` 中的重登记对照。逐一核对有值单位、唯一差异和已保存的最优次数集合，不以此替代原模型检验。

代码遵循仓库 MIT。研究资料各从原许可。[Kew 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)（英国皇家植物园邱园，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)）与 [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0) 的上述作者存档按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 节选、对号。馆藏元数据亦按 CC BY 4.0 经 GBIF 节选、重排，COI 目录号取链接末段。来源为 [Arsénio、Cunha、Paes、Vasconcelos 与 Figueira 2021，里斯本大学 LISI](https://doi.org/10.15468/olfpjv) 和 [科英布拉大学 COI 2026，v1.86](https://doi.org/10.15468/7x9xtx)。ENA 仅列提交机构的公开取样事实及链接。各文献的生态解释限于上列出处与范围。
