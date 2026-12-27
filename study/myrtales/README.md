# 桃金娘目八份末端名单的材料核查

2026-12-27 UTC · [492 个标签](labels.tsv) · [17 项凭证](specimens.tsv) · [九项跨版定位](history.tsv) · [覆盖变化](coverage.tsv) · [复核程序](check.py) · [原件定位及摘要](sources.tsv)

**321 个末端编码能在 Kew 4.0 和 Zuntini 等 2024（Z24）同时对上运行号，尚不能用于正式检验。** [Maurin 等 2021，AJB 108，1087–1111](https://doi.org/10.1002/ajb2.1699)把重复产生并合并的资料标在附表 S1 的灰底行。未取得保留样式的工作簿或等效逐项声明，全部 `author_merge` 保留为 `unknown`。这里只提取无序末端标签，未检查这些树的分组关系或支持度。

## 哪些比较增加了材料

重取[原覆盖调查](../holdout_survey/)中全部 31 个候选的 229 个情境。按照 [G27 的原有四区](../g27/g25/inputs/)计算交集，X 为共同成员，Z 为候选独有，Y 为发表对手独有。DA、DB 是原先为双方确定的近邻，表中共同 D 指二者交集。三次查找都只有 20 个情境在 X 或 Z 命中桃金娘目名单。以下三组为[旧调查固定例](../holdout_survey/fixed.tsv)，按同单位条件列出 X、Z、Y、共同 D 的末端数。

| G27 节点 | 对照 | 原 285 项 | 扩到 320 项 | 补到 321 项 | 原例的 Kew 号 |
|---|---|---|---|---|---|
| i10-n21038 | z24-91be5b0c84ee65e3 | 1 / 1 / 14 / 17 | 1 / 1 / 15 / 18 | 1 / 1 / 15 / 18 | 6990、6991、7020、6992 |
| i10-n21211 | z24-1342948a543ca6f1 | 1 / 5 / 41 / 63 | 1 / 5 / 45 / 70 | 1 / 5 / 45 / 70 | 7091、7089、7095、6951 |
| i10-n21510 | k4-n14569 | 1 / 1 / 2 / 2 | 1 / 1 / 2 / 3 | 1 / 1 / 2 / 3 | 7283、7227、7284、7286 |

- 285 到 320 期间，35 个新候选中有 19 个进入这 20 个情境的 Y、DA 或 DB，20 个情境均有增量。比如 `PAFTOL_006626_L001` 对应 Kew 7288，补入 k4-n14569 的共同 D。
- **第 321 项只改变 i10-n21510 的九行。** `07105_L001` 对应 Kew 7318。在 `all`、`literal_runs`、`same_unit` 三套口径下，k4-n14457 的 Y 均从 111 到 112，k4-n14567 的 Y 均从 72 到 73，k4-n14568 的 DA、DB、共同 D 均从 106、67、67 到 107、68、68。其余 11 行不变。两次扩展都没有增加 X 或 Z。
- [覆盖表](coverage.tsv)每个情境按 `batch` 列出三行，`add_*` 是相对上一步新增的 Kew 末端号。与[旧表](../holdout_survey/coverage.tsv)一样，`co_da`、`co_db`、`co_common` 表示四区同时有候选的文件数。[首份归档](https://doi.org/10.5281/zenodo.4268317)和[后续归档](https://doi.org/10.5281/zenodo.6382185)的树包逐字节相同，八个文件都含同样的 492 个末端。八份出现不能当作八次独立取样。

## 从标签到登记

以[论文在线发表日](https://api.crossref.org/works/10.1002/ajb2.1699) 2021-07-23 为截止，取 [ENA 的 PRJEB35285](https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB35285) 现存登记中 `first_public` 不晚于当天的 2,423 条。这个筛法不能复原当年的全部登记版本。先去统一后缀 `_L001`。60 个标签带完整 PAFTOL 编码，418 个五位数按 `06244 → PAFTOL_006244` 补前缀。这是编号规则推定。另 14 个文本缩写不按学名猜测。

478 个编码各命中一个运行，分别对应不同 BioSample。476 个实验别名和运行别名均吻合，07539 只合实验别名，07105 只合运行别名。按单一完整 ERR 在 Kew 目录唯一匹配的有 401 个，按编号末五位加 s 作 Z24 样本号且 ERR 相同的有 342 个。同时满足的 321 项都核对两份原表，连同组合记录中的 ERR 一并查重，运行号在两表各只出现一次。`kew_row` 与 `z24_row` 给出原表行号。

| [标签表](labels.tsv)中的 subset | 筛选依据 | 增量 |
|---|---|---:|
| prior | 旧调查短码与实验别名，在 PRJEB38536、PRJEB42150、PRJEB42299、PRJEB42302、PRJEB42436 命中 | 285 |
| expanded | 34 个完整别名和 PRJEB42506 的短码 08842，后者对应 ERR5101669、Kew 6950 | 35 |
| run_alias | [ERR5060318](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR5060318&result=read_run&fields=run_accession,experiment_accession,experiment_alias,run_alias&format=tsv) 的实验别名是机构时间戳，运行别名恰为 PAFTOL_007105 | 1 |

**同期清单可补证编号。** Maurin 参与的 [Baker 等公开工作簿](https://zenodo.org/records/4771178)的 S2 表 B、T、U 列是样本号、实验号、运行号。451 个标签三列吻合，含上述 321 项中的 311 项。08842 在第 1924 行有样本号但没有 T、U，另 26 个没有相应样本号。7318 在第 1827 行列作 7105，[Z24 材料引用](https://api.gbif.org/v1/occurrence/4527475145/verbatim)和 [K 馆标本](https://api.gbif.org/v1/occurrence/2284052089/verbatim)均写 K000065822、采集号 52296。

[两组野牡丹科例子的八项及 7318](history.tsv)都能按 B、P、R、T、U 栏核对，其中 P 是采集号，R 为馆藏条码，缺值留空。Kew 1.0、1.1、2.0、2.1、3.0、4.0 历版的这九项各自均只列一条同号 ERR。前两组也进入了 [G31 严格层且在 G28 对应唯一成员解](../g31/independent/candidates.tsv)，这种资格没有提供 AJB 的合并信息。

## 不能从别的清单推定 AJB 合并范围

1. `other_run` 列出同 BioSample 的另一次运行，`other_voucher_run` 按 ENA 凭证文本完全相等查重，均限上述时间范围。无凭证字段的五项记 NA，空白只表示未命中或未登记。九个标签有重复凭证文本，仅 07539 对应的 [SAMEA7755903](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SAMEA7755903&result=read_run&fields=run_accession,experiment_accession,experiment_alias,sample_accession,study_accession,first_public&format=tsv)另有同 BioSample 的运行。其 ERR5236182、ERR5034920 中，Baker 表只在第 2297 行列了后者，对应编码 8858。
2. 按 [Kew 发布说明](https://sftp.kew.org/pub/paftol/README.txt)，下划线连接的多个运行代表其组合记录。[Kew 4.0 的十条组合](other_study.tsv)共含 12 个可对上末端编码的运行，均在上述 321 项以外。例如第 18602 行把 07808 和 PAFTOL_009153 对应的两个运行合在一起，AJB 名单却有两个末端。各研究对同号材料的使用范围要分别核查。
3. [17 项材料引用](specimens.tsv)均能核到机构和采集号栏，九项有相应 K 馆公开原记录。7020 的 [Z24 引用](https://api.gbif.org/v1/occurrence/4527475238/verbatim)标作 *Guyonia tenella*，[K 馆](https://api.gbif.org/v1/occurrence/2284059334/verbatim)却为 *Guyonia ciliata*。两方同列 K000795969、573，保留分歧。[7227](https://api.gbif.org/v1/occurrence/2284054100/verbatim)仅定至 *Kjellbergiodendron* 属。7226 的 s.n. 为无号。6951 的 [UPCB 71749](https://api.gbif.org/v1/occurrence/4527467764/verbatim)只见于此处所对的 Z24 条码栏，Kew 栏为空。[7287 的 ERR14013576](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR14013576&result=read_run&fields=run_accession,study_accession,first_public&format=tsv)属 PRJEB49212，首次公开为 2024-12-02，不能由同属的 7288 代替。

[附件说明](https://bsapubs.onlinelibrary.wiley.com/doi/10.1002/ajb2.1699#support-information-section)指明灰底标记合并。[Wiley 原表](https://bsapubs.onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fajb2.1699&file=ajb21699-sup-0001-AppendixS1.xlsx)本次公开请求返回 HTTP 403。[密歇根大学目录](https://backend.production.deepblue-documents.lib.umich.edu/server/api/core/bundles/5ac83b14-e22b-43fa-9391-5ab5f0c7b445/bitstreams)只列九个 PDF，论文两份 PDF 均无内嵌附件。[Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.1002/ajb2.1699&format=json)未列附表。[合作者专项仓库](https://github.com/sidonieB/Myrtales)没有取样表。尚需可追溯的 S1 原工作簿或作者逐项声明，核定每个末端的原表行、灰底及图例、凭证和所含全部运行。灰底本身也未必列全成员。不能由他表的单次登记、合并记录或转成 CSV 后的无底色推定未合并。

## 复算和许可

从项目根目录用 Python 3.10 或以上运行。第一条只核仓内表格、目录、原例和覆盖。第二条从[来源表](sources.tsv)所列原件复核。按首列文件名保存在一个或多个目录，传给 `--sources`。可取两个目录，也可只用一个。程序不联网、不打开表内链接。仅在自己的工作副本中加 `--write` 重建五份结果表。

```sh
python3 -IB study/myrtales/check.py
python3 -IB study/myrtales/check.py --sources cache-a cache-b
```

`raw` 按原字节核 SHA-256。`tsv-before` 保留表头和截止日内的记录，正文按整行字符序排序，以 LF 结尾。`fields` 只核 GBIF 提供方字段，顺序见程序 `verify`，按 Python 默认空格和 UTF-8 JSON 数组编码，缺值为 null。动态登记如有变化应另记版本。所有原表行号含表头。

- [Maurin 等 Zenodo](https://doi.org/10.5281/zenodo.4268316)仅提取末端标签。[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)的[同期数据集](https://doi.org/10.5061/dryad.ns1rn8ps7)（[Zenodo 镜像](https://zenodo.org/records/4771178)）按 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) 提供，取 `Supplementary_Tables_S1-S6.xlsx` 的 S2 表。
- 英国皇家植物园邱园 PAFTOL 的 Kew Tree of Life 运行与凭证清单使用 [1.0](https://sftp.kew.org/pub/paftol/deprecated_releases/1.0/kew_tree_of_life_release_notes_1.0.txt)、[1.1](https://sftp.kew.org/pub/paftol/releases/1.1/kew_tree_of_life_release_notes_1.1.txt)、[2.0](https://sftp.kew.org/pub/paftol/deprecated_releases/2.0/kew_tree_of_life_release_notes.txt)、[2.1](https://sftp.kew.org/pub/paftol/releases/2.1/kew_tree_of_life_release_notes_2.1.txt)、[3.0](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)和 [4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)的资料。1.0 和 2.0 已退役，仅作历史查证。
- [Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)对应 [Zenodo](https://doi.org/10.5281/zenodo.10778207) 中 `Figures_tables_files.zip` 的 `Supplementary_Tables.xlsx` 首表 A、J、P、Q、U 栏。GBIF 采用 [Z24 材料引用](https://doi.org/10.15468/4njn8b)和 [K 馆标本记录](https://doi.org/10.15468/ly60bx)提供方原字段。
- Maurin、Kew 各版、Z24 及两套 GBIF 数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 摘取编号、名称与对照事实并重新编排。[ENA](https://www.ebi.ac.uk/about/terms-of-use/)仅引用登记标识及核对事实。原创软件按 [MIT](../../LICENSE)，未转授上游权利。未附作者表、采集人名单、标本影像、树内关系或序列。
