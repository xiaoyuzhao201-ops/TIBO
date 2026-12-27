# 四个不可表达分组的取样依据

2026-12-27 UTC · [逐组结果](summary.tsv) · [原表与登记定位](sources.tsv) · [反证所涉旧枝](clades.tsv) · [四项位点比较](contests.tsv) · [复核器](check.py)

在 [G27](../../g27/) 严格层的 31 个发表树异议组中，G28 主条件下有 8 个唯一解、22 个多解。唯一无解的 `i10-n40515` 有一条**同时进入反证和三项位点比较的关键配对**。两端所列运行不同，标本条码却相同。馆藏和论文对这张标本用了不同的种名，现有证据无法说明名称差异、原树分歧和位点结果的成因。

这是看到 [G28 反证](../independent/certificates.tsv)后的取样核查。另三例取自工作层撤去一棵旧树就恢复表达的全部目标。固定条件 2、18 棵旧树和两版登记，不改配对、分支或筛选规则。下文的 G23 和 G25 都使用 G27 重算版。

## 1　同一条码，两个种加词

`i10-n40515` 的两个 Kew 锚点都能与 Zuntini 等 2024（Z24）一一配对。原登记将四行分开，扩展登记要求每对完整。

| 角色 | Kew 4.0 末端及原表行 | Z24 末端及原表行 | Kew 列出的运行 | Z24 列出的运行 |
|---|---|---|---|---|
| X 共同侧 | 4537，第 11707 行 | 9374，第 7315 行 | ERR16917460、ERR7621656 | ERR7621656 |
| Z 候选独有侧 | 4538，第 12840 行 | 9363，第 7318 行 | ERR16917496 | ERR7621706 |

- **Z 侧**。两份原表都写 *Neobrochoneura acuminata*、K001393246、采集号 93。[ENA 样本](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11055355)也给出该条码和号码。[两次运行](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SAMEA11055355&result=read_run&fields=run_accession,sample_accession,secondary_sample_accession,study_accession,scientific_name,experiment_accession&format=tsv)共用该样本，登记为 *Brochoneura acuminata*。[2020 年命名研究](https://doi.org/10.11646/phytotaxa.456.3.7)及邱园的 [acuminata](https://powo.science.kew.org/taxon/585632-1) 名称记录可以解释属名变动。
- [Z24 材料引用 s18779](https://api.gbif.org/v1/occurrence/4527472028/verbatim)和 [K 馆标本记录](https://api.gbif.org/v1/occurrence/5130149796/verbatim)同为 K001393246、93。后者直接写的是 *Brochoneura madagascariensis*。比较的是提供方原字段，排除了 GBIF 自动匹配名称造成这一差异的解释。邱园另列 [madagascariensis](https://powo.science.kew.org/taxon/585637-1)，上述属名变动解释不了种加词差异。标本记录未给出可据以排列两次鉴定先后的日期。无法区分后续重鉴、原先鉴定差异与录入问题，也无从证明两次运行各取自哪部分材料。
- **X 侧对照**。[ENA](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11055305)、[Z24 引用 s18639](https://api.gbif.org/v1/occurrence/4527469993/verbatim)和 [K 馆标本](https://api.gbif.org/v1/occurrence/5130154781/verbatim)均写 *Mauloutchia chapelieri*、K001393229。保存原号码 LG5279 与 5279 的差别。两侧都没有相同的完整运行集合，不提供同运行条件下的独立检验。

### 反证和原树异议重合到哪一步

保留 4537、4538 必须同时保留 Z24 的 9374、9363。与这四条记录交叉的保留旧枝在工作层有两条，在严格层只剩后一条。它们都包含两个锚点及其他锚点，都包含 9374 且恰缺 9363（`tbm005925`）。候选须在旧枝内，但完整单位又要求带入旧枝外的 9363，故无解。两条各在 6 个原登记模型出现，撤去单个模型无法消除该限制。

| 旧枝及层次 | 旧枝内 Kew / Z24 / 其他 | 与 Z24 原对手全体末端比较 | 投影到 8,124 对后的 Kew / Z24 |
|---|---:|---|---:|
| `tbg3fb9e3bca1556d6fcae0`，工作 | 5 / 4 / 0 | 恰为 9374–9377 | 5 / 4 |
| `tbg470aa561630983712b61`，工作与严格 | 29 / 17 / 1 | 恰为 9364–9380 | 17 / 16 |

第三个对手为 9364–9377，没有相应的交叉旧枝。后两种末端范围均有 9372 未能配对。三项比较的唯一 Z 都是 4538 ↔ 9363，抽掉这一对会使该侧为空，无法据原设计检验。三项全外侧主比较两端各有 91 个可用位点，都支持 XZ。最小对手的 G23 交替分半中有一半未决，G25 近邻主判均支持。对手相互嵌套，复用同一对锚点，三项结果不能算三批独立采样。无解来自完整成员限制，不能把它再算成一次反对 XZ 的位点观测。

## 2　撤回原登记 joint 后恢复的三个分组

三例的运行号关系相同。Kew 每份列出两次运行，Z24 只列其中一次。两次都指向同一 BioSample，多出的一次均来自 [PRJEB110779](https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB110779)。[邱园 4.0 说明第 40–48 行](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)明确本版并用的多次运行来自同一标本。这一说明适用于上述 X 侧及本节三份多运行材料，不能直接外推到上一节各列一号的 Z 侧。五对都只涉及运行号，无组装号。相同登记和资料复用限制了可称为独立重复的范围。

| 目标 | 关键配对 Kew ↔ Z24 | 共同运行 | Kew 另列 | 条件 2 的短反证 |
|---|---|---|---|---|
| i10-n28663 | 14828 ↔ 2390 | ERR5033754 | ERR16917045 | 目标 14827–14831 落在 14827–14839 内，旧枝缺 2390。严格层不再保留该超集投影，目标恢复唯一解。 |
| i10-n31549 | 16604 ↔ 1874 | ERR7618472 | ERR16917087 | 目标 16604、16605 落在 16602–16605 内，旧枝只有 Kew 记录，缺 1874。严格层未保留目标。 |
| i10-n35504 | 17656 ↔ 553 | ERR5034798 | ERR16917155 | 目标 17657、17658 必须容纳含 17658、552、553 的旧枝。带入 553 又会带入目标外的 17656。严格层未保留目标。 |

- *Berkheya purpurea* 的 Kew 凭证栏有 `K:LCD-2003-1103*1`。[Z24 引用 s05684](https://api.gbif.org/v1/occurrence/4527473264/verbatim)只列馆，[ENA](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7754735)缺相应材料号。按 [采集号](https://api.gbif.org/v1/occurrence/search?recordNumber=K%3ALCD-2003-1103%2A1)及[目录号](https://api.gbif.org/v1/occurrence/search?catalogNumber=K%3ALCD-2003-1103%2A1)查该完整字符串均无命中。
- *Ixiochlamys cuneifolia* 的两份原表均列 BC 与 AU-VII-2015，[ENA](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA11051947)亦有此号。按[完整号码](https://api.gbif.org/v1/occurrence/search?recordNumber=AU-VII-2015)查到的唯一记录为 [Z24 引用 s05734](https://api.gbif.org/v1/occurrence/4527472807/verbatim)。这两例都没有凭此查到独立的保存标本记录。查询受索引范围和号码格式限制。两组均无对应 G23、G24 主比较。
- *Afrofittonia silvestris* 的 [ENA](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA7755781)、[Z24 引用 s05904](https://api.gbif.org/v1/occurrence/4527474488/verbatim)和 [K 馆标本](https://api.gbif.org/v1/occurrence/1806885995/verbatim)同名、同条码 K001061989、同采集号 1721。旧枝中的 552、553 恰是 Z24 对手的完整成员，17656 ↔ 553 是唯一 Y。双方各有 118 个可用位点，Kew 支持 XZ，Z24 未分清，G23 主比较未决，G25 仍开放。撤回旧树恢复唯一表达不能补足遗传判别。

## 3　核验方式与使用条件

在仓库根目录运行，Python 3.10 及以上，无第三方包依赖。

```sh
python3 study/g28/samples/check.py
python3 study/g28/samples/check.py --online
python3 study/g28/samples/check.py --original /path/to/kew4 /path/to/zenodo
```

1. 默认模式从公开[登记](../../registry/inputs/)、[运行交集](../../voucher2/incidence.tsv.gz)、[数值树](../../../site/data/nuclear.json.gz)、[G27](../../g27/)及 [G28 独立核验](../independent/)复查。以来源表中 `link` 指定的配对为线索，核对记录、原有与扩展单位、完整运行集合关系，扫描所有旧枝。只列能用这对直接反证的保留枝。另核 `i10-n40515` 四条强制成员的所有交叉旧枝均在列。撤回后唯一性和位点判读读自各阶段结果。没有重新穷举解或重算位点。
2. [比较表](contests.tsv)以数字树末端定位。X、Z、Y 分别为共同、候选独有、对手独有，均用 Kew 编号。`all_z24` 为投影前 Z24 全体成员，`unmatched_z24` 为配对外成员。D、DA、DB、common 为全外侧、两树近邻及其交集大小。`primary,first,second` 来自 G23 主判与交替分半，`main,fresh,common_loci` 来自 G25。摘要的 `absent` 表示严格层不含目标，`restored` 空白表示未通过单次撤回恢复。
3. `--online` 仅请求 EMBL-EBI [ENA 登记](https://www.ebi.ac.uk/about/terms-of-use/)和 GBIF 原字段、检索及数据集许可，比较当前响应，不保存响应。若结果变化应先复核档案。论文引用来自[原研究数据集](https://doi.org/10.15468/4njn8b)，单独的标本记录来自[英国皇家植物园邱园标本馆](https://doi.org/10.15468/ly60bx)。这里只核公开元数据，未重鉴实物。若后续凭证、原表勘误或登记拆分改变来源映射，应重查这些反证。单独的名称更新不足以改变配对。
4. `--original` 校验外置原件 SHA-256 并按行复查来源号、凭证标识与运行号出现次数。英国皇家植物园邱园 PAFTOL，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)，Kew Tree of Life 4.0 [运行清单](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt)及[凭证清单](https://sftp.kew.org/pub/paftol/releases/4.0/specimen_manifest.txt)，行号含表头。[Zuntini、Carruthers 等 2024](https://doi.org/10.1038/s41586-024-07324-0)，[Zenodo v1](https://doi.org/10.5281/zenodo.10778207) 的 `Figures_tables_files.zip` 内 `Supplementary_Tables.xlsx`，表 1 第 A、J、P、Q、U 栏。两研究及上述 GBIF 数据集按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 选取事实字段、编号和比较。MIT 适用于项目原创软件及文档。未收录个人姓名、标本影像、原表或序列。
