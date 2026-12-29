# 许可与来源 · Attribution and reuse

G38–G63 及 p20261227.2–6 的[研究表](study/2026-12-27-review.md)沿用原研究授权。详见[数值拓扑来源](study/topologies/README.md)、[性状补表与复用限制](study/marine_inputs/README.md)、[Kew 原件](study/maundia/sources.tsv)、[凭证与许可](study/g60/README.md)。未随表重发 Chen 原工作簿或凭证原图。

[MIT](LICENSE) applies to original TIBO software and its software documentation. It does not relicense source studies, databases, illustrations, article text or research records. Synthetic TEL fixtures are examples for testing. Research code, statistical decisions and biological claims have different scopes.

## 科学资料

TIBO 使用已发表的研究资料，区分论文、作者数据与本项目重算结果。项目保留原始来源和处理范围。数值树经过内部编号转换、取样投影、收缩或重新拟合。位点计数和候选筛选为 TIBO 的计算结果，不代表作者或资料提供方采纳了该分类。

| 资料 | 定位 | 用途及条件 |
|---|---|---|
| Board of Trustees of the Royal Botanic Gardens, Kew · Plant and Fungal Trees of Life · [Baker et al. 2022, Systematic Biology 71, 301–319](https://doi.org/10.1093/sysbio/syab035) | [Kew Tree of Life Explorer 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt) · [数据目录](https://sftp.kew.org/pub/paftol/releases/4.0/tree/gene/) | 取样、数字化位点拓扑和再估计。[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Zuntini, Carruthers et al. 2024 | [Nature](https://doi.org/10.1038/s41586-024-07324-0) · [作者数据](https://doi.org/10.5281/zenodo.10778207) | 对照发表树、位点拓扑和材料。归档数据 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Chen et al. 2022 | [Molecular Biology and Evolution](https://doi.org/10.1093/molbev/msac079) · [Figshare v9](https://doi.org/10.6084/m9.figshare.16967767.v9) | 泽泻目比较及时间树。Figshare 归档数据 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。论文图 1、2 的发表核树和图示定位、补充表 S1 的引用另据[原论文](https://academic.oup.com/mbe/article-pdf/39/5/msac079/43900133/msac079.pdf#page=1)，论文标示 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)。TIBO 转记分支和标识，未附 S1 原表 |
| One Thousand Plant Transcriptomes Initiative 2019 | [Nature](https://doi.org/10.1038/s41586-019-1693-2) · [CyVerse](https://doi.org/10.25739/8m7t-4e85) | 位点拓扑、材料和复制假说。CyVerse 数据 [ODC PDDL](https://opendatacommons.org/licenses/pddl/1-0/)，论文另计 |
| Govaerts R. (ed.), Royal Botanic Gardens, Kew · WCVP v16 | [World Checklist of Vascular Plants](https://doi.org/10.34885/egs6-cp24) | 学名、异名及名称核查。2026-06-04 版本，选取并重排名称，[CC BY 3.0](https://creativecommons.org/licenses/by/3.0/) |
| Angiosperm Phylogeny Group | [APG V](https://doi.org/10.1111/jse.70096) | 参考科目名与检索范围，建树后比较 |
| ENA 与 NCBI | [ENA reports](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html) · [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) | 登记标识用于核验复用的材料。未转授原始数据库权利 |

数字树使用上述四项研究的材料顺序，去掉枝长、注释并用整数标识末端。个别面板还按指定条件收缩或删叶。[各版本的原件、处理与摘要](study/topologies/README.md)附重算命令。材料核验另据 [Dong 等 2019](https://doi.org/10.7554/eLife.45199)、[Colli-Silva 等的作者附件 v3](https://doi.org/10.6084/m9.figshare.27220920.v3)等。只保留来源定位、核验事实和项目重算值，详见[材料记录](study/material/README.md)。

## 主页的资料

[网页](site/)把来源树转换为父节点表，另列项目重算的分支、核验结果、中文说明以及指向证据的定位。资料快照按[导出说明](docs/public/portal.md)组织。请在使用资料时保留作者、数据版本、来源、许可、改动说明及各适用的署名要求。TEL 记录的证据栏另附来源与定位。

- One Thousand Plant Transcriptomes Initiative 2019 的 [Supplementary Fig. 8](https://doi.org/10.1038/s41586-019-1693-2)、Li 等 2023 的 [Fig. 2](https://doi.org/10.1186/s12870-023-04125-x)、Ma 等 2024 的 [Fig. 2](https://doi.org/10.1038/s41477-023-01608-5) 用于取样范围、标记位置和拓扑摘录。按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标注，Ma 等依据开放的作者接受稿。TIBO 转绘为数字节点和关系，事件解释及冲突标注由项目整理。
- 参考科目中文标签包括刘冰等 2015 [中国被子植物科属概览附图](https://www.biodiversity-science.net/fileup/PDF/w2015-052-3.pdf)中的名称。种名另据 [植物志等逐条出处](site/data/vernacular.tsv)，包括 Flora of China、Chinese Plant Names 与上海数字植物志。仅作索引，没有重发图文条目。
- [Wikidata 标签](site/data/wikidata.tsv)取自 Wikimedia 社区的结构化数据，[CC0](https://www.wikidata.org/wiki/Wikidata:Licensing)。2026-12-27 UTC 以种级名称检索，留存实体号和标签。不能用来确认同一材料或分支。

## 图版和早期网页

[大叶藻图版 491](https://commons.wikimedia.org/wiki/File:Zostera_marina_nf_clean.jpg)出自 C. A. M. Lindman 的 *Bilder ur Nordens Flora*，数字编辑 Kilom691。Wikimedia Commons 标注为公有领域。`web/assets/lindman-491.jpg` 和 `site/assets/lindman-491.jpg` 为缩小的展示副本。图版不用于判断演化性状。`web/` 是早期 TEL 网页原型。

## 跨登记取样凭证

[G28 材料核对](study/g28/samples/README.md)另用 Zuntini 等在 GBIF 的[材料引用](https://doi.org/10.15468/4njn8b)及 Royal Botanic Gardens, Kew 的[标本记录](https://doi.org/10.15468/ly60bx)。两数据集均按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 摘取编号、名称、年份与配对事实，并和 [ENA](https://www.ebi.ac.uk/about/terms-of-use/) 登记对照。来源定位与转换见[逐条表](study/g28/samples/sources.tsv)。未附图像及原始库。

## 海生转变研究

[性状输入](study/marine_inputs/README.md)记录 Chen 等 S1 的行号、处理方式和少量另行查证的物种事实。S1 原件由复算者直接向原作者资料库获取，使用按论文及附件的适用条件。[91 端对照](study/marine_ready/README.md)只用 Figshare v9 的作者数值拓扑和档案编号，已改根、剪叶和换为项目记录号。旧站点转录有两处支持值标注差别，不用于 G29 计分。[*Ruppia* 登记](study/ruppia/README.md)另据 EMBL-EBI、GBIF 和相关原文，各出处与许可见该项说明。

## 新材料覆盖调查

[跨研究清单](study/holdout_survey/README.md)列出逐项署名、版本、许可、材料范围与未核实之处。Buerki 等 [2021 年论文](https://doi.org/10.1002/ajb2.1693)的附表不随项目分发。[Zenodo 数值树](https://doi.org/10.5281/zenodo.6616570)依[档案权利字段](https://api.datacite.org/dois/10.5281/zenodo.6616570)为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，本项目重编码末端、投影并计算分组，详见[比较规则](docs/research/153-sapindaceae.md)。各研究共用的材料保持原登记来源。[G30 投影与重算](study/g30/README.md)以 Buerki 等、Baker 等与 Zuntini 等的数值树为输入，剪去未配对取样，改用本项目编号，去除枝长和支持标记，另存四叶计数。三项树的权利标记均为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。附件 S1 仅作就地核对。

## Kew 跨版材料核对

[3.0 资料版](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)与 [4.0 资料版](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)来自英国皇家植物园邱园 PAFTOL，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提取、重编号和投影。见 [Kew 3.0 与 4.0](study/kew3_pair/README.md)、[两份 Maundia](study/maundia/README.md) 与[近邻取样](study/pair_scope/README.md)。其他研究的交叉记录只作溯源，详见各表及说明的原始资料和许可。没有随附任何序列、标本影像或受限论文附件。

[G33 早期发表树对照](study/g33/README.md)保留两版原有根向，在完整运行集合相同的 7,239 对材料上投影，按核位点树计算四叶方向。派生摘录沿用上述邱园来源及 CC BY 4.0。另见[桃金娘目材料核对](study/myrtales/README.md)。末端代号、登记号和来源对应摘自 [Maurin 等](https://doi.org/10.5281/zenodo.4268316)、[Zuntini 等](https://doi.org/10.5281/zenodo.10778207)、邱园与 GBIF 所列提供方的 CC BY 4.0 资料，以及 [Baker 等的同期表](https://doi.org/10.5061/dryad.ns1rn8ps7)（CC0）和 [ENA](https://www.ebi.ac.uk/about/terms-of-use/) 的公开登记事实。原件、变换与逐项署名见[来源表](study/myrtales/sources.tsv)。未复制论文附表。

[G34](study/g34/README.md) 按上述 Kew 3.0 与 4.0 的公开数值树重算配对四叶联表和最小例，保留 CC BY 4.0 署名。[外部材料核查](study/hold34/README.md)引用 Meerow 等、Pérez-Escobar 等、Grass Phylogeny Working Group III、Baker 等、Zuntini 等及 ENA、GBIF 的登记事实。[逐项出处](study/hold34/sources.tsv)含版本定位和摘要，仅提供对应键、覆盖与核查结果。第三方工作簿、序列和标本影像不随项目发布。

[G36 四版核对](study/g36/README.md)与[预先登记的反例筛查](docs/research/159-early-kew-protocol.md)另用 Board of Trustees of the Royal Botanic Gardens, Kew 的 [1.1 说明](https://sftp.kew.org/pub/paftol/releases/1.1/kew_tree_of_life_release_notes_1.1.txt)、[2.1 说明](https://sftp.kew.org/pub/paftol/releases/2.1/kew_tree_of_life_release_notes_2.1.txt)与[两版的 698 棵原树](study/g36/originals.tsv)。沿用上述 Baker 等出处及 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，按完整运行标识筛选、裁剪四版树、重编号、去除枝长和内部标签。原有多叉不拆分。另见[元数据对应](study/older_kew/identity/README.md)和[数值树投影](study/g36/inputs/source.json)。

## 禾本科同材料比较

[覆盖调查](study/grass_scope/README.md)和 [G35](study/g35/README.md)使用 Grass Phylogeny Working Group III（Arthan 等）的[作者数据仓库 v3，2024-09-18](https://doi.org/10.5281/zenodo.13778480)及其[论文，New Phytologist 245, 818–834, 2025](https://doi.org/10.1111/nph.20263)。资料依 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。TIBO 节选材料标识、原名及作者处理名，仅保留单一对应叶，改用 G10 取样号，去除枝长和内部标签，保留原多叉。Kew 两版数值树同样按原署名和 CC BY 4.0 投影。以上三方资料的[来源与处理](study/g35/README.md)和 [ENA 对照定位](study/grass_scope/sources.tsv)应随有关数据保留。作者未对本项目的比较或解释作背书。

## TEL 0.16 研究声明

[公开 TEL 声明 p20261227.1](study/tel16/README.md) 汇合 G10、G11、G18 和 G20 至 G34 的研究记录。每条证据保留来源、版本、角色和关联研究。复用请附 [211 张表的目录](study/tel16/bindings.tsv)及相应研究的许可和署名。本文件开头的 MIT 条款只适用于原创软件及其软件文档。

[后续声明 p20261229.6](study/tel_combinations/README.md) 等资料版在原记录和父版之上增补证据表。每份声明保留独立版本与摘要。复用时按[新登记的附件](study/tel_combinations/bindings.tsv)和父版清单定位上游研究。

## 参照、外侧取样与海生性状的复核

[本轮研究](study/2026-12-29-review.md)沿用上列 Kew、Zuntini 等、OneKP 与 Chen 等研究，另用 [Li 等资料的登记、来源及限制](study/marine_inputs/README.md)。[G66](study/g66/independent/material.md) 只附核对运行所需的四行 ENA 登记标识。G70、G73、G76、G79、G82、G85 的相同取样对比、取样分层、权重计算及五叶投影是本项目复算，部分历史版本和处理共用输入。

[G80 来源与定位](study/g80/sources.tsv)及 [G89](study/g89/README.md) 附采集和标本对应所需的最少索引。涉及 Royal Botanic Gardens, Kew、Zuntini 等、GBIF 引证、ENA 及其各自的数据提供者，保留原出处与记录条款，覆盖范围见 [G80 的说明](study/g80/README.md)。相同研究所引的资料不视作第二份独立标本。未随研究再分发论文、标本图像或原工作簿。

## 外部研究软件

部分既有研究计算使用 ASTER / ASTRAL。其程序未随本项目分发。第三方实现及论文保持各自许可。代码依赖清单见 [requirements.txt](requirements.txt)。
