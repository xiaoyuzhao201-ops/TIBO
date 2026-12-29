# TIBO Event Language · TEL 0.16.0

[p20261229.8 的声明与附件](../../study/tel_memberships/README.md) · [在线逐表查阅](https://xiaoyuzhao201-ops.github.io/TIBO/#research?study=tel) · [16 个具体例子](../../study/tel_explanations/README.md) · [逐号分层查询](../../study/tel_layers/README.md)

公开实例的文法保持 0.16.0。研究资料版以 `--release` 显式选择。例子解释器固定 p20261229.3，分层解释器固定 p20261229.5。`python3 -B -m tibo.ledger --release p20261229.8 --check` 校对证据文件、键、对象关系和两种序列化。登记数不代表独立生物学重复。

TEL 记录可以追溯的演化断言。读者应能区分某研究观测到什么、作者解释了什么、哪条入边可能承载这件事，以及本项目在什么条件下算出了哪些结果。分类与证据可以分别修订。

研究快照 [p20261229.1](../../study/tel_conditions/README.md)、[p20261229.2](../../study/tel_crosschecks/README.md)、[p20261229.3](../../study/tel_windows/README.md)、[p20261229.4](../../study/tel_retests/README.md)、[p20261229.5](../../study/tel_layers/README.md)、[p20261229.6](../../study/tel_combinations/README.md)、[p20261229.7](../../study/tel_projections/README.md)、[p20261229.8](../../study/tel_memberships/README.md) 分别登记 G46–G63、G64–G68、G70/G71/G74、G73/G77、G76/G79/G80/G83、G69/G82/G86、G85/G89/G92、G72/G88/G91/G94。查看[版本差异与重播范围](../../study/tel_memberships/README.md)。从根目录运行 `.venv/bin/python -B -m tibo.study_distribution p20261229.8 --replay` 可核最后一次增量，全链用 `.venv/bin/python -B -m tibo.ledger --release p20261229.8 --check`。默认查询版本不变。

[两目标联查](https://xiaoyuzhao201-ops.github.io/TIBO/#research?study=91&pair=i10-n00037%2Fi10-n00038&a=1&b=0)将 G91 选择数与 G94 可选位置的组合数分开列出。执行 `python3 -IB study/tel_memberships/extend.py --choose i10-n00037 1 --choose i10-n00038 0 --sources` 可查各块的可选位置、对应掩码和原表。

研究增补 [p20261227.2](../../study/tel_followup/README.md) 沿用 0.16.0。用 `python3 -m tibo.ledger --release p20261227.2 i10-n36051` 查 G35、G37、G38 对同一分支的不同观察。G39 的成员边界单列。原始取样、分类判读和生物学事件分开保存。未指定 `--release` 时仍查首版。

[p20261227.3](../../study/tel_constraints/README.md) 另查 G40 的全层相容性。用 `python3 -m tibo.ledger --release p20261227.3 i10-n00065` 对照单组与整层的边界。无解组合只列冲突，可行解实例与成员唯一的分类分开。

[p20261227.4](../../study/tel_sensitivity/README.md) 比较 G41 的六种研究处理。用 `python3 -m tibo.ledger --release p20261227.4 i10-n27057 --view g41.z24-contracted.strict.split` 查原成员仍可选、但已失去唯一性的例子。历史显示、替换后稳定与共同赋值分开报告。

[p20261227.5](../../study/tel_positions/README.md) 追查 G42 的固定取样位置与完整同分解释。用 `python3 -m tibo.ledger --release p20261227.5 --placements common working native` 核对工作层各面先暂缓冲突之后的共同位置。新增第 363 个单位只查结构。

[p20261227.6](../../study/tel_conflicts/README.md) 区分 G43 的局部可测范围、G44 的整层相容要求和 G45 的内部枝收缩。用 `python3 -m tibo.ledger --release p20261227.6 --choice g40 working 0` 查一组极大相容方案及其保留的歧义。

[公开实证文档与查询](../../study/tel16/README.md) · [行式 TEL](../../study/tel16/public.tel.gz) · [规范 JSON](../../study/tel16/public.tel.json.gz) · 当前实例（本地 `build/research/current.tel`） · 等价 JSON（本地 `build/research/current.tel.json`） · [合成实例](../../tests/fixtures/modern.tel) · [结构规范](tel.schema.json) · [0.1 档案](legacy.md) · [设计依据](../research/00-standards.md)

## 1　读一条真实记录

下面摘自第 17 版（本地 `data/history/r20261226.17.tel.json.gz`）。只有结合完整文件，引用才闭合。

```text
TEL 0.12.0 literature r20261226.17
# 上下文省略。每个正文记录必须在一行内。
relations r01 {"evidence":["ma.return"],"from":"e01","note":{"en":"Part of the three-lineage interpretation.","zh":"三支解释的组成部分。"},"predicate":"includes","to":"e02"}
```

这里 `e01` 是三支海生化的整体解释，`e02` 是其中一支。`ma.return` 定位原研究的论述。`includes` 给出组成关系，没有提供事件的相对先后、因果或遗传差分。执行 `event e01` 可逐层列出组成和缺口，执行 `trace r01` 可看到关系本身的证据。

## 2　语法、序列化与身份

规范实现由 [JSON Schema 源](../../tibo/schema.py)、[读写器](../../tibo/notation.py)、[跨记录检查](../../tibo/validate.py)、[扩展检查](../../tibo/extended.py)、[差分规则](change-model.md) 和[外部资源检查](../../tibo/research.py)共同定义。结构层采用 JSON Schema 2020-12。应用层还检查图、范围、来源和必要的模型结果。仅通过通用 Schema 校验不足以入库。

```text
document   = header, { record }
header     = "TEL", space, version, space, dataset, space, ID
version    = "0.1.1" | "0.1.2" | "0.1.3" | "0.", minor, ".0"
minor      = "2" | "3" | "4" | "5" | "6" | "7" | "8" | "9" | "10" | "11" | "12" | "13" | "14" | "15" | "16"
dataset    = "literature" | "synthetic"
record     = collection, space, ID, space, JSON-object-without-id
ID         = /[a-z][a-z0-9._-]{1,79}/
collection = 本版本下列集合之一的准确字段名
```

- 文本采用 UTF-8，可读 BOM 和 gzip。上面各行用 LF 或 CRLF 分隔，末行可无换行。跳过空行及首个非空白字符为 `#` 的整行。分隔字段用空白，写出时用单空格。禁止行尾注释。正文 JSON 可在字符串中使用转义换行。允许前向引用，文件末尾统一校验。重复字段、未知字段、未知版本、非有限数和孤立代理码无效。
- JSON 顶层包含 `tel`、`dataset`、`release` 和每一个规定的集合数组。行式的 ID 回填到相应对象的 `id`。数组保持输入相对顺序。各版都要求 `sources` 与 `evidence` 至少各一项。0.15 及以前还要求 `taxa`、`trees`、`nodes` 各有记录。0.16 可以让这三者同时为空，此时须提供闭合的 `researchBundles` 及所需研究记录。文本行式省略的集合读成空数组。编码时按版本集合顺序输出。注释和排版不属于语义。
- 项目规范 JSON 使用 Python 有限整数及浮点数序列化，键排序、紧凑分隔符、直接 UTF-8 字符、禁止 NaN。规范字节串用于检查内容与复用存储，未宣称跨语言 JCS 兼容。一个文档内所有 ID 全局唯一。外部数据文件内的原编号另按 genealogy、study 和 release 限定。
- 同一差分可以描述不同发生。同一发生可以由不同文献、粒度和定位表达。描述相合只能支持候选对应。事件 ID 不由名称、坐标、表型、推定年代或树边编号导出。同一发布号只能对应一份内容。研究史按 release 累积，生物学时间另有明确单位和模型。

## 3　完整类型表

现行版有 44 个集合。可以按集合查[记录类型、必填和可选字段](type-index.md)。每项的必填、可选字段及枚举见[机器规范](tel.schema.json)。带标签的叙述字段通常有 `zh` 与 `en` 两个非空字符串，学名和原始引文定位另存。

| 集合 | 表达对象 | 必须维持的区别 |
|---|---|---|
| `sources`、`evidence` | 书目、原始档案、研究方法及命题级证据 | 同一来源可支持不同结论。`group` 和 `dependsOn` 标记复用线索，不能由行数推算独立重复数 |
| `taxa`、`organisms`、`populations` | 讨论范围、个体或材料、群体 | 名称和外部号可变。群体成员须同一声明类群。家系、样本和种群频率不同 |
| `trees`、`nodes`、`reticulations` | 小型原研究树、父边与横向投影 | 一树一根，每个末端仅出现一次，多分叉保留。横边要求同树不相交的入边及模型依据，受体限一条附加来源，整体无环 |
| `genealogies`、`lineages` | 附件中的样本树、局部谱系及可选多来源关系 | 节点键与外部树锚点互斥。可只声明范围。多个来源可按区段解释，若提供权重则全部给出且和为一，祖先关系无环 |
| `traits`、`observations`、`states` | 性状域、测量结果、节点或材料状态 | 缺测代码单独列明。状态分为观测、推断、复原、假说、未知。状态须与主体、性状及模型相符 |
| `references`、`changes`、`homologies`、`structures` | 参考与版本、定向差分、坐标对应、部分遗传描述 | 未知参考长度需给理由。具体差分要求已知长度。两坐标段对应有 exact、candidate、partial 三类 |
| `events`、`placements`、`relations` | 发生、假说或现象，树内定位与事件间断言 | 作用范围可以比一条边下全部样本更窄。位置可更改，身份不随之改动 |
| `metrics`、`temporal` | 有对象的支持统计、带方法的年代约束 | 各轴与量纲分开。年代以距今 Ma 计；均值、区间、化石限制与离散概率分布分开 |
| `hypotheses`、`projections` | 竞争解释、具体可检验预测、跨取样位置比较 | 同名只允许候选、未决、冲突。`compatible` 要求经核验的材料对应与支持证据 |
| `matrices`、`reconstructions` | 附件性状矩阵与复算规格 | 保存树、编码、条件、算法和输入摘要。模型结果与观察分表 |
| `extents` | 两个取样集合之间的映射、候选范围与端点 | 同材料、同名和仅有联结线索的对象分开。投影后的分组与整个原分支不能互换 |
| `ensembles` | 逐座位输入树、同向四元组、冲突、缺测和未解 | 参考树与观测树各自有编号。不同收缩处理、重计数和诱导树都指回原观测 |
| `inferences` | 候选分割、三分区权重、最优回溯与敏感性检验 | 限定空间中的最优不保证全局最优。一条输出路径不能代表全部并列结果 |
| `extensions` | 全登记补入、相容条件、组内安排和跨单位共同边证明 | 单研究的同一落点与多个来源的原树共同位置分开。更强条件须附额外证据 |
| `assemblies` | 多研究共同拟合、不同起点和计分下的终点与分组 | 同分位置不等于新分支，单叶不能改善不保证全树最优。此字段记录补位试验，与基因组组装登记号分开 |
| `spectra` | 一组树上性状转变的可取值、并列和代价断点 | 每种相容二叉细化各求最优，不按性状代价挑树。未知允许任意状态，缺测不记为 0 |
| `evidenceFiles`、`studyPlans` | 有角色、主键和内容摘要的资源，带上游依赖的研究方案 | 一个研究可以消费多个附件，同一附件只能按登记的角色使用 |
| `registrations`、`classifications` | 登记政策、材料全集、锚点、分类视图与收缩或投影关系 | 同名、同一材料、同一单位、同一成员集合与同一分支分别判定 |
| `memberSets`、`reidentifications` | 完整成员集及在另一套登记中的重认结果 | 标出切开登记单位、交叉、相容或精确重认。相容不保证实际显示 |
| `quartetPanels`、`branchDecisions` | 有序比较、不同可见范围、分支对手与判读 | 条件改变后每道问题保留各自分母、未解和缺区。工作层与严格层分别核定 |
| `quartetTransitions` | 同一位点同四份材料的配对改向 | 两边的边际多数不能给出直接改向的组合数 |
| `historyProfiles`、`formProfiles` | 特定树、覆盖、代价和根约束下的二态及多态重建 | 保存全部并列结果。没有观测时不能把代价零解释成从未发生转变 |
| `researchBundles` | 研究文档的版本边界与闭合声明 | 固定父版、登记、研究方案、分类与新增集合的有序摘要 |

实际资料的 `sources` 使用 HTTPS 定位，项目自身衍生数据可用与 locator 一致且有上游依赖的 `urn:tibo:`。合成资料只用 `urn:synthetic:`。证据区分观察、计算、解释、综合与元数据，分别注明摘录方式和审核状态。支持、反对、未定和背景有各自的 `stance`。引用不默认支持整项历史。只持反对意见时，保留相反论点和证据，不能单靠反对材料建立肯定关系。

## 4　变化与事件

L0 为基础差分，L1 为基因与基因组结构，L2 为分子功能与调控，L3 为发育、生理与形态，L4 为生态及生活史。这些标记只限定描述粒度。相同过程可有多个层次的互相引用，系统没有重要性排序。

| 知识状态 | 入库条件 | 当前例子 |
|---|---|---|
| A | 仅 L0。历史解释有支持，关联的每个有支持的 `inferred` 差分都有明确前后态、参考版本和坐标 | `ath.change` 限拟南芥突变积累第 17 号家系 |
| B | 有遗传依据且解释仍有缺口。L0 必须另有指向该事件的推断性 `structure`。更高层可以部分分解或保留待解 | `willow.change` 保留论文点号及未知坐标起算方式，`e05` 为古老三倍化假说 |
| C | 有支持的高层现象，缺少明确遗传解释，不直接宣称差分或推断性结构 | `e08` 海草叶片气孔现象 |

`changes` 描述八类差分。位置使用同一参考正向的零基左闭右开区间，方向另记。字面状态、未知、候选集合、概率分布、数量区间和部分约束互不替代。未知没有默认概率。候选与分布分开。`observed` 提供比较方向，参考不自动当作祖先。材料特异的读数比例带分母、单位和取整状态。实现只处理已发表描述的语义和逻辑关系，抽象符号的执行示例在[状态模型](../theory/model.md)。

## 5　图约束和时间

[23 种关系的方向及证据门槛](legacy.md#关系字典)继续适用。组成、严格先后、继承各自无环。对称关系不重复反向录入。`includes` 要求 B 父项、合理层次和相交外延，双方均限定材料时材料也必须相交。展开时逐项显示作用范围，未继承父项的置信度。`causes` 还要求理由和直接支持。统计关联和共同出现不能单独支撑因果。

- `simultaneous` 先按等价类收缩，`precedes` 再作传递闭包。`unordered` 是明确未定的报告，另两者已决定相对时间时会报错。无连接的事件不自动宣称同时或独立。若明确先后迫使原因晚于结果、继发或逆转早于原事件，验证器会拒绝这组联合陈述。互斥解释可并列保存于假说中。
- 同一估计模型下，祖先年龄必须不少于后代，跨未定年节点继续检查。`bounded minimum maximum` 是独立的硬界限。`timeline` 在每种方法内传递约束并报告空集，保留严格不等号所产生的开端点。HPD 或 CI 仅作原有区间报告。未指定数值含义时不据此截断年龄。
- `stem` 定位入边。`lineage` 表示范围。`candidates` 保留多条无权重候选。同一树和事件只能有一项定位，不能定位到根。材料特有事件不落到物种边。共享入边仅为共有衍征候选，不能推出末端仍保有该变化。直接或间接继承关系、共同来源、互斥或可能同一事件都会阻止独立起源的确定性报告。

[事件运算](../theory/event-operations.md) · [离散复原](../theory/ancestry.md) · [时间模型](../theory/clock.md) · 跨树复核（本地 `docs/research/39-projection.md`）

## 6　大树、逐座位资料和推断

- 同一 TEL 可同时保存小型树和大量附件。单个有根树用唯一样本、父节点记录和原始编号检验。森林 `disjoint-blocks-1` 可记录互不相连的系统树，不跨块补祖先。重叠名称不能建立块间祖先关系。
- `lineageEvent` 只写研究提出的入边和原文用名，保留 B 或 C 的缺口。关联的 `lineage` 在指定的 `genealogy` 内定位。主树改变时应重新核对相同材料或明确范围，保留无法移植的事件。见 [OneKP 的复制事件](../../tibo/polyploidy_report.py)。
- 逐座位树以 `ensembles` 表达，文件组包括取样、树、证据和计数。按座位先算比例再平均与合并全部四元组后算比例是两种问题。无观测的枝无分母。未解四元组不能拆给三种已解方向。新参考树上的重计数 `recountOf` 不能增加独立来源数。样本诱导 `inducedFrom` 与低支持收缩 `contractionOf` 的先后必须保留。
- `quartet-search-1` 与 `quartet-search-2` 绑定搜索表、权重、逐座位得分、扰动清单和各分支判据。后者限定内外群边界，按记录顺序给出第一条回溯，另存全部并列影响。验证器重新求解归档权重上的动态规划。生成候选集和从原始数字树重算权重是再往前一层的检查。见 [fit_validation.py](../../tibo/fit_validation.py)。
- `edge-domain-1` 的 `variants` 对应不同锚点树。范围取交前用实际样本确定后代集，对应见证随记录保存。逐来源最优选择可能冲突，`agreement` 分开列各处理和丢弃一个来源的影响。`coinsertions` 进一步要求一组单位在每个最优锚点树上都能共用至少一条原边。它不预设这些单位之间的分叉顺序。
- `evidence.records` 可用文件相对路径、摘要、列、匹配值和命中行数定位多行记录。重算同一资料的证据项仍应在 `dependsOn` 和报告中交代依赖。各验证层的边界见架构说明（本地 `docs/architecture/README.md`）。

### 0.14 和 0.15 的可复算声明

0.14.0 在 `ensembles` 中加入 `observedPanel`。在第 19 个资料版，`loci.observed` 用 `selectedFrom` 指到原始面板，`criterion` 固定为两半各有严格过半的观测。保留完整覆盖表、所选材料和检验用的未选材料。G14 的 17,836 个内群端只可与共同取样上的分支相比。详见取样结果（本地 `docs/research/131-common-observation.md`）。

0.15.0 在第 20 个资料版同时引入两种类型。下列 ID 可在文本（本地 `build/research/current.tel`）逐行检索。声明、引用到的分组、四组试验和生态历史之间均有机器检查。

* `assembly.g10` 采用 `joint-placements-1`。它绑定锚点、材料域、三份补位面板、输出与支持文件。试验用 forward 和 reverse 两个次序，分别配 pooled 和 balanced。记录初始树、移动轨迹、计分、投影树、同分位置和各试验必需分组。重新检查移动、相同投影及投影交集后，才核对计数、筛选和反例。见[检查实现](../../tibo/assembly_science.py)和研究结果（本地 `docs/research/132-joint-results.md`）。
* `spectrum.g10` 采用 `profile-transition-1`。它指向 `assembly.g10`、取样范围、原对照、焦点分支、三个性状矩阵和转变模型。九个试验分别保存各自的编码、根状态、最优集合、代价比和四状态记录。次数用有序对「转入／转出」表达，保留同分解和未解分叉。见[检查实现](../../tibo/spectrum_science.py)和海草结果（本地 `docs/research/133-marine-results.md`）。

研究补编 G20–G22 暂作独立的逐表复核与导出。它不改变第 20 个资料版的输入、单位、树或事件位置。查询 `jointfit` 与 `python -m tibo.atlas --view joint` 时，先核对所用登记版。

### 0.16 的研究记录

[公开资料 p20261227.1](../../study/tel16/README.md) 可脱离本地历史馆藏查阅。用 `python -m tibo.ledger i10-n01423 --members --sources` 定位分支、成员和来源。用 `python -m tibo.ledger --check` 从全部 211 个登记附件复算公开声明，并逐项核对两种编码。公开文档可以只使用外置分类，避免用无关小树占位。新合成测试见 [study16.tel](../../tests/fixtures/study16.tel)。

[研究语义检查](../../tibo/study_validation.py)负责文档内部的跨表约束。[资源检查](../../tibo/study_release.py)对已登记的资料版额外核对文件摘要、主键、成员、父边与判读结果。任意通过结构验证的外来文档不能指定下载、执行或读盘位置。旧数据迁移只增加空集合，加入真实研究需要明确附件与独立的新资料版。旧版迁移与首个公开资料的复核条件见[设计记录](../decisions/0004-tel-registration.md)。

## 7　外部表和兼容

大树附件为 UTF-8 TSV 或 gzip TSV，通过相对路径、SHA-256、样本和节点数约束。路径不得跳出指定目录。`validate` 单独执行语法和应用层检查。显式加 `--resources .` 还会核对文件、树父子关系与末端覆盖、谱系锚点、时间情景、化石、样本和矩阵模型。实际库构建时总是执行外部核验。文件来源见资料登记（本地 `DATA_SOURCES.md`）。

读写器按[版本表](type-index.md)选择每个版本的结构。0.1.1 至 0.1.3 原样读取，CI90 从 0.1.2 启用，网状投影从 0.1.3 启用。`upgrade` 复制旧文档，使用新 release，补空集合并按已用观测代码生成待审查性状域。它不推断未记录的缺测含义或遗传方向。旧文档若与新约束冲突，迁移必须报告错误再逐项处理。没有隐式降级。0.1.0 未发布。

在项目根目录运行。

```sh
.venv/bin/python -m tibo validate tests/fixtures/modern.tel --resources .
.venv/bin/python -m tibo validate build/research/current.tel --resources .
.venv/bin/python -m tibo convert build/research/current.tel --format json
.venv/bin/python -m tibo upgrade tests/fixtures/synthetic.tel.json toy.revision --format lines
.venv/bin/python -m tibo event e01
.venv/bin/python -m tibo compare ma10 s01 s04
.venv/bin/python -m tibo trace r01
.venv/bin/python -m tibo timeline --tree ma10 --taxon s04
.venv/bin/python -m tibo diff r20261226.3 r20261226.4
```

[解析与模型测试](../../tests/test_modern.py) · [边界反例](../../tests/test_claim_scope.py) · [时间测试](../../tests/test_timeline.py) · [差分测试](../../tests/test_change_model.py) · [兼容与存储](../../tests/test_database.py)
