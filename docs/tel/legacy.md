# TIBO Event Language 0.1

此处存档至 0.1.3，当前版见[总规范](README.md)。以 [JSON Schema 2020-12](tel-0.1.schema.json) 为结构语法与封闭类型定义，以 [validate.py](../../tibo/validate.py) 为跨记录约束。规范中的字段名区分大小写。此应用规范不颁发外部标准标识符。设计背景见[标准调研](../research/00-standards.md)。

## 词法与文件

UTF-8 JSON，拒绝重复键、非有限数、未知字段与未知版本。语法简记如下，花括号表示无序对象，列表保持输入顺序，具体必填字段以 schema 为准。

    Document ::= { tel, release, dataset, sources, evidence, taxa, trees, nodes,
                   observations, references, changes, events, placements, relations, metrics [, reticulations] }
    ID       ::= /[a-z][a-z0-9._-]{1,79}/
    TextPair ::= { zh: NonBlank, en: NonBlank }
    State    ::= Literal | Unknown | Candidates | Distribution | Interval | Partial
    Level    ::= 0 | 1 | 2 | 3 | 4
    Status   ::= "A" | "B" | "C"
    Position ::= Stem | Lineage | CandidatesOfEdges

规范输出为本项目 Python json.dumps 的 UTF-8、键排序、无 ASCII 转义、无多余空格形式。数值按本实现的有限 int 或 float 序列化，不宣称跨语言 JCS 兼容。对象 ID 在一个文档全局唯一。改名保留 ID；发生、变化、文献陈述与局部分支不能共用 ID。新知识版本用新 release。破坏性语义或格式变更须新版本和显式迁移器，读取器对未知版本拒绝猜测。0.1.0 为未发布设计草案，无外部文件。

## 兼容版本

0.1.1 为第一份冻结版本。0.1.2 增加 CI90 以保留原文报告的区间类别。0.1.3 必须提供 `reticulations` 数组，早两版不允许该字段。每条记录在同一内嵌树的两个互不包含的入边之间指定 donor、recipient、模型、0 与 1 之间的 gamma 及计算证据。单个受体限一条额外来源，合并树边后整体无环。gamma 的含义以原模型为准，不自动给性状或事件分配概率。

## 类型与约束

- sources 保存书目、数据版本、稳定定位、方法、范围、许可、来源组及上游依赖。evidence 定位到某一项陈述，带提取方法、审核状态、依据和方向。若方向随命题而变，另建证据行，保持相同原始来源组。组是去重线索，不保证不同组独立。
- taxa 为取样概念，名称及异名可变。trees 是特定取样下的有根展示版本。nodes 以同树 parent 显式构成拓扑，根为 null，非根的入边以 (tree, child) 唯一标识。每树一根、无环、末端不重复，同一分类概念可出现于不同版本。节点继承所属树的来源。extra 仅标注论文补绘末端。时间使用距今百万年 Ma，older ≥ estimate ≥ younger。一个模型一条估计，只有文献明示时才标 HPD95、CI90 或 CI95。
- observations 记录对象、受控性状和值，含未测、未检出、文献判缺失等语义。references 限定坐标与版本，changes 的 [start,end) 以正向参考的间隙从 0 计，orientation 表明描述方向。before/after 取上述带 type 标签的状态。候选无概率，权重非负且总和一，interval 表示数值范围，partial 另附解释。结构重排等首版只保存描述与外部原件定位，未提供断点集执行语义。observed 不等于 inferred。绝不把参考自动当祖先。
- events 的 level 表示粒度。L0 具体差分、L1 基因组、L2 功能调控、L3 发育形态生理、L4 生态生活史。A 在此保守子集中只用于有明确前后态、参考、方向和推断证据的 L0 候选发生。A 也不意味着历史确定。B 表达具有遗传背景的待分解假说，C 保存无明确遗传解释的现象。二者写明 gap，C 不可自称已含差分。高层通过 includes 追溯，不递归传播可信度。
- placements 独立于发生标识。stem 是原研究在展示枝上的定位，lineage 是按抽样范围示意的谱系，candidates 为多个无权重可选入边。taxa 是原文允许讨论的取样外延。只有在同一树、stem、明确列入外延且路径包含入边时才计为沿路径共有发生。lineage 不提供精确时间，集合性观察不转成某一祖先事件。
- metrics 分别针对树、入边、事件、定位、状态、差分或关系。value=null 表示原值未知，省略整条表示未收录。BS、gCF、sCF 用 0–100，LPP、pp1、q、QD、QI 和 posterior 用 0–1，ICA、QC 用 −1–1，raw 必须在 definition 写明单位。不混合求平均，不把输入支持度移给事件。axis 区分拓扑、单系性、一致性、年代、祖先状态、发生、位置、顺序、序列、功能与因果。

## 关系字典

方向从 from 到 to。↔ 表示对称解释，只存一条并支持反向检索。反向的“被组成”由查询生成。下列证据为人工审核最低要求，机器能检查类型、引用、部分矛盾及环，不能判读论文是否支持生物学结论。

| predicate | 含义及最低证据 |
|---|---|
| includes | 左项包含右项。需有明确分解和一致粒度，组成无环 |
| precedes | 左早于右。需直接层序、明确分支约束或可靠先后分析，无环 |
| simultaneous ↔ | 同一规定分辨率内同时发生，需对时依据；区间相交不足 |
| unordered ↔ | 原材料无法排列，需指明缺失的时间分辨率 |
| inherits | 左由右继承，需来源路径及同源证据，排查重复获得 |
| homologous ↔ | 研究支持共同历史来源，说明判据及尺度 |
| independent ↔ | 不同发生，需树及祖先解释，不由不同 ID 自动推导 |
| parallel ↔ | 独立且有相似的祖态及机制，需机制和起点比较 |
| convergent ↔ | 独立通向相似状态，需性状定义和历史比较 |
| requires | 左项功能依赖右项，需功能依赖试验或被验证的机制 |
| conditional | 左项受右项条件约束，需列明条件及对照 |
| compensates | 左缓解右的后果，需有组合效应依据 |
| reverses | 左恢复右之前的特定状态，需极性及相同测量尺度 |
| replaces | 左接替右的功能，需功能和时间证据 |
| associated ↔ | 统计关联，需匹配的统计检验及适用样本；合成夹具只测试遍历 |
| causes | 左促成右，需直接支持、机制或因果识别论证及 warrant；相关不足 |
| exclusive ↔ | 在同一假设和对象下不可能并存，需列出矛盾条件 |
| competes ↔ | 对同一问题有不同解释，需并列模型及区分预测 |
| maintains | 左维持右所指性状，需区分维持证据与起源 |
| secondary | 左是右之后的继发改变，需顺序与从属依据 |
| relaxation | 左是右后选择约束放松，需专门的选择模型与替代解释 |
| context ↔ | 原文把两项放在同一讨论中，不保证统计相关或因果 |
| possible_match ↔ | 跨研究可能指向同次发生。保留各自 ID 及不确定原因 |

[合成文档](../../tests/fixtures/synthetic.tel.json)中的符号没有生物学解释。真实文档由构建器输出，分开校验。数据库迁移版本独立于 TEL 语言版本。
