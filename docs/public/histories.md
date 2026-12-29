# G29 与 G30 的只读查询字段

`tools/export_site.py --public` 已调用 `tools.export_histories.export()`，将返回值交给站点的 `emit`。只用公开表及标准库。两个对象都有 `version` 和 `sources`。文档路径相对于仓库根，各表 `sources.tables[相对文件名]` 为解压后 SHA-256，路径相对于相应的 `study/g29/` 或 `study/g30/`。表及清单任一摘要不符就停止导出。数值比率和费率端点为精确字符串（如 `"1"`、`"7/12"`、`"inf"`），显示时才换算。不适用的标量为 `null`，集合可空。网页不得把 `null`、缺少某项处理、未决、未测与数值 0 混作一类。

## G29 取样诱导树上的条件最优解

```js
const v = g29.views.g27_working
const p = v.profiles.marine.all
const fit = p.exact["0"]["1:1"] // {score:4, optima:[[0,3,1],[0,4,0]]}
const form = v.profiles.author_form.all.exact.free.equal // 九项并列
const s = v.sensitivity.native["0"]
```

- `g29.primary` 是四个主视图名。39 个处理共用 26 种带末端标识的拓扑，`topology` 可识别复用。视图字段沿用 `trees/views.tsv`。`full` 为整树末端数，`units` 为诱导树叶数，`records` 为原记录数，`coding` 为允许查编码的记录数。`linked` 仅增加同单位编码来源。根为这些叶在原树的最近共同祖先 `mrca`。`boundary=compatible` 时原树尚有 `outside_count` 个额外末端落在此祖先之下，不能声称已有专属祖先。`minimal_witness` 是选定成员举例。
- `profiles[field][scope]` 中 `marine / marine_broad / submerged / author_form` 对应狭义海生、宽义海生、主要沉水、作者四类生活型。`all / screened / direct / direct_screened` 分别取全部已知、排除标记、限原样本或同运行、两项同时要求。先筛记录再归单位。`observed + unknown = units`，`counts` 按状态编号计有值单位，`source_counts` 按编码来源计原记录，不能相加作独立叶数。OneKP 的 `evidence="no_observations"` 须优先显示“无观测”。归档的零分和全零向量只是数学值。
- 固定原多叉 `exact[root][cost]` 有根条件 `0 / 1 / free`。`optima` 每项是一个完整并列向量。二态费用为进比退 `1:1 / 2:1 / 1:2`，向量为 [实际根, 进, 退]，`submerged` 进的是沉水状态。四态按陆生、挺水、非海生沉水、海生编号 0 至 3，费用为 `equal / ordered`，向量为 [实际根, 从0入海, 从1入海, 从2入海, 退出海生]。四态 `score` 还计非海生状态间的改变。不能自行拼接各项极值。二态 `regimes[root]` 为 [实际根, 进, 退, 费率下界, 上界] 列表，进费率相对退，有限正端点均闭合，0 和 inf 除外。
- `sensitivity[native|masked|one][root]` 只在狭义、全部记录、等价下改变川蔓藻单位的原编码、遮盖或假设为 1。`ruppia=null` 表示没有该单位。`hard / hard_optima` 为原多叉代价和向量，`joint / joint_optima` 为同时优化二叉细化和状态的结果。`spectra[总代价]` 列出各细化先各自优化后可得的全部进入次数，退等于总代价减去进。未对自由根谱另行指定实际根。范围或向量数不代表概率。
- 以下两项再限定根 0。`paths[treatment][record]` 为原多叉川蔓藻及大叶藻的目标路径。`changes` 每个内数组给出同一路径从 1 开始的跳变步号，空数组表示全程不变。`edges` 各项为 [子节点, 原节点, 可达父子状态对]，各边边际不能任意组合。`masking[hard|joint]` 用原编码，每次遮掉一个有值单位。`score / optima` 为遮前结果，`changes` 只列有影响的遮盖。

## G30 取样条件

```js
const c = g30.cases[0] // i10-n12952 对 z24-2292368346099ab7
const main = c.weights.raw.row
const dropped = c.withdrawals.find(x => x.tip === 10990) // missing
const material = g30.tips["10990"] // tbm025902
const windows = c.coverage.z24
```

- `cases` 是四项同单位、近邻交集 C 的主比较。`node / branch / test / id` 依次为候选、发表对手、旧题、本次可见材料问题。`arms.x/z/y/d` 分别列共同、候选独有、对手独有、外侧的 Kew 末端号，主比较的 d 是 C。数字用 `tips[号]` 查 `label / record / s1_row / kew_row`。`impact[node][working|strict]` 只说这次额外约束下是否保留。40 项合格 `plan` 按 `id` 共用 14 道问题，主比较以外的数据查 `controls[id]`。错误投影 D114 已排除。
- `weights[source][row|quartet]` 按可测行或四叶等权。原始作者行 `raw`、收缩 `lt10`、作者两份汇总树 `astral / raxml`、对照 `kew / z24` 和同位点共同材料 `kew_paired / z24_paired` 各自独立列示。汇总树各只是一棵，四叶等权不能解释成树的重复。`possible / missing / usable / instances` 为总数、缺测数、可测数、四叶与行的实见组合数。未解 `unresolved` 参与分母。撤一最低比例为各方向 `*_low`，至少两项且撤一仍严格过半才判 `xz` 候选、`xy` 对手或 `yz` 第三关系。`mixed / single / missing` 表示未决、单项、缺测。
- `coverage[kew|z24]` 的 `matched / same_loci / extra / native` 分别为共同材料、同编号放宽材料、额外编号、该面全部。`leaves / loci` 分别为放宽材料、增加编号造成的比例差。作者原行没有和另外两研究按行序配对。
- 主比较 `raw_rows` 每项 [作者行号, x数, z数, y数, d数, xz, xy, yz, 未解]，任一区大小为零即缺测。`quartets` 每项 [X号, Z号, Y号, D号, xz, xy, yz, 未解]，后四项之和为该四叶有值行数。`withdrawals` 是逐材料撤样后的原行等权值，`side=d` 即 C。四项共用含 10990 的同一批 25 行，均在去掉它后失测，另两项去掉唯一外侧的 11045 也失测。失测不给出反向票，四项不能作为四次独立复现。
