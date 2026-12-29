# G33、G34、G36 网页查询

`tools/export_site.py` 已集成下面的导出步骤，可在仓根使用 `--public` 重算。七个文件均由已发布的研究表生成，不访问外部服务。完整站点构建最后仍按旧规则生成校验清单。

```python
from tools.export_kew_profiles import export as kew_profiles

for stem, payload in kew_profiles().items():
    emit(out, stem, payload)
```

浏览器从现有 `site/js/lib.js` 引入 `file`。以柳叶菜科一题为例。主索引、分区、精细比例和逐位点整数可分别按需加载。

```js
const a = await file("kew33")
const node = "i10-n20653"
const id = a.nodes[node].cases.find(c => c.published.includes("r3-n07396")).a
const question = a.tests[id]                    // .nodes 可反查 G10
const detail = (await file("kew33-detail")).tests[id]
const left = {...question.panels.M.left, ...detail.panels.M.left}
const b = (await file("kew34")).tests[id]       // actual_count=55, choices=89
const first = b.first                          // gene="5271", records.x="tbm021712"
const c = (await file("kew36")).tests[id]
const w = c.windows["1234"]                    // status="lost", choices=45
const firstRow = (await file("kew36-loci")).tests[id]["1234"][first.gene]
// [15,1,1,1,"BBBA:15"]
```

各主索引 `sources` 内文档路径相对于仓库根，`tables` 键相对于 `study/`，摘要为解压字节的 SHA-256。每个 JSON 标注所属版本。空值用 `null`。原表标记为整数 0/1。比例为基于归档十进制值的显示数，使用已存判读，勿在网页用舍入比例重新投票。每个位点先按实见四叶归一，未解留在分母，再按可测位点等权。至少两个可测位点且任撤一个仍严格过半才给方向。无票 `missing`、单项 `single`、未决 `mixed` 和反向分列。共同材料及相同问题多次出现不能累加成独立研究。

## G33

- `kew33.nodes[G10]` 取 444 个现有交叉或既往异议候选。缺键说明不在此明细范围。全部 11,764 组判读另查总表。`retained` 为 38 个严格层异议的节点号数组，节点内同名布尔标记便于查找。18 个获新增支持，20 个 `MN=not_tested` 沿用旧结果。`MN_working / MN_strict` 是分类保留，`g28_working / g28_strict` 是早先对完整登记成员的约束。
- `cases` 共 1,064 条，保留两边投影摘要、原始近邻祖先和 `published` 的全部原枝号。查 `kew33.published[原枝号]` 可回到 3.0 父枝及投影大小。X 为共有，Z 为候选独有，Y 为对手独有。外侧依次有全 D、候选近邻 DA、对手近邻 DB、两近邻交集 C。数量列为 `x,z,y,d,da,db,c`。四项题号依次是 `base,a,b,common`，前三项为主条件，C 只诊断。428 项 C 为空。一个题号可兼任多个角色。`blockers` 列具体阻碍条件。
- `tests[id]` 共 2,837 题，`panels[窗口][left|right]` 提供 `usable,vote,n0,half0,n1,half1`，两半按 `genes` 原序从零编号的奇偶分组。left 是 4.0，right 是 3.0。M 为同号共同可见，N 为各版自有范围，S 为 M 位点放宽材料，E 为 N 其余位点。分类用 M 和 N，主条件任一有稳健 XY、YZ 则 `counter`，全部稳健 XZ 才 `supports`。两版稳健方向不同才 `*_opposed=1`。
- `kew33-detail.tests[id].panels[窗口][面]` 补 `count_xz,xz,min_xz` 等原计数、等权比例和撤一最低比例。未解用 `unresolved`。`effects[面]` 的 MS、SN、MN 表示两范围间的比例变化。`coverage.pattern` 每个原序位点一个字符，M 为共同可测，B 为各自有票却不同叶，K 仅 4.0，Z 仅 3.0，点号均无票。
- `kew33-arms.pairs[数值末端]` 提供两版的原表行、记录号和完整运行集合。`tests[id]` 的 x、z、y 直接列数值号。include 的 d 是选入列表，exclude 的真实外侧是 7,239 对中扣除 x、z、y **及所列 d** 的余集。把各区升序用逗号串起、四串按 X Z Y D 以竖线相连，取 SHA-256 前 20 位十六进制加前缀 `g33-` 可还原题号。

## G34 与 G36

两者都可由 `nodes[G10]` 找题号数组，或直接查 `tests[id]`。共用 50 道题、57 个主条件上下文 `contexts`。每个见证的 x、z、y、d 均为原始材料号，`x_run` 等为运行号，`records` 给出四个 tbm 号。只附四叶诱导树。

- **G34 按 4.0 行、3.0 列。** `counts` 为按 XZ、XY、YZ、U 行优先的 16 格合计。`parts.all / half0 / half1` 为全体与分半。`switched` 是任意已解改向的位点等权比例，`switched_count` 为原始计数。25 项 `M_opposed=1` 才有对应优势方向的直接转向 `actual`、撤一最低 `actual_drop` 及合计 `actual_count`。`first` 是全题首次已解改向，须标 `gene`，不保证是优势方向间的切换。按 `kew34-loci.tests[id][gene]` 可读 [x数,z数,y数,d数,16格…]。任一大小为零说明缺区。
- **G36 按版本从早到晚。** `windows[mode]` 取 134、234、1234、234x、1234x，具体顺序查主索引 `modes[mode].order`。x 为额外撤去 37 个修订运行的对照。`profiles[版本]` 给共同范围内的票和分半，`sensitivity[版本]` 给撤样变化。`M3,M4,M_opposed` 沿用 G34 基线，`k1…k4` 为新范围结果。原先相反的两版在新范围仍相反为 retained，不再相反为 lost，缺测为 missing。非相反基线另有 not_opposed 或 new。`match1,match2` 只在新范围的 3.0 与 4.0 仍相反时比较对应早版。
- 先查 `kew36-loci.missing[mode][gene]` 是否列出缺文件版本，否则查 `tests[id][mode][gene]` 的 [x数,z数,y数,d数,联合格]。联合格为空表示文件在但缺区。非空保留“方向串:次数”，多格以逗号分隔。A/B/C/U 为 XZ/XY/YZ/未解，末两字母分别是 3.0 和 4.0，与 G34 矩阵次序相反。`examples` 仅预定示例有 45 条，`tree1…tree4` 依 1.1、2.1、3.0、4.0 排列。`reuse` 记录题间重用，G36 不改变分类。
