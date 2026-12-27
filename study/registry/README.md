# 同一批原始记录下，两版取样如何对照

本目录补足 G20–G22 的取样和历史分组。用 30,770 条发表末端复原两版各八套分类，再核扩展版的两层共同分支。保留完整标识和全部实际成员，省去学名、名录属性和枝长。它们不参与这里的判断。研究证据可从[原研究及署名](../../NOTICE.md)、[数字树来源](../topologies/README.md)、[登记凭证复查](../voucher2/README.md)追溯。

| 口径 | 原登记 previous | 扩展登记 expanded |
|---|---:|---:|
| 四项研究来源记录 | 30,770 | 30,770 |
| 含 Kew 记录的单位 | 20,475 | 20,475 |
| 没有 Kew 记录的补充单位 | 2,254 | 1,531 |
| 总单位数 | 22,729 | 22,006 |
| 联合拟合 joint 非根内部组 | 7,149 | 7,610 |
| 另一登记同模型也显示完整成员 | 7,066 | 7,066 |
| 切开另一登记单位 | 72 | 0 |
| 成员可表达、树上未显示且相容 | 11 | 538 |
| 成员可表达、与树上已有组交叉 | 0 | 6 |

每一列后三行都从该列出发查另一列。改用扩展登记可能同时有合并和拆分。单位数减少并不表示取样减少，或所有对应都已得到实体标本核准。[八个条件的对照](results/summary.json) · [85,419 条双向映射](results/comparisons.tsv.gz)

## 两个容易混淆的结果

旧联合分组 `tbg9f8b819266e52e639995` 只含 `tbm031522` 与 `tbm031523`。扩展登记把后一条与 `tbm003815` 并入 `tbu815a43a589417fb3a7ec`。任何包含这个单位的组至少多一条原始记录。保留整个单位和精确复原旧成员无法同时满足。原组在新分区上的状态是 `split_unit`。

旧组 `tbg2b7a1e5b8862aa41a4a1` 的两份材料仍各为独立单位。在扩展联合树中，二者的最近共同祖先还含 2,334 个单位。它们可以由细化一个多分叉而单独成组，树上尚未这样分。这是 `compatible`，也没有直接支持把它们加在一起。

`tbg21e38196eac0d33512b5` 与 `tbgbc486f0323d6762204b2` 在扩展版 `tested` 都存在。只看 Kew 成员时二者相同。展开全部来源记录后，它们相差 `tbm001784`。一个锚点组不能自动等同某一个全材料组。

## 复算

仅需 Python 标准库。前两条重建 18 棵树与上述全部历史映射。后几条展示冲突、相容、取样变化和导出。省略 `--view` 可对照全部树。查询 `tbg` 加 `--members` 展开成员。导出的 Newick 使用单位 ID 和全成员分组 ID，不规定子支顺序。

```sh
python3 -B -m tibo.registry --verify
python3 -IB tools/registry_comparison.py
python3 -B -m tibo.registry tbg9f8b819266e52e639995 --view expanded_joint
python3 -B -m tibo.registry tbg2b7a1e5b8862aa41a4a1 --view expanded_joint
python3 -B -m tibo.registry k4-s04369
python3 -B -m tibo.registry --view expanded_tested > tested.nwk
```

[取样表](inputs/records.tsv.gz)按 `record` 定位，`sample` 是来源树上的末端，`study` 标记研究。`previous` 与 `expanded` 分别按较早来源键与扩展登记键建立单位。一个单位至多有每研究一条原记录。原键、完整集合、交集及竞争对象各有不同条件。扩展政策的按键复算见[凭证研究](../voucher2/README.md)。三条 *Chimonanthus salicifolius* 的范围修订属[后续方案](../../docs/research/150-voucher-scope.md)，不能回写这两个分区。

[分组表](inputs/clades.tsv.gz)中 8,843 个不同非根内部分组以 `tbg` 标识，`views` 列出所有适用树。`records` 是排序后记录号的十进制后缀，以逗号分隔。例 1 指 `tbm000001`。记录号不连续，不能拿它当数字树叶序。`tbu` 与 `tbg` 分别取单位及组内原记录号排序后以空字节连接的 SHA-256 前 20 个十六进制字符，加相应前缀。程序还逐项核对成员。跨树检查用实际集合，成员相同也不要求上级相同。

`extent` 为发表核树不同处理的共同分支。其他七种条件从 Kew 锚点加入补充材料，分别为独立位置范围、稳定纯补入组、来源相容、共边、撤回一项多来源信息、相容性及共边合用、联合拟合。`expanded_stable` 取两版各八棵树中原记录集合均一致的 2,952 组。`expanded_tested` 要求其中 Kew 部分还通过早期 G22 两项筛选，得到 1,011 组。各层复用数据，不能计为重复采样。模型编号见[全材料方案](../../docs/research/149-anchor-extensions.md)。

[输入来源](inputs/sources.tsv)与[公开表的摘要](inputs/manifest.json)均按解压后的字节。完整研究环境可运行 `python3 -IB tools/export_registry.py` 逐条重取两份登记和 18 棵历史树。仓库小表可重建其成员与唯一的层次结构，不足以从更早的原始材料重做全部拟合。原研究使用的登记与历史模型按原版单独保留。
