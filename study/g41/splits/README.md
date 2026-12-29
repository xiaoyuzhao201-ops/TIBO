# G41 · 分开检查树枝收缩和取样变化

2026-12-27 UTC　[方案 164](../../../docs/research/164-panel-sensitivity-protocol.md) · [逐编号比较](comparisons.tsv) · [四叶变化](monotonicity.tsv.gz) · [独立判读](../independent/README.md)

## 先比较树

从 [G24 归档](../../topologies/README.md) 取 [八套固定数字树](sources.jsonl)。每套校验完整清单、原件列表、数值树摘要和顺序。研究内比较标签次序，逐编号核对所有实见叶号，包括四叶问题中没有着色的外部叶。每条无根内部边按不含同一个指定叶号的一侧编码，两侧至少各留两个末端。取样不同时先限制在精确共有叶集，去掉平凡分割并去重。同叶和只删叶两种情形分开判断。

| 起始处理 → 目标处理 | 编号数 | 叶号完全相同 | 起始独有叶次 | 投影后收起分割次数 | 新增分割次数 |
| --- | ---: | ---: | ---: | ---: | ---: |
| z24-raw → z24-contracted | 353 | 353 | 0 | 240,410 | 0 |
| z24-raw → z24-retained | 353 | 9 | 3,563 | 0 | 0 |
| z24-contracted → z24-loci | 353 | 9 | 3,563 | 0 | 0 |
| z24-retained → z24-loci | 353 | 353 | 0 | 239,987 | 0 |
| z24-raw → z24-loci | 353 | 9 | 3,563 | 239,987 | 0 |
| onekp-uncontracted → onekp-loci | 410 | 410 | 0 | 133,919 | 0 |
| chen-loci → chen-contracted | 1,005 | 1,005 | 0 | 6,475 | 0 |

[3,180 组编号比较](summary.json)都符合各自预期。三个 3,563 是同一批被省去的末端出现，跨编号、跨处理不能累加成独立材料。Z24 的处理先后可以从两条路径对照。将原树限制到保留叶，得到 retained 的全部分割。将收缩树做同样限制，得到主树的全部分割。结论只适用于核对过的数值树。

## 再检查四叶计数

逐块重验 [G40](../../g40/independent/ledger.tsv.gz) 和 [G41](../independent/ledger.tsv.gz) 的整数摘要。按同一节点、原题、编号和有登记的单位核查 502,529,480 次成对比较。详见[汇总](checks.json)与[逐编号、逐问题表](monotonicity.tsv.gz)。不同对照共享材料和树，这个数字衡量核查范围。按整棵原树的叶号判定，有 221,530,328 次为同叶处理，其中 65,012,108 次两面都有四叶可测。适用约束未见违例。

- 模式 1 的叶集相同，目标分割为原分割的子集。每个方向 A、B、C 都不能增加。U 增量恰为三方向原数减少量之和。对同叶且同分割的情况另验全部计数相等。
- 模式 2 删叶后分割相同，四区实见数及 A、B、C、U 四个方向均不能增加。模式 3 删叶后还收起分割，四区大小及 A、B、C 不能增加，U 可能增加也可能减少。如果原方向全部仍能实见且各区选择不变，就不能减少 U。模式 0 预留给出现新分割或新增叶的反例，本次未遇到。
- Z24 两条只删叶的路径都少了 160,816 行可用四叶。只删叶使某个编号失去覆盖，可以发生在仍有其他编号可用的同一个问题上。不能把逐编号覆盖减少理解成整项检验都没有数据。

## 未解数下降怎样解释

[事后逐行追查](decreases.tsv)选出 z24-raw 到 z24-loci 的 283 行 U 原数下降，涉及 117 个目标、88 个候选单位、81 个编号。129 行失去四区覆盖，其余 104 行未解比例不变，50 行未解比例反而上升。例如 `i10-n00565`、O、`tbm002020`、5870 的未解数由 21,258 降为 21,255，分母由 35,420 降为 35,395。先限到保留叶，少了 15 个未解四叶。再在同叶树上收起分割，多出 12 个。所有分母与比例比较都使用整数，零分母单列。这些计数变化无法解释上游样本选择或具体生物学成因。

## 重放

需要 Python 3.11 以上、C++17 和小端机器。从仓库根目录执行。T 为 G24 数字树包的 data 目录，C、A 分别为 G40、G41 [原整数](../../../tibo/boundary_counts.py)与[替换整数](../../../tibo/sensitivity_counts.py)所在目录。

```sh
P=study/g41/splits
O=$(mktemp -d)
python3 -IB "$P/audit.py" --trees "$T" --out "$O/topology"
python3 -IB "$P/check.py" --primary "$C" --alternate "$A" --comparisons "$O/topology/comparisons.tsv" --out "$O/quartet"
python3 -IB "$P/witness.py" --primary "$C" --alternate "$A" --monotonicity "$O/quartet/monotonicity.tsv.gz" --out "$O/examples"
python3 -SB -m unittest discover -s tests -p 'test_g41_splits.py' -v
```

[拓扑程序](audit.py)用精确位集。对照程序以[原始索引和数值摘要](check.py)驱动[成对四叶核验](check.cpp)。[见证程序](witness.py)按精确分母追踪发生变化的原材料。程序 MIT，输入依 [NOTICE](../../../NOTICE.md)及[来源与权利记录](../../topologies/README.md)。本次只读归档，以同一资料的不同处理做敏感性检验，没有独立新增的核位点或标本。
