# G32 · 换一份 Maundia 取样会改变分组吗

2026-12-27 UTC　`g20261227.32` ｜ [先行方案](../../docs/research/155-maundia.md) · [登记和凭证](../maundia/README.md) · [原始范围](../pair_scope/README.md) · [逐项结果](results/conditional.tsv) · [近邻独立复算](independent/README.md) · [全外侧与跨版](broad/README.md) · [下载](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.32)

**在同一棵逐基因树上固定三份参照，换样能改变某些四叶的方向，两项分组的最终判读都没变。** 含 *Maundia* 的 25 份材料所在分组 `i10-n00092` 在两种取样下都得到支持。其内部不含 *Maundia* 的 24 份材料能否单独聚在一起（`i10-n00094`）仍未决。G31 原有两层都保留前者，收起后者。两者可同时成立。本次增补材料敏感性证据，不改变原分组或替换登记。

## 为什么要换这两份

Kew 4.0、Zuntini 等及 Chen 等研究中三条 *Maundia triglochinoides* 记录都指向 `SRR18139173`（以下 S），不能作为三次独立取样。Kew 3.0 还收录了有馆藏号 `K001275069` 的 `ERR4180185`（以下 E）。这两份有不同的运行号和标本记录情况。不能借另一份替它补凭证。

两份都在场的位点只有 66 个。以 G10 既有树为参照，序号沿用[原骨架](../g27/g23/inputs/scaffold.tsv.gz)的 `left`。[7,239 个精确配对](../kew3_pair/README.md)给出跨版对应。每行以可见材料作全部选择，每次只换焦点，三个参照不动。原分组是 AB｜CD，另两方向是 AC｜BD、AD｜BC。多叉不能分辨时记 U，留在分母。

| 问题 | A | B | C | 近 D | S 的 AB | E 的 AB | 换样有变的位点 |
|---|---|---|---|---|---:|---:|---:|
| 00092 | 焦点 | 44–67 | 37–42 | 36 | 61.09% | 60.58% | 3 / 66 |
| 00094 | 44–53 | 54–67 | 焦点 | 37–42 | 43.09% | 42.83% | 1 / 66 |

这里每个位点等权。同一位点中未出现的材料不参与四叶，缺区的位点不当作反对。00092 任撤一个位点的最低 AB 比例分别为 60.49% 和 59.97%，原序奇偶分半也都通过。00094 其他方向也未稳健过半。[单独可见的位点](results/focus.tsv)另列。仅 E 在场的两行都缺参照，不能说有两次额外检验。单看总树，两题两份均全部 AB，不能替代逐位点证据。

## 变化在哪些位点

[逐行转移表](results/swaps.tsv.gz)按第一次方向为行、第二次为列，`AB_U` 表示从有解 AB 转成未解。`changed` 包括进出未解和已解改向，`switched` 只计已解改向。下表是两项近 D 主比较全部发生改变的位点，分母是带位点的三元组。

| 原分组 | 位点 | S → E | 改变数 |
|---|---|---|---:|
| 00092 | 5945 | AB → U | 10 |
| 00092 | 6883 | AC → AD | 18 |
| 00092 | 7067 | U → AB | 16 |
| 00094 | 6366 | AB → AC、AC → AD | 8、40 |

00092 合计改变 44 / 1,495，00094 为 48 / 3,423。先按位点归一化再平均，改变比例分别为 3.43% 和 1.52%。只看 AB 的净变化会漏掉 AC 和 AD 的互换。改用一切合格的外侧，AB 比例变为 57.04%、54.90% 和 38.61%、41.48%，两题的方向判断仍相同。参照重复出现，观测次数不能视为独立重复。

- **一处临界。** 用 47、38、36（*Halodule pinifolia*、*Cycnogeton multifructus*、*Scheuchzeria palustris*）作固定参照，S 为 29/57，撤一最低恰为 1/2，不能通过。E 为 28/57。它是 00092 的 30 个固定三元组中唯一未决者。00094 的 72 个全未决。[所有固定参照](results/references.tsv.gz)含预定的 35 行和 56 行交集。叶名由[索引](../../site/data/catalog.json.gz)事后读取。
- **权重改变观察值。** 00092 按位点等权，S 的 AB 稍高。按全部三元组直接池化则 S 为 915/1,495，E 为 921/1,495，高低反转。另见[三种权重](independent/weights.tsv)，不按差值大小选择主结论。
- **直接把两份放在一起。** S 和 E 加上所有登记参照无序两叶，共 1,342,051,486 个带位点组合。61 个位点在全部参照对上两焦点同侧，另 5 个兼有分开与未解，分别为 5945、6366、6544、6883、7067。[按位点](results/allpairs.tsv.gz)等权的同侧比例为 95.82%。这只反映给定树和备选参照上的相对位置。用不同参照的[两项双焦点比较](results/dual.tsv)可以不一致。

## 跨版控制与追加检查

固定 S 和近邻，比较 Kew 3.0 → 4.0，只取同位点相同参照。两题均有 60 个可测位点。第一题的 AB 从 57.08% 到 70.22%，仍稳健。第二题从 43.96% 到 46.64%，仍未决。跨版同时改变其他取样和树估计条件，观察到的差异不能直接归因于其中一项。

**追加检查，非预定主判据。** 发现 6366 恰因缺测退出跨版控制后，又把 3.0 的 S → E 限定到同样的 60 个位点、同样的三元组。这样可以逐一查询同一组合的 S3、E3 与 S4。

| 节点 | 两种比较共用的组合 | 同版换样改变数 | 固定 S 跨版改变数 |
|---|---:|---:|---:|
| 00092 | 863 | 33 | 328 |
| 00094 | 1,954 | 0 | 869 |

限定后 00092 的 AB 位点等权比例两面精确相等，仍有 33 个四叶改变。00094 的零只对应这批共同可测组合。6366 及其余缺测不被补入。[逐组合表](results/fixed.tsv.gz)中 `missing4` 的 0 表示缺 S，1–3 表示缺第几个参照，`species` 表示未对总树作跨版对照。`S4` 空格表示没有可比观察，U 才表示树上未解。`S_E_restricted` 是此次追加范围，`S_E_near`、`S_E_all`、`S3_S4_near` 分别是原近邻、全外侧、固定 S 跨版。

## 复查一条观察

先用 Python 3.11 或更高版本的标准库。以下命令从本版仓库根目录执行，不需要下载原始数据。第一个例子查看 5945 上 55、38、36 对应的 AB → U。第二个例子可查到 6366 上 47、55、37 的 AB → AC 和跨版缺测。

```sh
python3 -B -m tibo.maundia i10-n00092 --locus 5945 --reference 55 38 36
python3 -B -m tibo.maundia i10-n00094 --locus 6366 --reference 47 55 37
python3 -B -m tibo.maundia --verify
python3 -IB study/g32/independent/recount.py
python3 -IB study/g32/broad/summarize.py
```

[输入](inputs/regions.tsv)给出位点外的参照范围。以 [Kew 3.0 数值树](../kew3/README.md)为原始输入，将 Kew 4.0 的匹配局部参照投影为同一套 3.0 运行表行号。[主程序](../../tibo/exchange.py)以四点距离和检验分组。第二套程序分别从原件内枝分割、切口和侧枝分区核查。核对 400 张预定转移表和每一项主比较三元组。下载附件是资料与核验表，完整程序见同版仓库。

若要从两版来源重做，请按[数值树说明](../kew3/README.md)放置 3.0 原件，解压 [G24 数值树包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)。本版[数据附件](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.32)的重打包需使用 `g20261227.32` 代码。

```sh
T=TIBO-numeric-trees-r1/data
python3 -B -m tibo.maundia --verify --kew3 3.0 --trees "$T"
python3 -IB study/g32/independent/recount.py --v3 3.0
python3 -IB study/g32/broad/broad.py --kew3 3.0 --kew4 "$T/loci/topologies.tsv.gz"
python3 -IB study/g32/broad/distances.py --kew3 3.0 --kew4 "$T/loci/topologies.tsv.gz"
python3 -IB tools/pack_study.py tools/bundles/TIBO-G32-maundia.sha256 out
```

原始树来自英国皇家植物园邱园 PAFTOL [Kew 3.0](https://sftp.kew.org/pub/paftol/releases/3.0/)、[Kew 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/)，[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。两版资料按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 重编号、剪叶与计数，详见[资料声明](../../NOTICE.md)。
