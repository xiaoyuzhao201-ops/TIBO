# Chen 91 端核物种树对照

2026-12-27 UTC。[有根 Newick](chen91.nwk)只含原记录号和嵌套关系，1,091 字节。它从作者归档的 **ASTRAL 汇总树**独立转换，和 TIBO 原、扩展两套登记的单独 Chen 对照逐枝相同。共 91 叶、90 个内部后代集合，含内群冠节点。没有附带枝长、支持、生态标签或新的祖先复原。

## 直接使用

先以 [公开登记表](../registry/inputs/records.tsv.gz) 的 `study=chen` 取 91 条记录。树叶就是 `record`，即 `tbm` 编号。取 `sample` 去掉 `c22-` 前缀，按完整样本码连接 [Chen 等 2022 补充包](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/msac079_supplementary_data.zip) 中 `Supplementary Tables S1-8.xlsx` 的 S1 D 列，91 项均唯一。补表还有别的样本，不能直接用全部行。若做单独 Chen 对照，须**先限定这 91 条来源记录**，再取各自所属单位。把其他研究在同单位上的转用标签一并带入，会改变证据范围。

例如 `tbm014191` 连接 `c22-potaocta`。该叶在两套登记中所用单位不同，原因是扩展登记将其与另一项研究的 `tbm014977` 合并。其余 90 叶的单位号未变。每版从 Chen 样本到单位仍为一一对应。名称不参与连接，重复的物种名不会压成一个叶。图 2 第 63 端与 S1 第 42 行的 *Aponogeton* 种名疑点仍保留，匹配成功不能解决鉴定问题。

## 树从哪里来

Ling-Yun Chen、Diego F. Morales-Briones、Michael L. Moody、Chien-Hsun Huang、Jinming Chen、Qing-Feng Wang、Bei Lu、Guang-Wan Hu 与 Fan Liu，[Figshare 16967767 第 9 版，2025](https://doi.org/10.6084/m9.figshare.16967767.v9)。[版本 DOI 权利字段](https://api.datacite.org/dois/10.6084/m9.figshare.16967767.v9) 本次核到 `cc-by-4.0`，[Figshare 文件清单](https://api.figshare.com/v2/articles/16967767/versions/9) 的许可子字段为空。数值树依据上述明确版本记录按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 注明来源及处理。原创核对程序依仓库 MIT。

- 归档文件号 31388767 内的纯树成员 `2_MO_alignment_trees/MO_1005genes_astral_speciestree`，SHA-256 为 `9615ba8f719de57f08604e4a92bfc4cb717ff50ec9b7153d51d39d681b50d1bb`。本次使用已单存的这个成员，未重取外包。原始样本码另见[独立标签表 31387714](https://ndownloader.figshare.com/files/31387714)。
- 树文件从 `tofi16023` 与其余叶相分处起写。按每条边的分割定向，要求 `acoramer`、`atri291`、`austscan`、`nympcolor` 四个外群都在同侧。取相反一侧中至少含两叶的集合。保留全部 91 个内群叶形成的冠节点，共 90 组。改用 `tbm` 标识，按子支内最小标识排列，删去数值和外群。文件 SHA-256 为 `4cf618a1b9ee18edf6e9e0207eb545aae5fa25b252021e772b782cc342c0f54e`。
- [论文](https://doi.org/10.1093/molbev/msac079)图 2 对应 1,005 棵核基因树的 ASTRAL 汇总，图 1 的拼接树在 *Potamogeton octandrus* 位置上有别。本文取前者。本地另用旧图转录程序按[原 PDF 第 5 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC9070837.1/PMC9070837.1.pdf#page=5)和已有图端与 S1 的对应重读，90 个集合完全相同。图与归档描述同一分析。正文及附件按论文 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 处理，原图、工作簿和逐项生活型不随此树分发。
- [站点原树表](../../site/data/chen.json.gz)每行的前三列为从 0 起的父行索引、节点 ID 和末端样本，根父索引为 −1。拓扑可互核。**支持值不能混用。** 旧图转录对节点 `c22-node-36-43` 和 `c22-node-39-41` 分别记 0.5 和空白，归档 ASTRAL 相应边为 1 和 0.5。这里不据差异判定原因，不改变旧表。上述比对均只核分支成员。

## 哪些树能重现这项对照

计数只比较各树限制到这 91 个 Chen 原记录后的后代集合。去掉不足两叶的组、合并重复投影、纳入冠节点。下面“另有”指该投影中不在作者树上的分组。

| 输入 | 内部组 | 与作者树共有 | 作者组缺少 | 另有 |
|---|---:|---:|---:|---:|
| 两版各自的单独 Chen 对照 | 90 | 90 | 0 | 0 |
| 两版各四套 exact 约束中的 Chen 来源 | 82 | 82 | 8 | 0 |
| 两版各四个联合终点的 Chen 投影 | 90 | 82 | 8 | 8 |
| 18 棵全材料历史树限制到 Chen | 4–57 | 4–57 | 33–86 | 0 |

**exact 修饰材料对应。** 四份来源为 Kew 4.0、Zuntini 等 2024、Chen、OneKP。两项研究先要求非空标识交集且两端唯一，再要求完整登记键集合相同。多研究同组须两两相连且每研究至多一条。`prior` 从已筛过的 Kew 登记骨架出发，`simultaneous` 从 Kew 的 q1 > 0.5 候选出发。`screen` 对另三项分别用 Z24 的 q1 > 0.5、Chen 旧图表的 LPP ≥ 0.95 和 OneKP 的 lpp_percent ≥ 95。`raw` 对另三项保留原解析。按共同材料比较各对来源，收起产生交叉的相应边。每套余下四份约束可以允许多棵相容细化树。这里表中的 82 只计其中 Chen 这一份。

**联合终点来自同一次拟合的各研究投影。** 固定 Kew 位点推断的锚点关系，以正、逆序初始化，分别用合并、平衡权重，形成四个终点。再按各研究所含材料把终点投影到来源面板。此处应区分终点、各面板投影和可显示这些投影的全部相容树。八个 exact 投影按 raw 和 screen 分为两个不同集合，八个终点投影按 pooled 和 balanced 也分为两个不同集合。它们共有的作者分组为 79 个。相同的 82 这一数量不表明缺少同一批边。

[18 棵历史树](../registry/README.md)是两种登记各八套全材料分组，另有扩展登记的 stable、tested 两层。公开表逐树核到 strict、stable、tested 各 4 组，conditional 17 组，compatible 与 joint 各 45 组，extent 53 组，bundled、combined 与 guarded 各 57 组。每一组在原 Chen 树中都能找到。它们保留的分组均不足以唯一确定原树。这个对照只核拓扑，不把取样范围不同或分叉被收起解释成生态差异。

## 复核

[verify.py](verify.py) 只用 Python 标准库，不联网。从仓库根目录运行。将 `d` 设为本目录。第一条只依赖公开 Git 文件。第二条核 S1 D 列，传入解包工作簿也可以。可附加 `--locators` 指向生态输入的 `locators.tsv` 再核原表行号。第三条用作者纯树重建并核对，可另加 `--emit` 指定不存在的新文件。末条需本地完整研究档。

```sh
d=study/marine_ready
python3 -IB "$d/verify.py"
python3 -IB "$d/verify.py" --chen /path/to/msac079_supplementary_data.zip
python3 -IB "$d/verify.py" --source /path/to/MO_1005genes_astral_speciestree
python3 -IB "$d/verify.py" --local
```

完整档检查 `data/genetic/chen.tsv.gz` 以及 `data/marine/g10/`、`data/registrations/marine/` 下各九份 `profile.tsv`。脚本不读生活型列或事件输出。资料版的转录、原树核验和模型定义另见本地第 16、49、54、70、130、132、144 号研究记录。
