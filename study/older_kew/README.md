# 非禾本科 G34 问题能否找到第三套同材料的树

2026-12-27 UTC · [逐题见证](witnesses.tsv) · [候选排序](priority.tsv) · [缺区](coverage.tsv) · [核验程序](check.py)

**47 题中有 42 题可在 Kew 1.1 或 2.1 找到至少一个与 3.0、4.0 同编号且同四份材料的位点。** 其中包括 [G34](../g34/README.md) 已标记 `M_opposed=1` 的全部 25 题。这里的第三版仍复用 Kew 平台和相同运行。其他团队的已查资料中，尚无一份能同时确证独立取样与原四份材料直接对应。调查只取无序末端和登记，未读取新树的内枝关系、支持度或分组方向。

## 可查范围

保留 G34 除三个禾本科候选 `i10-n05590`、`i10-n05598`、`i10-n07643` 以外的全部问题，共 19 个候选。[排序表](priority.tsv)依次按原有方向相反题数、有旧版覆盖的题数降序，同数按候选号。另列相同候选在 [G33](../g33/README.md) 中不同四区范围的覆盖上限。一个候选有多个相关提问，不能将题数当成独立试验次数。

1. 单看覆盖广度，`i10-n09920` 的 9 题均可在 2.1 找到逐位点见证。其 21 个 G33 范围也都在 2.1 总树四区齐全。若优先已有具体反例，可先看柳叶菜科 `i10-n20653` 的六个位点。
2. [Kew 1.1](https://sftp.kew.org/pub/paftol/releases/1.1/tree/gene/) 和 [Kew 2.1](https://sftp.kew.org/pub/paftol/releases/2.1/tree/gene/) 的汇总树分别覆盖 5、40 题，有 3 题重合。只有 1.1 能覆盖的两题均为 `i10-n38828`，Z 只有 19924，运行 ERR5084289。2.1 登记未出现该号。两个版本都不能覆盖 `i10-n33812` 的 4 题和 `i10-n33324` 的 1 题。不得拼接两个版本的缺区凑齐一题。
3. 从柳叶菜科已知六个位点出发，先核这 12 份旧版树及对应两版数值树。[试查表](pilot.tsv)给出每题与旧版逐一合取时能看到同四份的位点编号。其中 38 题至少有一棵，含 23 题原有 `M_opposed=1`。剩余四个有总树覆盖的范围为 `i10-n21335`、`i10-n02402` 各两题，它们在 [G34 同材料表](../g34/inputs/matched.tsv.gz)中均有 `n>0` 的编号交集仅 5434。再取 [2.1 的 5434](https://sftp.kew.org/pub/paftol/releases/2.1/tree/gene/5434.tree) 确认四题全部有共同材料。这是按可见范围进行的补查。
4. [见证表](witnesses.tsv)每题只列一个例子。前六个位点有覆盖时取编号最小、再取较早的资料版，否则列补查的 5434。每区取共同合资格者中最小的 G10 原号，另列运行号和全区可见数。只核了 13 棵旧版逐基因树，不能据此估计全部位点的可测率、判断稳定性或指定裁决方向。

## 柳叶菜科六个位点

原问题为 `g33-e951c44c1b2590d269b8`。[共同范围](joint.tsv)中 Z、Y、D 分别只有 6798、6794、6791。X 共 15 份。每一行都先取所有指定版本可见的材料交集，再数可选四叶。

| 同时要求在场的版本 | 5271 | 5791 | 6003 | 6780 | 7028 | 7336 | 四叶合计 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3.0、4.0 | 15 | 14 | 15 | 15 | 15 | 15 | 89 |
| 加 1.1 | 15 | 14 | 15 | 0 | 15 | 0 | 59 |
| 加 2.1 | 15 | 0 | 15 | 15 | 15 | 15 | 75 |
| 四版全取 | 15 | 0 | 15 | 0 | 15 | 0 | 45 |

1.1 的 6780、7336 均缺 Z，2.1 的 5791 缺 D。表中 0 表示四叶无法组成。[逐版在场号](observed.tsv)保留缺侧时尚在的材料。三版合取与四版合取的位点组成有系统差别，比较时应固定版本交集。

[四版标记清单](markers.tsv)按 `Gene_ID` 对应。1.1 的 6780 和 7028 有树，示例登记仍为空值符号。2.1、3.0 的上述六个示例记录号相同，4.0 的六个均有变化。示例变化不能证明分析对象改变，同编号也不能证明保留的片段和拷贝相同。[文件核验](files.tsv)显示 1.1 的 353 行 `In_tree` 全为 Y，但[版本说明](https://sftp.kew.org/pub/paftol/releases/1.1/kew_tree_of_life_release_notes_1.1.txt)和公开目录均指向实际的 347 个。2.1 的清单和[版本说明](https://sftp.kew.org/pub/paftol/releases/2.1/kew_tree_of_life_release_notes_2.1.txt)对应 351 个。

## 其他研究能提供什么

- **茜草科**。[Thureborn 等 2022](https://doi.org/10.3389/fpls.2022.967456)的[附表 1](https://doi.org/10.3389/fpls.2022.967456.s007) M 列有 132 个不重复运行。[PRJEB53647](https://www.ebi.ac.uk/ena/browser/view/PRJEB53647) 的 101 个全在表内，均未命中 G33。另 31 个中恰有 22 个命中，全部也在 Kew 1.1。两题 `i10-n38828` 的材料上限分别为 X/Z/Y/D 各 4/1/1/16 和 4/1/1/6。第 126 行 ERR5084289 和第 31 行 ERR9883494 都有 *Mycetia* 标签，只有前者对应 19924。[逐行索引](rubio.tsv)保留此反例。[Dryad 版本 192982](https://datadryad.org/api/v2/versions/192982/files) 未列可单取的核树文件。材料表只能给出上限。
- **龙胆目**。[Antonelli 等 2021](https://doi.org/10.1002/ajb2.1697) 的 [Zenodo 6555898](https://doi.org/10.5281/zenodo.6555898) 第 3、5 包分别有核 ASTRAL 和 ML 树。两树的 138 个 PAFTOL 末端集合一致。按作者数字键查 [PRJEB35285](https://www.ebi.ac.uk/ena/browser/view/PRJEB35285) 的 `sample_alias`，严格保留前导零，70 个别名有一个运行，6 个有两个，62 个未对上。[其中 48 个](gentian.tsv)的唯一运行可接入 G33，没有任何一题四区齐全。仅查了该项目，未据未匹配项推断真实缺样。未取大型逐基因包。
- **柳叶菜科另一队列**。[Overson 等 2023](https://doi.org/10.1186/s12862-023-02151-9) 的[附表 1](https://doi.org/10.6084/m9.figshare.26641345.v1) 有 168 行，138 个单独的 BioSample，其中 136 个在 [PRJNA544074](https://www.ebi.ac.uk/ena/browser/view/PRJNA544074) 查询中可定位。另有 24 个空栏和 6 个写成项目号 SRP321205 的栏位。项目的 189 个运行没有命中 G33，未找到与[三份单一侧材料](../hold34/onagraceae.tsv)相同的 BioSample。[定位表](onagraceae.tsv)第 62、66 行与 6798、6791 各有相同物种名，登记号不同。相应凭证栏未见 K001275303 或 2519、NH0132060-0 或 2245。第 57 行的 *Fuchsia* 凭证栏为空。号码字面未命中不能排除同一采集的其他记录。没有用同名或属名确定对应，未获得可核验数值树。
- **鸭跖草目**。[原研究](https://doi.org/10.1002/ajb2.1698) 的 [Zenodo 4835886](https://doi.org/10.5281/zenodo.4835886) 仅列混合归档，未取得单独的已发表核树。未下载混合包，未按名录补配。

## 复算和许可

从仓库根目录运行。第一条复核覆盖、逐题见证、六个位点交集及配对摘记。第二条另从[来源清单](sources.tsv)的 32 份本地原件提取。按首列文件名保存到 `SOURCES`，解压 [G24 数值树包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)。程序只用 Python 标准库，核对原件 SHA-256，动态登记和目录若已更新，需另查差异。

```sh
python3 study/older_kew/check.py
python3 study/older_kew/check.py --archive SOURCES --trees TIBO-numeric-trees-r1/data
```

[四区矩阵](../g33/inputs/matrix.tsv.gz)和 [7,239 对运行](../kew3_pair/pairs.tsv.gz)固定。旧版先在整张登记表中统计每个运行号，组合号也计占用，再要求完整单运行和总树末端逐一唯一。逐位点仍须在该树中唯一。[在场集合](masks.tsv)按这 7,239 对的 `left` 原号升序排列，十六进制最低一位对应排序后第一项。这里只公开登记事实、取样索引和覆盖统计。

英国皇家植物园邱园 [PAFTOL 资料](https://treeoflife.kew.org/data-access)参见 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。Kew、两份 Zenodo 及茜草科附表按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标注，柳叶菜科附表条目标示 CC BY + CC0。以上仅摘录、重编码或统计。ENA 见 [INSDC 公开登记原则](https://www.ebi.ac.uk/training/online/courses/ena-quick-tour/get-help-and-support-on-ena/)。没有随附作者原表、原树或个人信息。自写程序使用项目 MIT 许可。
