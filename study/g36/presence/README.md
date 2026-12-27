# Kew 旧版逐树末端与 G34 材料交集

[程序](check.py)只保留末端字符串及出现次数，未重建任何树内关系。旧版 1.1 和 2.1 分别简写为 1、2。134 同时要求 1.1、3.0、4.0 具有同一编号和四份完全相同的材料，另两组类推。

| 资料版 | 共有树文件的编号 | 有覆盖的问题 | 可测的问题与编号组合 | 逐题四叶次数 | 同编号内按无序四份去重 |
|---|---:|---:|---:|---:|---:|
| 134 | 347 | 5 | 444 | 1,533,686 | 1,251,199 |
| 234 | 351 | 43 | 7,282 | 19,066,993,073 | 4,872,191,609 |
| 1234 | 346 | 3 | 57 | 844,947 | 566,119 |

## 登记与拒绝

先扫描旧版整张登记表中的运行号，组合或重复占用也计入。总树末端按完整单运行与登记逐项对应，重新校验 `accepted.tsv.gz` 的版本、资料行号、运行、G10 原号及总树完整标签摘要。逐位点要求下划线后的末段是未加附缀的唯一完整运行，同一运行在整棵树中也只能出现一次。名称用于检查拼写差异，不建立对应。叶集摘要是 G10 原号按数值升序排列、以半角逗号连接后计算的 SHA-256，无空格及换行，空集取空字节串。

[逐树统计](trees.tsv.gz)和[合计](summary.tsv)按叶次计。1.1 保留 421,244 个叶次，有 1,564 份至少出现一次。2.1 保留 1,727,149 个叶次，6,099 份均至少出现一次。可凭唯一运行追到总树的标签中，未见名称字段改变。`rename_any` 对应全部这类运行，`rename_pair` 限接入的运行。[名称差异表](renamed.tsv.gz)仅有表头。

[拒绝明细](refused.tsv.gz)按版本、原因、运行号、完整末端摘要和同树副本数归并，保留所有编号。`nonrun` 缺运行，`affix` 缺完整末段或有附缀，`multi` 一叶多个运行。先查全表占用，再查单树占用，依次标作 `registry_absent`、`registry_reused`、`tree_reused`。其后检查总树和登记类型，最后 `not_paired` 表示未进入既有配对。2.1 的 ERR4009281 和 ERR4180132 在整张登记表均重复，分别在 313 和 233 棵树中各出现两次。1,092 个叶次计在 `registry_reused`，未重复计入 `tree_reused`。

- [逐材料在场情况](absence.tsv.gz)的 `missing` 表示文件存在而未见该完整运行，`rejected` 表示见到运行但未通过。1.1 的 14365、ERR4180162 虽通过总树，347 棵位点树都找不到该运行。326 棵有仅写 *Roussea simplex* 等名称信息的末端。2.1 则有 330 棵保留该运行。
- [末端与总树字面不符的标签](unmatched.tsv)还包括 1.1 里 314 棵只到 *Tiganophyton karense* 名称的末端，其总树同前缀的后缀是 `unknown`。2.1 另有 11 个纯数字标签。无一据此补配。表内 `same_prefix_suffix` 仅为事后字面核查。
- 1.1 的 [6514 文件](https://sftp.kew.org/pub/paftol/releases/1.1/tree/gene/6514.tree)有 619 个末端。对照[旧登记](empty.tsv)，561 个为 Transcript，58 个为 Genome，无合格单运行。134 和 1234 在此编号的叶集为空，234 有 523 份。空集、缺文件和缺单侧分别保留。

## 题目范围与计数

在 3.0、4.0 的 353 个编号上先重建 50 题的四区在场数和乘积，逐行核对 G34 的 17,650 行。之后才加入旧版，逐编号给[交集摘要](sets.tsv.gz)、[逐题逐编号结果](visible.tsv.gz)、[逐题合计](totals.tsv)和[总计](joint.tsv)。`no_tree` 为缺文件，对应人数和选择数用 `-`。其他缺区用 X、Z、Y、D 表明，可同时缺多个区。文件齐而选不出四份时选择数为 0。取样统计不揭示哪一个分组更受支持。

[去重表](distinct.tsv)先在同一编号内做并集，再跨编号相加。`with_roles` 保留 X、Z、Y、D 的位置，`without_roles` 忽略位置。程序对每题四区的笛卡尔积，逐项切掉已被之前各题覆盖的组合。忽略位置时对每个已覆盖范围考虑全部 24 种位置排列。四区互斥，同一题中每个无序四份只出现一次。去重后的选择仍共享材料、树和研究流程，不代表独立观察次数。

## 复核

从项目根目录运行，`CHECK` 为本目录，`OLD` 为旧清单及总树目录，`EARLY` 存放按 `1.1-4471.tree` 形式命名的 698 个文件。清单和总树按 `study/hold34/sources.tsv` 命名并核摘要。下载索引为含 `release gene bytes sha256` 列的制表符分隔文件。

```sh
python3 "$CHECK/check.py" --accepted "$REG/accepted.tsv.gz" --old "$OLD" \
  --early "$EARLY" --manifest "$DOWNLOAD" --trees TIBO-numeric-trees-r1/data
```

默认只核查。另存结果可用 `--write --out DIRECTORY`。资料取自 Kew PAFTOL [1.1](https://sftp.kew.org/pub/paftol/releases/1.1/)、[2.1](https://sftp.kew.org/pub/paftol/releases/2.1/)、[3.0](https://sftp.kew.org/pub/paftol/releases/3.0/)和[4.0](https://sftp.kew.org/pub/paftol/releases/4.0/)，见 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)及 [Kew 资料许可](https://treeoflife.kew.org/data-access)。按 CC BY 4.0 重新统计、重编码。自写程序沿用 MIT。
