# G104 · BYQM 只有一项公开运行，能确认两个版本的组装输入相同吗

2026-12-29 UTC · g20261229.104 · [方案](../../docs/research/230-marine-byqm-protocol.md) · [来源定位](results/sources.tsv) · [查询计数](results/reports.tsv) · [六条材料](results/samples.tsv)

**目前能核对到同一登记样本及一个公开运行。未能确认 Kew 2.1、3.0 两次采用的转录本版本、全部输入运行或处理文件完全相同。** [G101](../g101/README.md) 的 BYQM 保留来源代码层级，没有升级到完整运行号对照。

## 直接对应与空缺

1. [OneKP 2019](https://doi.org/10.1038/s41586-019-1693-2) 的[补表](https://pmc-oa-opendata.s3.amazonaws.com/PMC6872490.1/41586_2019_1693_MOESM3_ESM.xlsx)第 498 行 B 为 BYQM，E 为 ERS1829767。虽然列名笼统写作登录号，这个号在 [ENA](https://www.ebi.ac.uk/ena/browser/view/ERS1829767) 是样本，别名 BYQM，主号 SAMEA104170749，来源说明含 WB2/WB30。它与 [G95](../g95/README.md) 的 8537 号不能互换。来源说明本身不保证有可查的实体馆藏条码。
2. [实验 ERX2099762](https://www.ebi.ac.uk/ena/browser/view/ERX2099762) 与[运行 ERR2040705](https://www.ebi.ac.uk/ena/browser/view/ERR2040705) 的定位见 [G89](../g89/README.md)。运行元数据的两份文件名均带 BYQM。按样本别名、样本两号、实验号分别查 ENA，四次都只返回此运行。其 [PRJEB21674](https://www.ebi.ac.uk/ena/browser/view/PRJEB21674) 查询也只有这一项匹配。只查登记，未下载读段。
3. [Carpenter 等 2019](https://doi.org/10.1093/gigascience/giz126) 说明项目用四字母代码区分样本，文中给出的 PRJEB4922 查询没有命中 BYQM。[原始数据说明](https://doi.org/10.5524/100627)和[修订记录](https://doi.org/10.5524/100910)的 DataCite 元数据另列出多个项目，含 PRJEB21674。核了其中 PRJEB4921、PRJEB8056、PRJEB21674、PRJNA163187、SRP012845 及上述 PRJEB4922。后者和 PRJEB4921 的 91 项内容相同，不能相加。10 次查询按完整运行号去重为 1,359 条，BYQM 对应同一项。这只是当前 ENA 对所列标识的返回范围。未从 GigaDB 页面或原镜像取得可核到实际使用文件的逐转录本输入表，不能断言原档无此资料。
4. 补表 D 乘十亿取最近整数为 2,243,833,740，与该运行 base_count 一致。在 PRJEB21674 的 1,179 项中，这个值出现一次，但其他值有重复。在代码和单一 ERS 样本号完全相等的 948 行对照中，947 行换算后完全相等，另 1 行为第 1148 行 RBYC，相差 180，未推断原因。这里只核该项目与原表严格交集，未拆分多样本号或按近似名称连接。六条本题范围内有五条可作同样核对，第 497 行 Spipo_v2 没有相应样本号。样本号不同于碱基量，后者不能作为唯一身份。
5. 补表 F 对 BYQM 记有 27,682 个组装转录本。Kew [2.1](https://sftp.kew.org/pub/paftol/releases/2.1/sequence_manifest.txt)与 [3.0](https://sftp.kew.org/pub/paftol/releases/3.0/sequence_manifest.txt)各有一个 BYQM，登记类别为 Transcript。[邱园资料来源说明](https://treeoflife.kew.org/data-sources)同时列有已组装和未组装的 OneKP 资料。所查清单没有给出 BYQM 输入文件版本、摘要或与 F 对应的完整运行列表。样本别名、碱基量和项目来源不能证明下游究竟用了哪个文件。

## 既有结果与新增部分

[G59](../g59/README.md) 已比较使用 BYQM 的 x2 与 x3。按相同编号和 R 参照，从 [G101](../g101/results/calls.tsv) 取出 e=8086 的 1,412 个潜在格，旧表的缺档、缺叶均对应新逐票表的空值。逐格一致。37 号、135 道共同四叶、4 道改变与同为 143/148 的 C 均值属于同一结果。G101 新增的 41 号 148 道完整运行对照使用的是 ERR4179985，另有 36 号 131 个同时具备两份 e 的联合面板。三种范围不能累加为独立支持。

## 复核

```sh
python3 -ISB study/g104/verify.py
python3 -ISB study/g104/verify.py --originals "$G104"
python3 -SB -m unittest tests.test_marine_byqm
```

第一、三项核公开对应和 G59 旧票。第二项按 sources.tsv 的 file 名将补表、两份 Kew 登记、两份 ENA XML 和十次登记表响应放在同一目录。默认核摘要及选定字段，live 返回顺序变化时可加 --allow-updates，仍会核选定字段。本次 15 项通过。OneKP 与 Kew 资料按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 重新连接标识和汇总，另见 [Baker 等](https://doi.org/10.1093/sysbio/syab035)、[EMBL-EBI 条款](https://www.ebi.ac.uk/about/terms-of-use/)。没有再分发上游工作簿、完整项目清单或原始文件。
