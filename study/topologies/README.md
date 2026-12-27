# 九套数字树的离线核验

2026-12-27。检查只使用已保存的树与公开的末端次序。重算对象为各树的分叉关系。第三方数据各有来源与许可，TIBO 软件的 MIT 许可只适用于原创软件及其软件文档。数字转换和后续分组决策由 TIBO 完成。

## 只用数字树执行统计复算

在[研究版 G24](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)下载 `TIBO-numeric-trees-r1.zip` 和同名 `.sha256`，与项目根目录保持一致。下列步骤仅需 Python 标准库、C++17 编译器和仓库中的公开资料。从全新副本开始，避免覆盖已有的资料目录。

```sh
shasum -a 256 -c TIBO-numeric-trees-r1.zip.sha256
python3 -m zipfile -e TIBO-numeric-trees-r1.zip .
python3 -IB tools/archive_panels.py --verify TIBO-numeric-trees-r1/data
python3 -IB tools/g23_replay.py --trees TIBO-numeric-trees-r1/data --output replay23
python3 -B -m tibo.challenge --verify --cells replay23
python3 -IB tools/g23_replay.py --inputs study/g24/inputs --trees TIBO-numeric-trees-r1/data --output replay24
python3 -B -m tibo.benchmark --verify --cells replay24 --previous replay23
python3 -IB tools/g25_replay.py --trees TIBO-numeric-trees-r1/data --output replay25
python3 -B -m tibo.exterior --verify --cells replay25 --earlier replay23 replay24
```

`loci`、`z24-loci`、`z24-raw`、`chen-loci`、`onekp-loci` 用于 G23。G24 的四区投影只足以覆盖其中的 Kew 和 Zuntini。另存四种敏感性处理。保留重复的位点号和处理来源，不能将 4,595 行当作独立位点。数字树列为 `locus` 和无枝长的 `tree`，保留外部材料的整数末端，即使某项统计只选被子植物。

## 从作者原树核验

[check_sources.py](../../tools/independent/check_sources.py) 只用 Python 标准库，不访问网络。每个面板需要 `manifest.tsv` 和 `topologies.tsv.gz`，如提供 `outgroups.tsv` 也会逐条检查。其余输入为项目 `site/data/` 下四项研究的公开树表，以及合法取得的原树。原树只按成员路径或内容摘要读取。没有读取序列、比对、采集人或标本凭证。

运行时可用 `--panel loci` 只验 Kew。Z24 派生的 `z24-retained` 还需要 `z24-raw` 和 `z24-loci` 两套数字树。指定不同机器上的原树位置时，Z24 用含有 `06_gene_trees/` 及 `07_treeshrink/` 的目录，或本项目按 `pure/<sha256>` 保存的逐树缓存。Chen 用含 `2_MO_alignment_trees/` 的目录。OneKP 用含表中两份树文件的目录。

```sh
python3 -IB tools/independent/check_sources.py \
  --panels data --site site/data \
  --kew .raw/Kew-4.0-gene \
  --species .work/pristine/kew/treeoflife.4.0.tree \
  --z24 .work/z24-genes --chen .work/chen-genes --onekp .work/onekp-genes
```

已核对 9 套共 4,595 行，累计 18,171,475 次末端出现。同一棵树的不同处理可多次计入。逐行复核原件字节长度和 SHA-256、树号、末端数和外部数，在保留原子节点次序下重建数字拓扑并逐字节比较。对 Kew 额外检查发表物种树的全部被子植物分支与站点树表对应。完整结果在 [sources.jsonl](sources.jsonl)。

- `manifest_sha256` 核对按面板保存的清单。按清单顺序将每行原件摘要、两个空格、来源文件字段和 LF 接合，得到 `members_sha256` 的输入。OneKP 原件指去掉末尾 LF 的单行，Z24 保留版指本项目从另两套树产生的每棵数字树含末尾 LF。
- `ordered_labels_sha256` 是原始末端码按本项目数字顺序、每行一个并以 LF 结束的 ASCII 摘要。`numeric_sha256` 是重建后含表头、各行尾 LF 的整个未压缩 TSV 摘要。`gzip_sha256` 仅描述保存的压缩文件。解压后内容相同的文件可能因压缩库版本不同而字节不同。
- 本次核对止于归档树文件。不能据此确认作者上游同源性判别、样本鉴定、基因树估计或完整混合包仍可取回。相同来源的不同处理无法增加独立采样。

## 原件与编号

### Kew 4.0

Board of Trustees of the Royal Botanic Gardens, Kew，Plant and Fungal Trees of Life，[Kew Tree of Life Explorer Release 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)。[Baker et al. 2022, A Comprehensive Phylogenomic Platform for Exploring the Angiosperm Tree of Life, Systematic Biology 71, 301–319](https://doi.org/10.1093/sysbio/syab035)。发布说明列明 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，同时提出对预发表数据的研究礼仪建议。许可与引用说明在原件 172–198 行，保存的说明 SHA-256 为 `058d93af3f40a900c181b185ce207d74f67993f2a730add9af01c45ce55e41e6`。

[物种树 treeoflife.4.0.tree](https://sftp.kew.org/pub/paftol/releases/4.0/tree/species/treeoflife.4.0.tree) 的 SHA-256 为 `ff2cdf88a6f46da1f4155b36a4d9a96a838d415f9d609b8c8a284019f6e11b20`。略过原树开头 10 个外部样本，在余下 20,475 个末端上按原顺序编号，再将 10 个外部标签按字典序接续。取 [gene 目录](https://sftp.kew.org/pub/paftol/releases/4.0/tree/gene/)中各原始编号对应的 `.tree`。仅删枝长及内部注释、重编数字号，得到 `loci`。353 份原件共 452,170,927 字节。

### Zuntini、Carruthers 等

Alexandre Rizzo Zuntini 与 Tom Carruthers，[Zenodo 10778207 v1](https://doi.org/10.5281/zenodo.10778207)，[原研究](https://doi.org/10.1038/s41586-024-07324-0)。保存的 [Zenodo 元数据](https://zenodo.org/api/records/10778207) 中 `metadata.license.id` 为 `cc-by-4.0`，对应 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。归档对象为 `Analyses.zip` 中的 `Analyses/3_global_analysis/global_analysis.tar.gz`。早先项目记录中这个嵌套成员为 3,131,608,970 字节，SHA-256 为 `7efb24edf3735e9c0f99b1e1c9867cc6599bc09f3e2e959600a567abaeee87de`。本次复核直接读出其中已单存的树，完整 ZIP 和嵌套压缩流未重验。

| 面板 | 归档树相对路径或计算过程 |
|---|---|
| z24-raw | `06_gene_trees/g{编号}-fasttree.tre` |
| z24-contracted | `07_treeshrink/genes/g{编号}/input.tre` |
| z24-loci | `07_treeshrink/genes/g{编号}/output.tre` |
| z24-retained | 每个位点取 z24-raw 上在 z24-loci 中仍可见的末端。去掉空子树，压缩一元节点 |

按 `nuclear.json.gz` 中 9,512 个末端的 `s` 号和 12 个外部代码定序。保留原有多分叉，去掉内部注释和枝长，将仅供书写的二度根消去。

### Chen 等

Ling-Yun Chen 等，[Figshare 第 9 版](https://doi.org/10.6084/m9.figshare.16967767.v9)，[原研究](https://doi.org/10.1093/molbev/msac079)。项目来源记录援引[该版本 DOI 的 DataCite 权利栏](https://api.datacite.org/dois/10.6084/m9.figshare.16967767.v9)为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。保存的 Figshare 版本响应没有填出许可，故许可来源只能指向 DataCite 的版本记录。2026-12-27 UTC 重取该版本 DataCite 记录，`rightsIdentifier` 为 `cc-by-4.0`。

文件号 31388767，早先记录的压缩包 SHA-256 为 `4b3701d8f4d0ec0d3faa220628e5372a9a1f219caa82de9c4ebf001cfeec925b`。本次直接核验其中 `2_MO_alignment_trees/MO_1005genes_trees/` 的 1,005 份纯树。按路径字典序排列，末端取 `chen.json.gz` 中的 `c22-` 前缀后代码并附 4 个外部标签。`chen-loci` 保留原有分叉。`chen-contracted` 是本项目的敏感性处理，折叠支持值不超过 50 的内部边。两套都去掉内部标记和枝长。

### OneKP

One Thousand Plant Transcriptomes Initiative，[CyVerse 数据](https://doi.org/10.25739/8m7t-4e85)，[原研究](https://doi.org/10.1038/s41586-019-1693-2)。项目来源记录援引[该 DOI 的 DataCite 权利栏](https://api.datacite.org/dois/10.25739/8m7t-4e85)为 [ODC PDDL](https://opendatacommons.org/licenses/pddl/1-0/)。2026-12-27 UTC 重取该记录，权利原值为 `ODC PDDL`，没有另列版本号。

[作者的树目录](https://data.cyverse.org/dav-anon/iplant/projects/commons_repo/curated/oneKP_capstone_2019/alignments_and_trees/genetrees/)中 `Best.33.FAA.tre` 为 `onekp-loci`，SHA-256 为 `f61956deceae2f7f912a59b474aa6e983292fd83a2490099addf717f1ea47cd9`。`Best.FAA.tre` 为 `onekp-uncontracted`，SHA-256 为 `54e38226e129509347b4a511e8c2fb4408f96ecd526c909181036c8e93974033`。两文件均按原 410 行次序，不解释为 Kew 的标记序号。取 `onekp.json.gz` 的 692 个 `1kp-` 前缀后代码与余下按字典序排列的 486 个标签，删去内部标记和枝长。
