# Kew Tree of Life 3.0 · 数值拓扑

英国皇家植物园邱园 PAFTOL 发布的 [Kew Tree of Life Explorer 3.0](https://sftp.kew.org/pub/paftol/releases/3.0/)，按[发布说明](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)及 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提取。[Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)介绍这一平台。使用时请保留原作者、版本、出处、许可及变换说明。作者没有为 TIBO 的重编码、判断或对照背书。

[索引](numeric/ledger.tsv)第一条为[总树](https://sftp.kew.org/pub/paftol/releases/3.0/tree/species/treeoflife.3.0.tree)，标记 `species`，编号 0。随后按[位点清单](https://sftp.kew.org/pub/paftol/releases/3.0/gene_manifest.txt)原序给出 353 棵[逐基因树](https://sftp.kew.org/pub/paftol/releases/3.0/tree/gene/)，合计 2,912,295 次末端观测。总树的末端数为 10,709。总树与逐基因树分开使用，不能合计为 354 个位点。

[数值文件](numeric/topologies.tsv.gz)解压为制表符分隔的 `locus` 和 `tree` 两列。第二列为 ASCII Newick，按原子节点顺序，保留全部末端、原展示根与多叉。去掉枝长和支持标签，没有以支持值折叠或添加任何枝。[原件摘要](numeric/source.json)及[解压摘要](numeric/manifest.json)可供核对。

- 按完整原标签在总树中的唯一出现定位，再按 [3.0 运行表](https://sftp.kew.org/pub/paftol/releases/3.0/sequence_manifest.txt)完整标识后缀双向唯一匹配。编号为去表头后第几条，从 1 起。包含若干非被子植物外参照。
- 仅 10,708 条能这样定位。一个无法唯一对应的树末端只在本版用 **10710** 作树内代号。原表 **2640** 保持未配对，不用猜测的改字去补。见[两版逐行核验](../kew3_pair/README.md)和[末端证据](../maundia/README.md)。这两个编号均不在 7,239 对登记中。
- `ledger.tsv` 中 `source_sha256` 是 [3.0 根目录](https://sftp.kew.org/pub/paftol/releases/3.0/)下相对路径的原始文件字节摘要。`labels_sha256` 取排序后的完整末端字符串、逐条 LF、UTF-8。`numeric_sha256` 取至分号为止的数值 Newick，不含换行。支持标记统计不计根。
- 从原站按目录保存 `gene_manifest.txt`、`sequence_manifest.txt`、发布说明及索引的 354 份 `.tree`。源码根目录运行 `python3 -B -m tibo.maundia --verify --kew3 3.0` 会读取原件，用[投影程序](../../tibo/kew3.py)逐字节重建核验。[G32](../g32/README.md) 不提供任何原始序列或受限补充附件。
