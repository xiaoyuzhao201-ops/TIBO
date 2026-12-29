# G89 · 树上移动的是供值者还是受值者

2026-12-29 UTC · g20261229.89 · [方案](../../docs/research/217-marine-posidonia-protocol.md) · [六项连接](results/links.tsv) · [ENA 响应定位](results/sources.tsv) · [位置检验 G92](../g92/README.md)

**G69 的 00092 两组见证中，可改变位置的两单位是生活型的供值者。G86 的两个同名受值锚点各自留在 00092。** 两组均有证据反对把供值和受值记录当成同一次取样。

- *Posidonia australis* 的 [Kew 4.0 运行表](https://sftp.kew.org/pub/paftol/releases/4.0/sequence_manifest.txt)第 15410 行是 [SRR26314229](https://www.ebi.ac.uk/ena/browser/view/SRR26314229)。它经 SRX22022510 到 [SAMN37712493](https://www.ebi.ac.uk/ena/browser/view/SAMN37712493)，采集日期为 2020 年 3 月。供值记录 tbm014186 是 [Chen 等 2022](https://doi.org/10.1093/molbev/msac079) S1 第 65 行 H 列的 [ERR2040705](https://www.ebi.ac.uk/ena/browser/view/ERR2040705)，经 ERX2099762 到 [ERS1829767](https://www.ebi.ac.uk/ena/browser/view/ERS1829767)，又名 SAMEA104170749。该样本登记于 2017 年已公开，source_mat_id 含 WB2/WB30。按现有日期，不能来自受值材料的那次采集。
- [Zuntini 等取样](https://doi.org/10.5281/zenodo.10778207) tbm005315 与 tbm014186 同运行。[OneKP](https://doi.org/10.1038/s41586-019-1693-2) 的 BYQM 即 tbm014287，登的是 ERS1829767 样本号。样本号和运行号属于不同字段，由实验记录相联。三条归到一个单位与 [G58](../g58/README.md) 登记一致。OneKP 此处无性状矩阵。三条不能当作三次独立观测。
- *P. oceanica* 的 Kew 表第 15411 行为[组装 GCA_037176725.1](https://www.ebi.ac.uk/ena/browser/view/GCA_037176725.1)，其[样本 SAMN38298078](https://www.ebi.ac.uk/ena/browser/view/SAMN38298078)登记在意大利，cultivar 为 Po_2，biome 为 missing，另见 [NCBI 项目](https://www.ncbi.nlm.nih.gov/bioproject/1068136)。供值者 tbm014187 对应 Chen S1 第 64 行 H 列 [SRR3289754](https://www.ebi.ac.uk/ena/browser/view/SRR3289754)，经 SRX1641635 到[法国样本 SAMN04549429](https://www.ebi.ac.uk/ena/browser/view/SRS1348069)。来源地和登录号不同，未核到共同实体凭证。地域差异不能排除栽培或材料转移。
- Kew [标本表](https://sftp.kew.org/pub/paftol/releases/4.0/specimen_manifest.txt) 的两个同名候选均未给出标本号或采集号。没有从本次核验的这些字段得到受值取样的直接生活型依据。种级判断、处理方式、采样组织和地名不自动生成海草编码，也不能反推为 0。

在 [G69 记录](../g69/witness/)的严格层 00092 两例中，供值块 b71926ba5ab2ff614e9e9 把两单位作为一组。原来 Chen 的两条记录分别有 902 和 888 项可判，Z24 的一条有 275 项可判，三行的票类均为 C。对应参照角色撤去后变为 missing。两个来源有共用取样，不能把这些分母相加作独立重复。三行分别重现在两个条件中。两个锚点不是这三行中的任何一项。独立重放闭包与位置见 [G92](../g92/README.md)。

## 复核

```sh
python3 -ISB study/g89/verify.py
python3 -ISB study/g89/verify.py --ena "$ENA89" --g80 "$G80" --strict
```

第一项复核公开目录、取样登记和 G69 表的关系。第二项需按 sources.tsv 在 ENA89 自备 11 项 XML，按 [G80](../g80/README.md) 在 G80 备好 Kew 两表及 chen.zip。本次 11 项及三份发行原件的摘要和所查字段均通过。去掉 --strict 接受在线 XML 字节更新并提示，另检验指定字段。上游记录可能订正。核查原始登记不代表查阅了标本或所有历史版本。

Kew 4.0 另引 [Baker 等](https://doi.org/10.1093/sysbio/syab035)，与 Zuntini、OneKP 按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标识来源并重排引用号。Chen 补表按 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 处理。见[原表说明](../marine_inputs/README.md)及 [EMBL-EBI 条款](https://www.ebi.ac.uk/about/terms-of-use/)。未附原始响应、工作簿、个人联系方式或精确坐标。
