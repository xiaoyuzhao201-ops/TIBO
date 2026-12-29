# G80 · 从取样运行能追到哪一份凭证

2026-12-29 UTC · g20261229.80 · [方案](../../docs/research/209-marine-identity-protocol.md) · [项目对应](records.tsv) · [登记定位](registers.tsv) · [原件与响应摘要](sources.tsv)

**目前能把 tbm000134 的运行追到 K 的采集号，不能把 Chen 的生活型记录追到同一份材料。** 项目把这三条同名记录登记为三个单位。即使档案能核对采集号，也不保证能认定某一张实体标本、同一分装或同一株植物。

## 哪些链接有独立标识

1. [Zuntini 等 2024](https://doi.org/10.1038/s41586-024-07324-0) 的 [Zenodo v1](https://doi.org/10.5281/zenodo.10778207) 补表 1 第 8793 行。A 样本 s01033，J 为 *Zostera marina*，P 至 S 指向 Savolainen 98/3、K、Kew DNA Bank 4968、法国，U 为 ERR4180097。在本表内，R 的完整银行标识和 U 的完整运行号分别都只出现在该行。G58 的 9252 是树端号。
2. ENA 的 [运行](https://www.ebi.ac.uk/ena/browser/view/ERR4180097) 直接指向[实验](https://www.ebi.ac.uk/ena/browser/view/ERX4143521)，后者以 [ERS4591070](https://www.ebi.ac.uk/ena/browser/view/ERS4591070) 和 [SAMEA6863493](https://www.ebi.ac.uk/ena/browser/view/SAMEA6863493) 指向同一登记。样本的 specimen_voucher 为同采集者的 VS98/3（K）。两种采集号写法能经此运行相联，不以去掉前缀来判等。样本属性中没查到 habitat、life_form、environment、isolation_source、salinity、geo_loc_name、lat_lon，法国取自补表。其余属性与样本描述中也未见直接的海草生活型判定。
3. Kew [各版登记](https://sftp.kew.org/pub/paftol/releases/)中，每一版在 sequence 与 specimen 表各有一个该学名的候选，按名称定位后再查运行及采集号。前三版本有相同运行，凭证写法可对回上述链。1.1 的两表次序不同。行号含标题，3.0 第 10694 行即从第一条数据计的第 10693 条。没有给出可用的 Specimen_ID。重复登记不增加独立取样数。
4. [GBIF 4527476640](https://www.gbif.org/occurrence/4527476640) 是[同研究的材料引证](https://doi.org/10.15468/4njn8b)。occurrenceID、recordNumber、associatedSequences 都可回接第 1 项。完整查询见 gbif1–4，均已到末页。学名加采集者命中此 1 条，加记录号 98/3 也只中此条，加 VS98/3 未命中。学名加 K 与法国命中 2 条，另一条为[邱园经济植物馆藏](https://doi.org/10.15468/c3dx8a)的[实体记录 34448](https://www.gbif.org/occurrence/2428981450)，缺采集者、记录号与关联序列，不能相连。两条都没有可用的 habitat。这只界定所查索引与拼写，不能排除别的登记。

## 同名记录的限度

Kew 4.0 的同名候选无采集号，运行表换成[组装 GCA_001185155.1](https://www.ebi.ac.uk/ena/browser/view/GCA_001185155.1)，其[样本 SAMN00991190](https://www.ebi.ac.uk/ena/browser/view/SAMN00991190) 来自芬兰，登记的采集者也不同。与上述法国取样来源不符。[Chen 等 2022](https://doi.org/10.1093/molbev/msac079) S1 第 47 行的 C 属于作者对该行的判定。D 样本码 zmarina324，E、F 为 NA，H 指向 Phytozome v2.2，未给出可核到 ERR4180097 的同运行号。版本号相近或不同都不足以连接 Chen 与 Kew 4.0 的材料。两项 same_name 仍是同一个供值来源。

[NOAA 关于 Tomales Bay 的说明](https://farallones.noaa.gov/eco/tomales/seagrass.html)可独立核对该物种被称作海草，但不能补出法国这份材料的观测。G80 不改动 [G77](../g77/README.md) 的判定。关于狭义定义与不借名的对照见 [G83](../g83/README.md)。

## 复核与使用

```sh
python3 -ISB study/g80/verify.py
python3 -ISB study/g80/verify.py --originals "$G80"
python3 -ISB study/g80/verify.py --originals "$G80" --strict
```

第一条只核项目目录、G58 和取样定位。第二条另需在指定目录自行备齐 sources.tsv 的文件。末两行按 member 从 Figures_tables_files.zip、chen.zip 读取工作簿，后者也可用 chen.xlsx。release 总是核摘要，live 响应变动会提示并检查指定字段。第三条要求所有字节一致。本次 24 项摘要及字段通过。网页语义、正文与自由文本仍需人工核阅。搜索结果或可访问状态会变，无法由定位表还原旧响应。

上列 Zuntini 等 Zenodo、两项 GBIF 记录、Kew 4.0 按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名，此处提取索引并与项目号联接。Kew 资料另见 [Baker 等 2022](https://doi.org/10.1093/sysbio/syab035)。早期版仅列定位及核对事实。Chen 补表按 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 处理，见[资料说明](../marine_inputs/README.md)。另见 [EMBL-EBI 使用条款](https://www.ebi.ac.uk/about/terms-of-use/)。未附原表、响应、标本图像、联系方式或坐标，不转授原站资料。
