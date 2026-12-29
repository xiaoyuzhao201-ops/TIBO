# G60 · 一份标本，两个附加编号

2026-12-27 UTC · `g20261227.60` · [追查登记](../../docs/research/187-eminium-voucher-protocol.md) · [近号诊断登记](../../docs/research/187-eminium-voucher-neighbours.md) · [来源与摘要](results/receipt.tsv)

**K000400424 的两张照片都把 23411 记在粉色附签上，论文 S1 第 8670 行 R 列写 23760。** 两者通过同一标本条码相连。这个事实可以核到标本，尚不能证明两号是同一笔库藏记录的前后编号，更不能借差值判定论文取错材料。G51 的资料关系不改。原 G29 的两个性状均继续缺测。

## 直接凭证与旧版登记

- 按 [G51 的原行](../g51/records/sample.json)，`tbm002004` 对应 Zuntini 等的 `s06714`、`ERR7618832`、`K (K000400424)`。在[补表 1](https://doi.org/10.5281/zenodo.10778207)的 A、J、P、Q、R、U 列检索独立数字界限的样本号、采集号、标本条码、运行号和两个待核号码。除 23411 未命中外，其余各命中一个单元格，都在第 8670 行。第 3 行的 R 列名为 Special collection。取样名和 Kew 登记表中的原名一致。Kew 两张[标本图一](https://api.gbif.org/v1/image/cache/occurrence/912335270/media/9332f6db23ba51a94768415a735c0cd2)、[图二](https://api.gbif.org/v1/image/cache/occurrence/912335270/media/ddb3d54b02703c86ebb353b63754a9d8)的右上是条码，右下手写标签列 Hepper、Davies 13130 及两名，下方打字标签给出 1999-04-24。另附的左下粉卡标有 2006-03-24。这是两笔日期。不能将粉卡日期当作采集日期。
- 两图手写的 *Eminium spiculatum* 下方均有括号内的 *Helicophyllum crassipes*。Riedl 1969 [印刷页 112 第 6 项](https://www.zobodat.at/pdf/ANNA_73_0103-0121.pdf#page=10)已把后者列为异名。Kew 现行 [POWO 原名条](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:87096-1)和[接受名条](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:87002-1)列为异模式异名。保留两处原称及[编目鉴定人未知](https://api.gbif.org/v1/occurrence/912335270/verbatim)。同签双名不能证明发生过两次鉴定，不在此重鉴。
- 回查 Kew 六版两张登记表，[2.0 与 2.1](results/releases.tsv)的第 3251 行均有这个凭证和运行号。两表分别独立搜条码或运行号，以及两个属名、Hepper 与采集号、两个附加号码。原名及标识各唯一匹配后才核行号。两版均未给出两附加号的对照。1.0、1.1、3.0、4.0 在该范围无命中，其中前两版同名表的摘要相同。未命中不意味着生物材料丢失。[GBIF 4527472146](https://www.gbif.org/occurrence/4527472146)是论文的材料引文。重发的引文、同研究不同版和两张照片都没有增添新的实地取样。
- [Kew 目录](https://dnabank.science.kew.org/search)和首页本次返回相同的暂停服务页。未能完成目录检索。[GBIF 的 K 馆 13130 检索](https://api.gbif.org/v1/occurrence/search?institutionCode=K&recordNumber=13130&limit=80)有 59 条，学名含 Eminium 的只有上述标本和引文。按 K 的 catalogNumber 查 [23411](https://www.gbif.org/occurrence/2428964573) 与 [23760](https://www.gbif.org/occurrence/2428965453)，各一条，都属于[经济植物收藏](https://doi.org/10.15468/c3dx8a)的 K:EBC 编号。不能拿另外一套编号来确认或否定粉卡的含义。

## 事后诊断与可证伪解释

按[登记](../../docs/research/187-eminium-voucher-neighbours.md)完整匹配 Q、R 两格，共 141 项合格，49 项在下、91 项在上。只在这份表的合格项内取上下最接近的各两行。[逐条对应](results/registry.tsv)与[差值](results/comparison.tsv)保留所有四个对照。

| S1 行 | 条码 | R 数字 | 附签 | R 减附签 |
|---:|---|---:|---:|---:|
| 8670 | K000400424 | 23760 | 23411 | 349 |
| 2259 | K000383565 | 23212 | 未读到明确数字 | 未计 |
| 3712 | K000556920 | 22884 | 22570 | 314 |
| 3719 | K000556937 | 23836 | 23487 | 349 |
| 3519 | K000478843 | 23853 | 23504 | 349 |

两位复核者各自直接看图，焦点第二位已知初读，对照第二位在未看近号 R 数值时独读。两者对七幅图号码的判读一致。保留[各自读数和框](readings.tsv)。采集号为 s.n. 的 K000556920 依赖条码。K000556937 那张纸的采集号为 2197，主署名看似 Labat J.-N.，论文 P 写 Labat, J.J.，GBIF 实物记录的采集者栏列 Deroin、Edmond、Rabarison，纸上也见三名协采人。只按同条码对照标签，不据姓氏或首字母强合个人。4a78 图的橙卡日期为首读，日期不参与比较。

由三份可读对照可见，**同样的差值在另两张不同标本上出现，统一偏移 349 的规则却被第三张排除。** 这是有意选择的邻近号，不能估计错误率。值得追查的假说是纸签号和研究表字段来自两套局部有规律的登记。若原历史清单把 23411、23760 明确列在一笔记录上，才支持这份的编号对应。若清单明确属于不同条码或两次不同登记，则需分开这两个角色。即使另见相同差值，也不能替代该查证。

## 能判定哪一种性状

打字签和同一来源的 [Kew 原字段](https://api.gbif.org/v1/occurrence/912335270/verbatim)共同指向开放田间台地。eventRemarks 对这份植物明确记有深根多年生、叶随花发而萎、佛焰苞下垂至地面。足以记录**采集事件的地面生长表现**，没有水盐测量、长期水位或全年生活史。不能仅凭陆地地名、标本图未见水或地下芽生活型作二元判定。

另有两条不同地区的物种级描述可作判断的旁证。Çeçen、Akan、Balos 2019 [第 3 节，印刷页 301–302](https://dergipark.org.tr/en/download/issue-full-file/49454#page=78)在右栏开列种名，次页左栏列生境为石质草原、石灰岩丘陵和谷田，右栏还列实查材料，含田间的 Çeçen 1014。该页图 7–8 属另一种，不能挪用。[黎巴嫩植物志数字页](https://floraoflebanon.org/en/plants/eminium-spiculatum/)的 Botanical description 署 Mouterde，列田地、荒地和岩石环境。这里只核到数字转述，未回查其所引书页。该文献链与前述土耳其野外材料分开，网页自身的重复展示不再算一项。两项都没有声称观测 K000400424 本身。

合看这些证据，可把**通常在陆地生长**列为物种级候选，进而单列狭义海生 0 和主要沉水 0 两个待核的推断。前者针对是否按海草处理，后者针对主要生活方式。非海草也可能通常沉水，两种 0 不能互推。若有能追到该标本的主要水下生长期记录，须重审第二项。若有明确的海生生活史与原狭义海草口径对应，须重审第一项。目前都不作为新观测。按 [G51 原前沿](../g51/independent/README.md)逐项复核根 0、等代价的两层六面，保留未知与假设 0 的完整最优集分布相同，假设 1 才使每项加一次进入。[72 行](results/histories.tsv)的每格是进、退对，同一布局的并列项用竖线连接。这项计算不提供证据支持补哪个值。

## 复核与授权

[原图地址与缓存](results/media.tsv)逐图列明 RBG Kew、CC BY 4.0、尺寸和缓存 JPEG 的 SHA-256。本次直接访问 Kew 图片服务受限，实际读的是 [GBIF 图片接口](https://techdocs.gbif.org/en/openapi/images)的最高 1200 像素版本，未核到 Kew 原尺寸文件。image 是 GBIF 所用公开标识。各框在对应 JPEG 左上角起算，写作左、上、右、下像素，右界和下界不含。人工定位时可用[图一的粉卡局部](https://api.gbif.org/v1/image/cache/60x1078:263x1141/1015x/occurrence/912335270/media/9332f6db23ba51a94768415a735c0cd2)和[图二的粉卡局部](https://api.gbif.org/v1/image/cache/132x1114:350x1186/1015x/occurrence/912335270/media/ddb3d54b02703c86ebb353b63754a9d8)。放大不增加原始信息。

[Zuntini 等论文](https://doi.org/10.1038/s41586-024-07324-0)与 Zenodo 10778207 v1、[Kew PAFTOL](https://treeoflife.kew.org/data-access)及[标本](https://doi.org/10.15468/ly60bx)、[材料引文](https://doi.org/10.15468/4njn8b)、经济植物收藏按 CC BY 4.0 署名提取元数据和对照。未分发原图片、原工作簿或其他文献。Riedl 文章版权标注奥地利维也纳自然史博物馆，地区网页署 Akkar Trail Association 和 Ramy Maalouf。地区文献与其他站点只引用事实和定位，本文不转授其权利。

仓库根目录运行。默认验摘录摘要、图框、读数和 G51 主分布，不作图像识字。完整复核需先按[原件表](results/receipt.tsv)的 file 和 url 自备对应文件至目录 R，工作簿压缩包可单独放在路径 Z。旧表的 sequence_manifest.txt 只有登记字段，不含序列。程序不联网。站点更新导致摘要不同时应保留新旧差异，不覆盖本次记录。另生成各表需加 `--out` 指向新的空目录。

```sh
python3 -SB -m study.g60.audit
python3 -SB -m study.g60.audit --raw "$R" --workbook "$Z"
python3 -SB -m unittest tests.test_g60_voucher
```
