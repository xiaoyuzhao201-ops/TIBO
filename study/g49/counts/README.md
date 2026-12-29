# G49　单项替换与删号交叉时的逐份算术

2026-12-27 UTC · [方案 174](../../../docs/research/174-crossed-removals-protocol.md) · [G47 计数规则](../../g47/counts/README.md) · [各干预](../scores/markers.tsv.gz)

重新核过五种替换树的 310,295,564 格四叶整数，未删号时还原全部 864,034 条 G41 判读。每个替换处理中的实测变化另计。主处理沿用 G47，六处理各与三项研究的 1,768 个原编号逐个结合，共 10,608 项单号干预。零删号另作六份对照，未计为干预。

| 处理 | 本次替换研究内的变化行 | 至少改一个块的删号数 | 块掩码变化行 | 工作分半 | 严格分半 |
|---|---:|---:|---:|---:|---:|
| g40 | 沿用 G47 | 587 | 29,768 | 9,133 | 5,808 |
| z24-retained | 136,818 | 587 | 29,998 | 8,806 | 6,438 |
| z24-contracted | 148,766 | 587 | 30,956 | 9,341 | 6,456 |
| z24-raw | 136,857 | 587 | 30,891 | 9,091 | 6,670 |
| onekp-uncontracted | 2,011 | 527 | 29,235 | 9,002 | 5,746 |
| chen-contracted | 0 | 587 | 29,768 | 9,133 | 5,808 |

第二列仅统计替换面板上原全体、偶数半或奇数半的判读发生改变的行。其余列统计该处理下全部三项研究逐号删除得到的干预。块掩码包含分半和只看全体两种规则，最后两列只计分半要求的改变。计数涉及多次使用同一份材料、同一棵树和同一位点，不能解释为独立观测数。

- [逐号计数](../../../tibo/crossed_counts.py) 核 [G41 整数摘要](../../g41/counts/ledger.tsv.gz)，用 G47 的整数界及精确回退法逐号撤除。保留原序从零起的奇偶，缺区不投，U 在分母，再对留存的全体及原奇偶两半各做任撤一后的严格过半检验。[原格和新方向](affected.tsv.gz)、[每号覆盖](markers.tsv.gz)、[精确回退](fallback.tsv.gz) 都按实际替换面板列出。五面共有 1,114 项判读需回退。没有定向字母直接互换。
- [逐份变化](../scores/changes.tsv.gz) 的 panel 是五个替换名，三项原处理的对应表见 [G47](../../g47/scores/changes.tsv.gz)。两表合用时每次只换一项。删号样本量 n、n0、n1 仅在三项判读文字有改变时随行列出。共 424,452 行新变化，按替换顺序、组、O 再 I、单位和数字位置重排后，含表头且每行 LF 的 SHA-256 为 `ecaaafb0f02e24947dcbd58a0bd27d977740efc2657e3745ff45d757d55809d4`。
- [块程序](../../../tibo/crossed_scores.py) 先对各面分别按单位、问题计原有直接要求，再对指定三项研究求和，核对六个零删号条件。每次撤号把同一编号涉及的全部个体改变同步应用到该组合的支持数上，再求四个非零标志。[块表](../scores/blocks.tsv.gz) 中 treatment 为实际处理，panel 固定为三个原面板键，原序位置和编号与 G40 对齐。before 和 after 低至高四位依次为分半纳入、分半排除、全体纳入、全体排除。保留 180,616 行变化，包括新增要求。主处理逐份和逐块都核过 G47。
- 事后核对发现，删号和替换属于不同研究时，各面的变化行与 G47 在相同干预下的变化行恰好相同。各面起始要求仍可能不同，整树推论不能直接照搬。[合成例](../../../tests/fixtures/g49/sources.json) 特别检查另一研究仍有支持时，原本消失的块要求可以保留，借此区分重新合并和复制旧表。

来源为 G40/G41 旧登记和 Zuntini、Carruthers 等、One Thousand Plant Transcriptomes Initiative 及 Chen 等原树。[数字树 r1](../../topologies/README.md) 与 [逐面来源](../../topologies/sources.jsonl) 列出版本、作者、许可、原件字段及 SHA-256。未追加新取样，未改动已冻结树。命令在项目根目录执行，Python 标准库和 C++17。已有 G41 五面整数带时跳过首行。主计与判读默认只验，另加 `--out` 可另存到新目录。

```sh
python3 -SB -m tibo.sensitivity_counts --trees TIBO-numeric-trees-r1/data --cells cells41
python3 -SB -m tibo.crossed_counts --cells cells41
python3 -SB -m tibo.crossed_scores
python3 -SB -m unittest tests.test_crossed_removals
```
