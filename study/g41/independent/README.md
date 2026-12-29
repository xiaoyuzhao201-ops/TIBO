# G41 · 替换研究面板的独立计数与判读

2026-12-27 UTC　[方案 164](../../../docs/research/164-panel-sensitivity-protocol.md) · [G40 独立算法](../../g40/independent/README.md) · [叶集与整数变化](../splits/README.md)

五种处理各自只重算被替换的那项研究。保持原问题、材料登记、原始锚点子侧、编号次序和两层目标不变。[输入程序](audit.py)核对位点原表、编号序、标签次序和数值树摘要。除研究面板外，沿用 G40 的中位点、叶序区间差分和按原编号增量更新摘要的方法。

| 替换面板 | G40 中对应的原面板 | 组 × 可选单位 | 四叶整数行 | G39 对照行 |
| --- | --- | ---: | ---: | ---: |
| z24-retained | z24-loci | 136,143 | 96,116,958 | 97,428 |
| z24-contracted | z24-loci | 136,143 | 96,116,958 | 97,428 |
| z24-raw | z24-loci | 136,143 | 96,116,958 | 97,428 |
| onekp-uncontracted | onekp-loci | 21,401 | 17,548,820 | 19,680 |
| chen-contracted | chen-loci | 2,187 | 4,395,870 | 0 |

[59,950 个摘要](ledger.tsv.gz)按原节点、上表顺序、O 再 I 排列。内容与[主算法](../counts/ledger.tsv.gz)逐字节相同。共 310,295,564 行，其中 311,964 行另按 G39 的原始对照整数逐格比过。行数可以复用同一份叶和同一个编号，不能据此推断新增样本量。

[判读脚本](grade.py)先以独立摘要核验主程序的无损整数，逐编号用 G40 的有界整数和有理数后备算法重判。共 [864,034 行](profiles.tsv.gz)，包含 2,592,102 个全体、偶半、奇半结果。196 个区间需用精确分数。按研究拆开 G40 的块要求，三面重新合并时先与旧块表逐项核对，再各自撤掉被替换面板的全部贡献。不能在原结果上直接追加另一处理。每次替换都核验 152,733 行，五次共 763,665 行。主算法的判读及五份块表均与此处逐键一致。

- [保留叶重新投影](z24-retained.blocks.tsv.gz) · [收缩](z24-contracted.blocks.tsv.gz) · [原树](z24-raw.blocks.tsv.gz)
- [OneKP 未折叠](onekp-uncontracted.blocks.tsv.gz) · [Chen 收缩](chen-contracted.blocks.tsv.gz) · [判读摘要](scores.json)

表格里的两种要求允许同时为真，完整树上可行性请看[独立约束检查](../constraints/)。每次替换检验的是同一研究处理敏感性。

## 重放

从仓库根目录执行。T 指向 [G24 数字树](../../topologies/README.md) 的 data 目录。A 指向 [G41 替换面板主计数器](../../../tibo/sensitivity_counts.py) 生成的五个 `.bin.gz` 与索引。Python 3.11 以上、C++17、小端机器。

```sh
P=study/g41/independent
O=$(mktemp -d)
python3 -IB "$P/audit.py" --trees "$T" --out "$O/raw"
python3 -IB "$P/grade.py" --cells "$A" --ledger "$O/raw/ledger.tsv.gz" --out "$O/score" --compare study/g41/scores
python3 -IB "$P/grade.py" --compare study/g41/scores
python3 -SB -m unittest discover -s tests -p 'test_g41_independent.py' -v
```

材料映射仍以 G28 的单位为准。原树与对照树都取自同一批归档，来源位置、原处理和许可见[档案说明](../../topologies/README.md)、[八项摘要](../splits/sources.jsonl)与 [NOTICE](../../../NOTICE.md)。原创代码 MIT。
