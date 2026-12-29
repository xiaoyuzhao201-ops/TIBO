# G66 独立审查　材料与失测

2026-12-28 UTC · [审查范围](material-protocol.md) · [原结论](../README.md) · [登记](materials/materials.tsv) · [逐号](materials/presence.tsv.gz) · [汇总](materials/summary.tsv)

**三个见证都能重放。撤的是参照资格，另一研究的可测编号消失，没有翻成相反方向。** 逐块查 G28 全部单位，四个块共七个待测单位、十三条研究记录，未发现漏列的研究记录。配对关系有三类，不能把两项研究的票算成独立标本重复。

| 节点 | 待测单位对应 | 被撤参照对应 |
|---|---|---|
| 00165 | Chen 和 Z24 的 *Limnocharis flava* 都指向 SRR18139176 | Kew、Chen 和 Z24 都指向 SRR18139156。Chen 登记的名称词尾与另两表不同，完整运行号相同 |
| 08591 | Z24 用 RQNK、SSDU、BEKN 三个转录组代码，对应 OneKP 同代码，各含多份样本号。另一单位的 ERR2040156 经 ENA 对到 ERS1829218。QCOU 仅见于 OneKP 这侧 | Kew 和 Z24 都指向 ERR2040161，ENA 对到 OneKP 的 ERS1829223 |
| 09963 | Z24 的 ERR2040301 经 ENA 连到 OneKP SLOI 的 ERS1829363 | Kew 和 Z24 都指向 ERR2040295，ENA 对到 OneKP FCBJ 的 ERS1829357 |

运行号与 ENA 二级样本号的关系见 [ENA 登记](material-inputs/links.tsv)及[来源与范围](https://www.ebi.ac.uk/ena/browser/view/PRJEB21674)。OneKP 的 ERS 字段是样本号，不能独自确定采用了哪次运行。转录代码也不能把一个代码中的全部样本解释成同一个体。按[记录及树末端](../../voucher2/incidence.tsv.gz)连接[原项目目录](../../../site/data/catalog.json.gz)中 Z24、Chen、OneKP 和 Kew 的样本及来源号。四条 ENA 摘录为本项目 2026-12-26 的 PRJEB21674 运行报告中的对应四行，字段为 run_accession、study_accession、sample_accession、secondary_sample_accession。若另有本地完整母表，程序同时核对所选记录。未用名称判断材料身份。

从 [G24 数字树](../../topologies/README.md) 直接逐号读取实际叶，独立检查原可测分母。对原问题固定 e，不移走树上的任何叶，重新投影删去该参照资格后的各侧。每条来源只对本研究编号计数。以下三个情形中的 A 指 O 题的目标侧，C 指姊妹侧，与判读字母无关。

* 00165 的 Chen 只登记一份 A，失去 906 号。Z24 有两份，301 号余 148 号。原 O 两边分别为 C 和 B，只在排除这一请求上相同，不能说四叶方向相同。
* 08591 的 OneKP 只登记一份 C，五条记录原有 319、325、289、314、298 号全部失测。Z24 的 C 有六份，四条记录各自的可测数保持。不能据此推断各号份额不变。
* 09963 的 OneKP 只登记一份 C，133 号全部失测。Z24 有四份，275 号余 254 号。原 I 的 B 要求仍在 Z24 单独成立。

独立读取叶集合并以整数位置核对奇偶半。另以 G40 四叶计数器直接重放原登记、删参照登记，检查每条方向在全体和两半的精确任撤一条件。该步骤复用原 G40 内核，未独立估计树或全部成员解。未证明这些问题只可能由取样造成，未确定任何新标本身份。按原全局求解检查[另一路](check.py)。

```sh
P=.venv/bin/python
"$P" -SB -m study.g66.independent.material
"$P" -SB -m study.g66.independent.material --trees "$T"
```

第一行用已有逐号表和四条公开摘录。若有本地母表，同时核实原行。第二行重读数字树 data 目录并编译 C++17 计数器。另存传 --out 新目录。
