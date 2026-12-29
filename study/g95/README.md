# G95 · 两处换样的旧核树能提供独立证据吗

2026-12-29 UTC · g20261229.95 · [方案](../../docs/research/221-marine-external-protocol.md) · [来源号](results/references.tsv) · [样本](evidence/materials.tsv) · [响应摘要](evidence/sources.tsv)

**两处有不同来源的取样可换，但四臂无法同时独立于 Z24。** 在 [G58](../g58/README.md) 的 00092/I 旧树问题中，R 的 10 条与姐妹侧 C 的 3 条都与 Z24 有完全相同的登记运行。两个替换样本可以给出同树对照，不能补成没有共享材料的新证据。共同可测 53 个核编号中，换 Posidonia 使 83 个四叶改变方向，涉及 4 号。换 Maundia 时没有这种差异。四种组合的全体及分半方向仍为 C。

## 先查是否为同份材料

[两版交叉表](../kew3_pair/README.md)和 [G27](../g27/README.md)按运行或同单位定位。Kew 3.0 的序号不含表头。另以 [ENA 的原始登记](evidence/sources.tsv)核实运行、实验、样本关系。

- L 原为 6174，[SRR18139173](https://www.ebi.ac.uk/ena/browser/view/SRR18139173) 的 [SAMN26138334](https://www.ebi.ac.uk/ena/browser/view/SAMN26138334) 记载 2016 年 4 月，注明无凭证。替代取样 6175，[ERR4180185](https://www.ebi.ac.uk/ena/browser/view/ERR4180185) 的 [SAMEA6863580](https://www.ebi.ac.uk/ena/browser/view/SAMEA6863580) 记载 2003 年，凭证号 20053。另见[对应馆藏 K001275069](../maundia/README.md)。
- e 原为第 8086 项 BYQM，[G89](../g89/README.md) 连到样本 ERS1829767，来源号含 WB2/WB30。替代取样为第 8085 项 [ERR4179985](https://www.ebi.ac.uk/ena/browser/view/ERR4179985)，经 ERX4143409 到 [SAMEA6863382](https://www.ebi.ac.uk/ena/browser/view/SAMEA6863382)，标注 8537（KPBG）。与原号不同。旧版另有以 K 存放的同名候选，未依学名或清单行次认定实体标本。两份不同取样不能证明两个独立基因型。
- R/C 中 10 项有 Chen 同单位对应。去掉它们后仍有 R 2825 和 C 2805、10115。三者的核验样本分别为 [SAMEA3724770](https://www.ebi.ac.uk/ena/browser/view/SAMEA3724770)、[SAMEA112756319](https://www.ebi.ac.uk/ena/browser/view/SAMEA112756319)、[SAMEA6863400](https://www.ebi.ac.uk/ena/browser/view/SAMEA6863400)。2825 与 Chen 的同名 *Cymodocea nodosa* 行分别使用 ERR1211085 和 SRR1806843，后者是 [SAMN03349902](https://www.ebi.ac.uk/ena/browser/view/SAMN03349902)。没找到可核对的共同凭证。编号不同不能排除同份材料的复用。
- references.tsv 的 z24、chen 为对应的树端号。BYQM 的对应经样本关系，不是 BYQM 代码等于某个运行号。空白指未建立该对应。两份替代运行在当前项目目录未见直接命中，缺乏反向核验时不外推到全部原料。

## 共同分母上的差异

[逐号计数](results/ledger.tsv) · [成对模式](results/patterns.tsv) · [分半分类](results/grades.tsv) · [均值及撤一](results/details.tsv)

固定已估计的 [Kew 3.0](https://sftp.kew.org/pub/paftol/releases/3.0/) 树，四叶依次为 L、R、e、姐妹侧。A、B、C 分别表示 L 与 R、e、姐妹侧同对，U 为未解。任一臂缺测时没有票。逐号按包含 U 的总数求方向比例，再对有票编号等权。position 从 0 按原编号顺序交替分半。-1 的总树只作对照。每一个分组均要求任撤一个可测编号后仍严格过半。这里的 C 是四叶方向，不代表某一位置已无条件确定。

| 模式 | L | e | 全参照自身可测 | 全参照共同 53 号 C 均值 | 限制参照自身可测 | 限制参照共同 46 号 C 均值 |
|---|---:|---:|---:|---:|---:|---:|
| base | 6174 | 8086 | 282 | 0.754140 | 207 | 0.978261 |
| change_L | 6175 | 8086 | 60 | 0.754140 | 51 | 0.978261 |
| change_e | 6174 | 8085 | 227 | 0.705713 | 181 | 0.956522 |
| both | 6175 | 8085 | 59 | 0.705713 | 51 | 0.956522 |

full 为原 10+3 参照，without_chen_links 只限制 R/C。只有 both 的限制组同时去掉了两个端点上已登记的 Chen 联系，仍不能保证无隐藏复用，更没有去掉与 Z24 的重合。该组自身 51 号分半为 26、25，C 均值 0.960784。四种自身及共同口径的 16 组判读全是 C。

模式四位顺序与上表一致。原范围共同 53 号（24、29）上，1,241 对实见参照中 CCCC 855、BBBB 159、AAAA 118、UUUU 26，另有 CCAA 74、BBCC 6、AACC 3。5870、6498、6544、6875 的差异数各为 30、15、20、18。限制范围共同 46 号（23、23）上 81 对中 75 个 CCCC，另外 CCAA 4、AACC 和 BBCC 各 1。总树两种范围各 30、2 对，均 CCCC。同树共享大量叶及内部边，不能按 1,241 个独立重复估计证据强度。

## 复算与来源

```sh
python3 -SB -m tibo.marine_external
python3 -ISB study/g95/audit.py
python3 -ISB study/g95/evidence.py
python3 -ISB study/g95/evidence.py --ena "$ENA95"
python3 -SB -m unittest tests.test_marine_external
```

主计按边分割核票，默认比对记录，加 --out 与新目录可另存。独立程序在完整数字树上重取四点距离和原 G58 的两种组合，核 2,832 行、148 种逐号模式记录和分半均值及任撤一方向。都使用 [G32 的 354 棵数字树](../kew3/numeric/source.json)。第三项只核材料连接，第四项需按 sources.tsv 另备 21 个 ENA XML，默认核原响应摘要，--allow-updates 只在变更时提示并核关键字段。本次均通过。

Kew 3.0 引 [Baker 等](https://doi.org/10.1093/sysbio/syab035)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提取编号和计票。其他原料见 [G89](../g89/README.md) 和 [EMBL-EBI 使用条款](https://www.ebi.ac.uk/about/terms-of-use/)。未附数据库原件、Chen 工作簿、联系方式或坐标。不把不同处理当独立资料。
