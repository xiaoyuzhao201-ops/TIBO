# 162　选哪些位点、选哪些叶，能否分别改变判读

2026-12-27 UTC　研究 `scope37.20261227.1`　[TEL 0.16.0 本地资料 p20261227.2](../../study/tel_followup/README.md) · [方案与事后增补](162-tel-followup-protocol.md)

这是一项看过 G37 端点结果后的敏感性分析。在两道已经稳健反向的题里，**只把位点限制到共同范围可测的编号，就能在原树和原叶集上复现反向**。其余主问题中还有 35 个版本与题号组合，在起点、终点判读相同，中间判读却发生变化。只比较端点会漏掉这类变化。

## 从同一早期树上分两步取值

对 [G33 的有序问题](../../study/g33/inputs/cases.tsv.gz)，按 [G37 的八组整数](../../study/g37/counts/manifest.json)取 `n1` 与 `m134_1`、`n2` 与 `m234_2`。字母 n 表示固定早期版树上的自身范围，m 表示对每个编号逐叶取三版共同实见。限制叶集仍用原早期树，不把另外两棵树上的方向混进来。每个问题各有 353 个原编号位置。计数以 X、Z、Y、D 四区中各选一份为单位。XZ 表示 X 与 Z 在诱导四叶中同侧，XY、YZ 同理，U 表示未解。

**N** 是自身有值的编号及叶。**M** 用共同叶。**S** 保留 M 有值的编号，恢复到 N 的叶。**E** 是 N 中 M 不再有值的编号。以每方向数除以四区叶数乘积，按有值编号等权求均值。缺任一区不给票，实测未解留在分母。至少两个编号、任撤一个后仍严格过半才定向。奇偶分半沿用 353 个编号的零基原位置。所有门槛都由有理数判断。

| 早期版 | 主问题 | 两端可测 | N 与 M 不同 | 其中 S 与 M 相同 | 其中 S 与 N 相同 | N 与 M 相同但 S 不同 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Kew 1.1 | 2,746 | 230 | 60 | 54 | 6 | 7 |
| Kew 2.1 | 2,746 | 2,410 | 393 | 354 | 39 | 28 |
| 两版分别计 | 5,492 | 2,640 | 453 | 408 | 45 | 35 |

每版另有 91 题仅用于诊断。两端均无票的 2,852 项未计入可测项。表中 453 次变化有 451 次涉及未定，只有两次是稳健方向相反。35 项中 31 项为未定 → XZ → 未定，3 项为 XZ → 未定 → XZ，1 项为 XY → 未定 → XY。题与题重用树、材料和位点。表中次数只作条件对比，不作为独立重复。

## 最接近一半的反例

两例都在 2.1。XZ 的均值变化以百分点表示，分项分别用 S−N、M−S，合计用 M−N。先保留完整精度，最后再显示舍入值。

| 节点与对手 | 题号 | N / S / M / E 有值编号 | 只限编号 | 再限叶 | 合计 |
| --- | --- | --- | ---: | ---: | ---: |
| `i10-n21335` 对 `r3-n07673` | `g33-5cbcd632da145842c1b8` | 50 / 8 / 8 / 42 | +31.8504 | −1.4884 | +30.3619 |
| `i10-n38161` 对 `r3-n06413` | `g33-c2d467617a732679a6a7` | 156 / 23 / 23 / 133 | +17.2882 | +0.4348 | +17.7230 |

两例的 N 与 E 均为 XY，S 与 M 均为 XZ。前者限制叶略微抵消了限制编号带来的 XZ 增量，后者略为增强。[逐位点原整数](../../study/tel_followup/loci.tsv.gz)保留两题各 353 个位置，包括零覆盖和已测零。两题均未在所有分半中重复同一判断。

第二题的 S 撤 5355 后，XZ 均值为 **1437210776897 / 2874401996400**，约 50.0003402%。再撤 5865 后仅 47.6194040%。M 的最不利组合为 4889 和 5355，余 48.0956142%。第一题的 S、M 同时撤去 5919 和 6641 后，仍各有 53.1607432% 和 51.1761632%。这是按每题每范围穷举同一区内所有两两组合后得到的一组最低值见证。两题 8 个范围共 23,516 对。存在并列时保留原位次靠前者。

对所有主问题的各范围，再用撤去原方向份额最高的两个位点求最不利均值。按 N、S、M、E 顺序，保持原方向的各为 1,628、1,859、1,849、1,345 项，跌至一半或以下的各为 27、93、85、65 项。各有 0、2、2、2 项仅两个有值位点，撤二无均值。其余原本无稳健方向。撤二是看到临界值后追加的检验，不回改 G37 的撤一标准。

## 共同问题与共同四叶的差别

[G35](../../study/g35/README.md) 的 64 题与 [G36](../../study/g36/README.md) 的 50 题只有 `g33-02c3cef1765a40ef9c4f` 重合，指向 `i10-n07643`。各自固定的四区角色相同，却可能实际用不同取样。仅看 Kew 2.1、3.0、4.0，在 G36 有 150 个可测编号。再要求三种 GPWG III 处理都出现同一四叶时，307 个共同非分拆编号中没有一组可比。

[逐取样交集](../../study/tel_followup/overlap.tsv.gz)直接显示原因。Z 侧仅有两项。4194（ERR7599432）在 2.1 有登记，在 GPWG III 主面没有。4196（SRR16103887）在 GPWG III 主面有登记，在 2.1 没有。1.1 两项均缺。因而即使只增补一个早期版本，Z 也无共同取样，不能以同名或其他叶替代。

把 Kew 限为 3.0、4.0 时，五面同时有值的 84 个编号提供 28,834 次同四叶配对。五面全体均稳健为 XY。4.0 偶数位半组未定，奇数位半组 XY。三个 GPWG III 处理共用材料，两份 Kew 也有大量依赖。这里既没有增加独立研究数，也无法识别差异的生物学原因。

## 字段、复算与交接

- [windows](../../study/tel_followup/windows.tsv.gz) 的 22,696 行以 `early,test,window` 定位。保留票、两半、四方向总数与均值、已解方向删一下界及撤二状态。`missing` 为无票，`single` 为只有一个编号，`mixed` 为未过线。`not_directional` 不执行撤二，`too_few` 无法撤二，余下为 `lost` 或 `kept`。
- [effects](../../study/tel_followup/effects.tsv.gz) 每个早期版和题号一行。p2 初稿写出差值时重复使用起点列名，使 N→S 没有独立列。现有列 `N_xz` 等为 **M−N**，`S_xz` 等为 **M−S**。保留 p2 全部字节，明确两列含义。下列独立命令输出 `NS_*`、`SM_*`、`NM_*`，分别为 S−N、M−S、M−N。以原整数复算，避免将两列舍入后相减。原判断不依赖这些显示列。
- [opposed](../../study/tel_followup/opposed.tsv) 对两道反向题各存四个范围的最不利位点、精确分数与撤二结果。[shared](../../study/tel_followup/shared.tsv.gz) 每一非分拆编号各存四种比较。`mode` 是 Kew 面号，`words` 的顺序总为 GPWG III 主、严格、精简，再接 Kew 升序，与 G35 原五面表的 Kew 两列次序相反。A、B、C、U 分别为 XZ、XY、YZ、未解。`exterior` 存在各面共同出现的 D 侧编号，只有 X、Z、Y 同时齐全时才逐个生成方向串。[profiles](../../study/tel_followup/profiles.tsv) 逐面按相同编号等权汇总。
- [主程序](../../tibo/study_followup_scope.py)按最小公倍数归一并用[树距离](../../tibo/study_followup_joint.py)读配对。[独立程序](../../study/tel_followup/check.py)只依赖标准库，逐格分数求和，以共同祖先数读树，遍历试删全部两两组合，并逐项检验 N 的加权还原及全部差值。两种实现均依赖同一批已归档数据。

```sh
.venv/bin/python -m tibo.study_followup_scope
.venv/bin/python -SB study/tel_followup/check.py --decomposition new-deltas.tsv
.venv/bin/python -m tibo.ledger --release p20261227.2 --check
.venv/bin/python -m tibo.ledger --release p20261227.2 scope37.opposed --row 2 g33-c2d467617a732679a6a7 S
.venv/bin/python -m unittest tests.test_study_followup tests.test_ledger tests.test_study16
```

资料版 `p20261227.2` 在 TEL 0.16.0 内登记 G35–G39 与本项。保留 [G38 的取样切换](../../study/g38/README.md)与 [G39 的单组成员上下界](../../study/g39/README.md)。两者均未写成演化事件。只增加已有类型的研究、附件、视图和成员集。G33 专用规则不套用于其他研究。初版和本版在同一 SQLite 库中往返，两种编码摘要各自相同，完整性及外键通过。重建完整研究需另按各来源说明复核上游提取。当前为自动计算与程序间交叉复核，仍需研究者审读。

原始来源包括 Board of Trustees of the Royal Botanic Gardens, Kew 的 [1.1](https://sftp.kew.org/pub/paftol/releases/1.1/kew_tree_of_life_release_notes_1.1.txt)、[2.1](https://sftp.kew.org/pub/paftol/releases/2.1/kew_tree_of_life_release_notes_2.1.txt)、[3.0](https://sftp.kew.org/pub/paftol/releases/3.0/kew_tree_of_life_release_notes_3.0.txt)、[4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)及 [Baker 等](https://doi.org/10.1093/sysbio/syab035)。早期版本保留署名与 CC BY 4.0。[Arthan 等，GPWG III](https://doi.org/10.1111/nph.20263) 的 [Zenodo v3](https://zenodo.org/records/13778480) 列有 CC BY 4.0 和 GPL-3.0-or-later。本项使用归档数字树及标识，未取用上游软件。各来源条件见 [NOTICE](../../NOTICE.md)。下一步应把单组边界与多个组能否同时成立分开登记。未复核标本鉴定、位点同源性或原作者整套树估计。
