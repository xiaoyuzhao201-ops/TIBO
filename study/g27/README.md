# G27 · 一对蜡梅属取样改变了哪条分支？

**g20261227.27**　[最终工作树](g25/results/working.nwk) · [最终严格树](g25/results/strict.nwk) · [差异汇总](delta/summary.json) · [独立重建和临界案例](recheck/README.md) · [位点包](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.27) · [研究方案](../../docs/research/150-voucher-scope.md)

新增的唯一配对让严格树多保留了一枝，`i10-n40169`。此前该枝已经通过 Kew 局部门槛，在工作树上可见。与另一个研究对齐时，它的第二个子支整侧缺失，无法直接检验。现在有了对端，能回到同一条原边上作比较。

## 为什么只动这一对

[Lv 等 2020](https://doi.org/10.1111/tpj.14874)对 *Chimonanthus salicifolius* 的组装与转录取样有不同来源说明。三个记录共用 BioSample，不足以合成一个单位。新的配对只认两端都直接指向的运行号 `SRR11109040`。[取样溯源与保留的反例](../voucher2/README.md)给出原文位置、登记字段、完整摘要和未能确定的内容。

| Kew 原记录 | Kew 样本 | Zuntini 样本 | 这次处理 |
|---|---|---|---|
| `tbm019277` | `k4-s04365` | `s17315` | 旧配对，子支 A |
| `tbm019281` | `k4-s04369` | `s31858` 即 `tbm009489` | 新配对，子支 B |
| `tbm019280` | `k4-s04368` | 无 | 仍单列，只有组装对应 |

候选组包括 4364 至 4369 六份 Kew 取样，其中只有 A、B 各一份得到对端。姊妹 C 是 4363，其对端是 9466。按共同运行配对表示观测来源复用，不能据此认定同一单株或馆藏。两端使用同一材料会限制证据的独立性。

## 从原边到最终树

[原四侧核验](initial/README.md)沿用 G22 的两子支、姊妹和其余取样。353 个位点中 339 个能看见新增 B。四种 Zuntini 处理各有 328 个位点可比，与 Kew 完全配对后各 292 个。六个主面板的 AB 比例在撤去任一可测位点后仍至少为 0.98165，另两项同运行诊断也同向。宽交集上的发表树状态从未评估变为显示同一投影。这些情况都只适用于实际留下的取样。`i10-n40169` 没有落入后面直接对手的争议集合，因此不能说后面三种检验又独立支持了它。

| 用同一份新登记重跑的阶段 | 工作层，前 → 后 | 严格层，前 → 后 |
|---|---:|---:|
| [G23 外部研究直接比较](g23/results/summary.json) | 11,849 → 11,849 | 2,833 → 2,834 |
| [G24 对 Kew 原树](g24/results/summary.json) | 11,805 → 11,805 | 2,800 → 2,801 |
| [G25 两侧近邻](g25/results/summary.json) | **11,782 → 11,782** | **2,794 → 2,795** |

表内均为相同 20,475 份锚点上的非根内部组。G23 的严格层列名为 `challenged`。严格层的 31 个发表树异议分组全都保留，5 个与 Kew 原树交叉，27 个与其他研究交叉，其中 1 个两边都涉及。严格树根下依然有 1,199 个直接子节点。它们表示尚未恢复的分辨率。

## 大量数字变了，判读为何不变？

所有比较先按同单位、相同完整运行或宽交集分别重建，再逐个检查成员、原枝和位点顺序。主比较仍以至少两个可测位点和撤一后严格过半为门槛。未解四叶留在分母，固定三叶及其他诊断不参与主表决。

| 后续检验 | 有方向的四区问题 | 成员变动 | 面板 × 问题 × 位点 | 其中整数有变动 | 有变动且四侧可测 |
|---|---:|---:|---:|---:|---:|
| G23 | 3,995 | 3,957 | 8,428,960 | 8,048,538 | 3,685,294 |
| G24 | 1,285 | 335 | 1,044,880 | 681,390 | 197,546 |
| G25 | 9,294 | 2,270 | 5,614,135 | 1,539,060 | 680,746 |
| 合计 | 14,574 | 6,562 | 15,087,975 | 10,268,988 | 4,563,586 |

各阶段有资料和问题复用。表中合计是核对工作量，不能当独立遗传观测数。变动包括一侧数量增加但仍缺另一侧的情形。后续三个阶段没有新增四侧可测格。原有 6,243,067 个可测格中，新增成员改变的方向计数没有使任何面板的整体或交替半集跨过判读门槛。近邻 45,536 条对照中有 18,400 条数值改变，判读都未变。原四侧的恢复单列于上节，分母不能混用。

- G23 的新增成员全都位于远端 D。G24 把 950 对对手分别投影。排除缺区和合并重复问题后，改变的 335 项中 314 项只增 D，另有 6、8、7 项分别在 X、Z、Y 增一份。
- G25 的 3,580 个情境中有 2,614 个更改了包含对照的范围。两侧近邻主比较真正改变成员的只有 32 个情境，涉及 5 个候选。[逐一核对](scope/README.md)区分祖先选择、区域成员、对手复用、缺区和同位点对照。
- 整数核验对每个格要求相同，或只有一个区域多一个可见末端。后一种情况下三个已解方向与未解方向的计数差必须都非负，和恰等于另外三区的可选数乘积。每项按两次登记各自的真实位置核对，不能仅凭旧试验编号相同认定范围相同。

## 恰好一半算不算通过

[独立核查](exact/thresholds.json)对前后两版各 88,160 条面板与对照分别检验全体和两个交替半集。每个位点的方向比例向下取整到 2⁻⁶⁴ 的网格，去除最大者后，最低平均的误差仍小于一个网格。离半数足够远的方向可直接用整数界限裁定。区间触及门槛时，改用原四叶分子与完整分母逐项加成精确分数。两版合计 [1,406 个临界方向](exact/boundaries.tsv)全部恰好为 1/2，每版有 71 个出现在完整面板、332 个在第一半、300 个在第二半。没有将等于一半视为过半。

## 改登记与改树是两件事

[完整成员检查](extent/README.md)从 30,770 条原记录重建 22,005 个单位。针对既有 18 棵历史树和 36 棵 G26 全材料树合计 8,929 种非根内部组，此次合并没有新增或修复不可表达项。早先登记变化造成的 226 组不可表达仍然存在。`i10-n35504` 在两种旧登记各有一个条件唯一的 G26 工作层新增组，实际成员却不同。如果把缺的记录强加给原组，锚点会变成它的父组。新登记没有产生新的全材料联合拟合。

## 按编号查证

在仓库根目录用 Python 3.11 以上运行。日常查询与下列汇总核验只需标准库。重放源位点另需 C++17。`g23`、`g24`、`g25` 子目录是 G27 内的三个阶段。检索必须带版本及阶段，旧版保留在上级的相应研究目录。部分编号只与原问题、对手或前三个区域有关。

```sh
python3 -m tibo.revision i10-n40169
python3 -m tibo.revision i10-n00004 --details
python3 -m tibo.revision --summary
python3 -m tibo.revision --verify
python3 -IB study/g27/scope/span.py --verify
python3 -IB study/g27/recheck/judge.py --verify
python3 -IB study/g27/extent/extent.py --verify
python3 -IB study/g27/extent/extent.py --group tbg1e671c11c63a32629bba
```

`--verify` 重建三阶段输入及树、面板判读、全部候选差异、四区成员与摘要。未提供位点包时，从已存整数核验摘要读取两版位点格的变动数，检查覆盖界限和各方向计数总差。完整逐格核验使用下列命令。

- [逐候选](delta/candidates.tsv.gz)的各列是两个字符，按旧版、新版顺序分别记 0 或 1。`01` 是加入，`10` 是退出。`changed` 给出全部有变动的层。
- [逐问题](delta/queries.tsv.gz)以 `stage`、研究、政策、`prior` 和 `current` 对应两版。`added` 为空表示成员相同。区域摘要依 X、Z、Y、D 次序对四个 20,475 位成员掩码拼接后计算 SHA-256，每区按小端占 2,560 字节，末端号从 1 开始。另有[原表与重建表的范围核对](scope/ledgers/)。
- [逐面板](delta/panels.tsv.gz)再分处理和方向。`same_usable` 表示两侧可测，`newly_usable` 表示新增可测，`changed_cells` 包含仍然缺侧的改动，`changed_usable` 要求变动后四侧齐全。四个方向数为增加量。[按处理统计](delta/breakdown.tsv)允许直接查表。
- [近邻情境](delta/contexts.tsv.gz)按原候选、对手、研究和登记定位。[对照](delta/controls.tsv.gz)的 `different` 检查除编号外的数值和判读，`changed` 只列覆盖和方向类别变化。缺区、没有可测位点、单个位点、未分清及反向均分别保留。

## 从数字树重放

从 [G23](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.23)、[G24](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)、[G25](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.25)和 [G27](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.27) 取各自的 `quartets.zip` 并解压。另取 G24 的 `TIBO-numeric-trees-r1.zip`，保留原 ZIP 和解压目录。各包放在仓库根时可运行如下命令，两个 scratch 目录都需是新路径。

```sh
python3 -IB study/g27/initial/verify.py TIBO-numeric-trees-r1.zip scratch-initial
python3 -m tibo.revision --verify --cells TIBO-G27-quartets \
  --previous TIBO-G23-quartets TIBO-G24-quartets TIBO-G25-quartets
python3 -IB tools/g27_release.py --trees TIBO-numeric-trees-r1/data \
  --recount scratch-g27 --independent \
  --previous TIBO-G23-quartets TIBO-G24-quartets TIBO-G25-quartets
python3 -IB tools/independent/thresholds.py --cells scratch-g27 \
  --previous TIBO-G23-quartets TIBO-G24-quartets TIBO-G25-quartets
```

第一步重新生成 G22 核验中实际变动的来源面板和同运行诊断。未变的 Chen、OneKP 原四侧沿用既有观测。第二步按[两版位点清单摘要](transcripts.json)检查已存逐位点整数。第三步从已公开数字树重新计数，另用独立实现检查每个方向与可见数。最后一步核对门槛，接收第三步的输出。若直接做第三步，可省去下载 G27 位点包。末端登记、位点缺测、折叠和上游推断仍限制解读。

[第三方数据与署名](../../NOTICE.md) · [研究方案](../../docs/research/150-voucher-scope.md) · [下一项跨条件检验](../../docs/research/151-common-members.md)。本页以[仓库中的目录](https://github.com/xiaoyuzhao201-ops/TIBO/tree/g20261227.27/study/g27)为准。
