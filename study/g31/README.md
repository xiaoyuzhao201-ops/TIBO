# G31 · 共同可见与各自可见会给出相反的判断吗

2026-12-27 UTC　`g20261227.31` ｜ [先行方案](../../docs/research/154-observation-windows.md) · [结果](results/summary.json) · [469 个分歧候选](results/disputed.tsv) · [触发条件](results/blockers.tsv) · [第二套实现](independent/README.md) · [计数下载](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.31)

**会。** 无患子科的 `i10-n12972` 能通过 [G30 的局部对照](../g30/README.md)，却在更大的观测范围遇到反向证据。靠近争议位置和取所有外侧材料也会得出不同结论。这里保留相冲突的判断，公开每项所用的叶、问题号和位点。没有改写 G27 或其他既有层。

## 先看一处可复查的反向

候选 `i10-n12972` 含 41 份 Kew 锚点，发表对手 `z24-6e8fa5106f638c01`。按同单位登记，两边能匹配的共同侧 X 有 31 份，候选独有侧 Z 有 1 份，发表对手独有侧 Y 有 2 份，其余 D 有 8,090 份。两树的最近外侧 DA、DB 在本例完全相同，均为 D 中的 5 份。每个位点四区各取一叶，XZ 是候选方向，XY 为发表对手，YZ 为第三方向，未解留在分母。下表仅看 Zuntini 等 2024（Z24）一面。

| 外侧 | 观测条件 | 有值位点 | XZ | XY | 任撤一位点后的主要方向最低值 | 结果 |
|---|---|---:|---:|---:|---:|---|
| 全 D | M 共同材料 | 24 | 65.97% | 31.82% | 64.49% | XZ |
| 全 D | S 同位点，放宽材料 | 24 | 65.97% | 31.82% | 64.49% | XZ |
| 全 D | E 其余可测位点 | 129 | 38.68% | 55.29% | 54.94% | XY |
| 全 D | N 各自全部可测 | 153 | 42.96% | 51.61% | 51.29% | XY |
| 近邻 5 份 | N 各自全部可测 | 153 | 52.66% | 26.40% | 52.35% | XZ |

全 D 的问题为 `g25-5ab5685cdd375db8686c`，近邻为 `g25-18886a3246500e962b50`。两者 N 的可测编号相同。Kew 一面用 N 的 26 个位点，两项仍稳健 XZ。改用同运行登记，Z24 全 D 在 N 下的 XY 为 51.60%，撤一最低 51.29%。两套登记复用大量材料，不是两个独立重复。

G30 的主问题只取其中 25 份 X、1 份 Z、2 份 Y 和上述 5 份近邻，用的是 Buerki 等另外一套归档树。即使仅看 Z24 的同一批 153 个位点，G30 此范围也是 XZ 过线。这里的反向需要同时说明使用哪个研究、哪些位点、哪些成员和哪种外侧。D 内成员数较多不构成独立重复。不能由此认定某些基因或某次筛选造成历史改变。

## 分类差异

所有条件分别从 G27 末阶段出发。工作层遇到任一项稳健反向便收起。严格层还要求各项均稳健 XZ。这一轮的主要检验使用 D、DA、DB，均分两面核验。没有相关情境就保留原状态，标明未测。位点等权，至少两个有观测，任撤一个位点后方向仍严格过半方可通过。证据不足与反向分列。

| 逐位点观测范围 | 锚点工作层 | 锚点严格层 | 曾有分歧且仍在严格层 | 其中有 G28 唯一完整成员 |
|---|---:|---:|---:|---:|
| M　每个位点只取双方实见的相同材料 | [11,782](../g27/g25/results/working.nwk) | [2,795](../g27/g25/results/strict.nwk) | 31 | 8 |
| S　固定 M 的可测编号，允许各面自己的登记材料 | [11,780](results/S_working.nwk) | [2,795](results/S_strict.nwk) | 31 | 8 |
| N　各用自身可见的登记材料及全部可测编号 | [11,764](results/N_working.nwk) | [2,788](results/N_strict.nwk) | 24 | 5 |

- 每棵树保留同样 20,475 份 Kew 锚点。N 工作层收起 18 组，触发反证均来自 Z24 面的 XY。N 严格层收起 7 组，其中仅 `i10-n12972` 也从工作层收起。其余六组 `06671、09173、11658、12952、26911、27122`（均省略 `i10-n`）为未决。七组此前都曾通过 G11，旧证据仍保留。
- S 与 N 工作层互不包含。S 单独收起 `i10-n37369`，N 与 S 都收起 `i10-n04428`。按不同观测条件独立核对方能发现这一区别。四舍五入后的 50.00% 不能判阈值，见[边界](independent/limits.tsv)。
- 仍有分歧的 24 个严格分组中，5 组与 Kew 原树交叉，20 组与外部研究树交叉，1 组重复。与 Kew 交叉的 5 组均通过此次相关问题的两半检验。全部 24 组中有 20 组通过该分半条件。两半及历史核验没有成为新的分类门槛。
- 另将相应的删除清单作用于 [G28 成员唯一的树](../g28/README.md)，得到 22,005 单位的 S [工作](results/S_whole_working.nwk) 6,265、[严格](results/S_whole_strict.nwk) 1,093，以及 N [工作](results/N_whole_working.nwk) 6,256、[严格](results/N_whole_strict.nwk) 1,090。这是附加展示，原来多解或无解的成员不能靠放宽位点规则解决。N 严格层保留的 24 组中，`09361、09383、09385、21038、21211` 具有唯一完整成员。用 G28 原条件，`40515` 仍无解。此处的成员唯一和遗传方向是两个问题。

## 统计的分母

[登记及问题](../g27/g25/inputs/manifest.json)包括 2,204 项 G23 与 410 项 G24 来源情境，涉及 469 个既有分歧候选中的 338 个。G24 的 Kew 对手只取有 Z24 配对的比较，其余原检验仍有效。两种登记分别为 8,124 和 7,273 对。每个问题的基础全集固定。通过配对的同一材料在具体位点不一定同时出现。

1. 去重后 6,516 个有向问题，交集与重找近邻列为诊断。每题 353 个编号，计 2,300,148 个组合。[可测性](counts/coverage.tsv.gz)逐编号区分双方能取同一四叶 `M` 864,797 个、双方各自能测但没有共同完整四叶 `B` 2,505 个、仅 Kew `K` 210,732 个、仅 Z24 `Z` 340,702 个、双方均缺 `.` 881,412 个。序号见[索引](counts/index.json)。例如 `B` 不能并入 M。含空外侧的问题仍列在表里。
2. 两个研究面板合计 4,600,296 个新增整数格，N 下实测 2,286,038 格。E 为各自 N 中 M 不可测的编号，包含 B。每个方向用 S 与 E 各自的有值位点数加权，还原 N。分解顺序固定为先在已有位点放宽材料，再放宽位点。若 M 缺测则不作数值相减。
3. [两两转移](results/transitions.tsv)以 13,032 个问题面板计，M → S 有 60 条判读改变，S → N 有 918 条，M → N 有 930 条。M → N 中 22 条由稳健 XZ 直接转为稳健 XY，均在 Z24，同单位、同运行各 11 条。数量包含重复取样与诊断问题，不能按面板数推断独立分支数。

## 查一项，核全表

Python 3.10 及以上标准库。前四条只用版本源码。`--locus` 默认给该编号的可测性。带两份计数档案时再列出每面四区大小、四类方向整数以及整个问题的精确平均数与撤一下界。`left` 为 Kew，`right` 为 Z24。`half0`、`half1` 按原文件次序交替，不删除缺测后重排。

```sh
python3 -B -m tibo.availability --verify
python3 -B -m tibo.availability i10-n12972 --branch z24-6e8fa5106f638c01 --policy same_unit
python3 -B -m tibo.availability i10-n12972 --test g25-5ab5685cdd375db8686c --locus 4527
python3 -IB study/g31/independent/recheck.py
```

[问题面板](counts/panels.tsv.gz)的 `vote` 来自整数比较，展示比例按 17 位有效数字存储。[比例差](counts/effects.tsv.gz)中 `MS` 为 S 减 M，`SN` 为 N 减 S，`MN` 为 N 减 M。[逐情境](results/contexts.tsv.gz)与[全候选判断](results/decisions.tsv.gz)保留原编号与未检验项。所有完整重算均应在本发行版源码根目录运行。

解压 [G27 的计数](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.27)及 [G31 的计数](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.31)。独立程序按整数表导出全部主结果，项目命令重新计算并逐项核对四个条件、各半、各方向。各次写入须指定未占用的输出目录。

```sh
P=TIBO-G27-quartets/g25
N=TIBO-G31-windows
python3 -IB study/g31/independent/recheck.py --paired "$P" --own "$N" --dump check31
python3 -B -m tibo.availability --verify --paired "$P" --own "$N" --review check31
python3 -B -m tibo.availability i10-n12972 --test g25-5ab5685cdd375db8686c --locus 4527 --paired "$P" --own "$N"
```

从 [G24 的九套数值树](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/g20261227.24)复算整数还需 C++17。项目程序与独立的 [recount.cpp](../../tools/independent/recount.cpp) 分别计算，对比每一项。G31 只取其中两套最终核位点树。

```sh
T=TIBO-numeric-trees-r1/data
mkdir scratch31
python3 -IB tools/window_replay.py --trees "$T" --output scratch31/native
python3 -IB tools/independent/recount.py --study g31 --trees "$T" --trials scratch31/native --build scratch31
python3 -B -m tibo.availability --verify --paired "$P" --own scratch31/native
python3 -IB tools/window_release.py --own scratch31/native --out scratch31/download
```

来源为英国皇家植物园邱园 [PAFTOL 4.0](https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt)、[Baker 等](https://doi.org/10.1093/sysbio/syab035)、[Zuntini、Carruthers 等](https://doi.org/10.1038/s41586-024-07324-0)与 [Zenodo 10778207](https://doi.org/10.5281/zenodo.10778207)。沿用重编号的数值拓扑，在原始方向及未解状态下按问题投影计数。原数据采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。原始资料与软件许可见 [NOTICE](../../NOTICE.md)。
