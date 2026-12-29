# G85　同五叶要求未过，暂缓哪一侧会改变结论吗

2026-12-29 UTC · g20261229.85 · [方案](../../docs/research/216-conflict-native-five-protocol.md) · [旧版配对 G82](../g82/README.md) · [七处原要求 G67](../g67/README.md)

**联合未过不能指定应暂缓哪一侧。** G40 原工作层的 19 对冲突中，假设仅暂缓直接冲突块的纳入要求，余 0 对。仅暂缓同块同节点的排除要求，余 16 对。后一种处理仍有其他节点的要求沿树传来。两种都是对旧图的干预，余数少不能判定哪条要求为真。未改写历史分类。

## 回到 Z24 原取样

按照 [G44](../g44/README.md) 的 working/split 六面，检查 G67 七处共 13 个节点与记录组合。原处理及三种 Z24 替代处理共 20 次直接冲突，其中 16 次在完整五叶上 I 按原方向、左 O 和右 O 都分别通过 C。其余四次均是 00496 的 tbm002004，右 O 未过。**所有 20 次都未获得同五叶稳健联合多数**，最高的联合下界是 retained 的 08415/tbm008561，46.3092%。

这里的 C 仅在 O 中表示 e 和外侧 d 配对。I 为 B 或 C 时，分别要求同五叶依次出现 BCC 或 CCC，不合并两种票。详见 [G82](../g82/README.md)。原工作层以 G27 的 same_unit 登记 8,124 个 Z24 参照，排除固定父组内参照得到外侧。旧版共同配对对运行有更严限制，不能混用登记池。所有原处理均按各号实测 d 等权、号内 (L,R) 等权、各号等权，未解保留。全体与原序奇偶两半各任撤一号，最差下界严格大于 50% 才通过。

以原处理 00496 为例，原 O 有 220 号，五叶可测 158 号。在 158 号内，I 的 C 下界 59.6230%，左 O 的 C 下界 59.3115%，右 O 为 37.2081%，联合 CCC 仅 7.4567%。[G43](../g43/README.md) 曾检查其中三块的五题联合计数与基准筛选。本次将 G43 的左 O、右 O、I 次序改按 I、左 O、右 O 排列，逐号核对全部 8,472 格。本次没有按基准方向筛选五叶。

## 三种观测范围和暂缓试验

native 取 Z24 原五叶，loci 只限 G82 有同运行五叶的编号，保留 Z24 在这些编号的全体注册叶；paired 再限完全相同末端，取 G82 的 Z24 全外侧。native 有 52 项，后两者各可测 48 项，均没有稳健联合多数。旧版取样下 00496 无法判读，**缺测保留原要求**。原来 20 条直接冲突记录中，有 4 条因此未测，10 条的 I 只限编号时就失去原方向，另 6 条两种限法仍维持。各次编号、记录、处理均有复用。

下表报告假设联合未过时的剩余冲突数。只暂缓 I 与同时暂缓两侧的剩余数在这里恰相同。

| 工作层处理 | 原冲突 | 原取样只缓 I | 原取样只缓 O | 旧版同叶只缓 I | 旧版同叶只缓 O |
|---|---:|---:|---:|---:|---:|
| G40 | 19 | 0 | 16 | 3 | 17 |
| Z24 retained | 50 | 0 | 43 | 3 | 44 |
| Z24 contracted | 26 | 0 | 22 | 3 | 23 |
| Z24 raw | 41 | 0 | 35 | 3 | 36 |
| OneKP uncontracted | 19 | 0 | 16 | 3 | 17 |
| Chen contracted | 19 | 0 | 16 | 3 | 17 |

OneKP 和 Chen 两种替换面保留原 Z24 观测。先找同节点、同块、同记录在原图确有反向 I 且 O 为 C 的记录，不增加新要求。inner 要求原 I 同向，marginal 再要求左右 O 分别 C，joined 要求联合票严格过线。每块只要一份原触发记录满足就保持。无可比记录也不撤回。对其余块模拟只缓 I、只缓 O、双缓，其他端点保持固定。假设削去端点而未见冲突，不证明新门槛可推广。

## 表和复核

[计数](counts/observed.tsv.gz) 沿用 G67 的 panel、node、block、record、position、R，counts 每项为三票及该份数。逐号去重内侧后核对 G43、[G64](../g64/README.md) 的 O。[记录](results/profiles.tsv) 前四键加 window。available 为 0 时，原读数保留，新判读空白，n 和 quintets 为可用观测个数。[决策](results/decisions.tsv) 按工作层 panel、node、block、window、test 查，original 与 confirmed 分别是原记录和维持者。[图摘要](results/summary.tsv) 按 panel、window、test、defer 查，[余边](results/edges.tsv.gz) 列两端。defer 的 in、out、both 表示三种条件性暂缓。

T 指 [G24 数字树](../topologies/README.md) 的 data 目录。未随表重发原树，见 [NOTICE](../../NOTICE.md)。默认验证，主计与判读可加 --out 新目录另存。无原件可运行第二、四、五行 Python 命令。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.native_five_counts --trees "$T"
"$P" -SB -m tibo.native_five
"$P" -SB -m study.g85.independent.trees --trees "$T"
"$P" -ISB study/g85/independent/check.py
"$P" -SB -m unittest tests.test_native_five
```

主计按分割求票，另路从图距离核对 76,439,832 次含复用五叶观测，并独立核查 1,628 个下界及 162 个图情境。
