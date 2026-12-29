# G48 · 冲突取舍与进入代价

[方案](../../docs/research/173-choice-histories-protocol.md) · [位置集合](domains/domains.tsv.gz) · [断点](results/thresholds.tsv.gz) · [独立推导](independent/README.md)

G40 工作层中，*Eminium* 块在暂缓时有 16 个位置，极大相容方案给出 5 或 9 个位置，另两个位置不属于任何极大方案。非空的 60 个域乘 8 种处理，480 组按位置数归一的最优前沿分布都与对应暂缓域相同。材料在主编码中缺值，位置改变并不必然改变得分。空域没有观测分布。

根为 0、原狭义海生、原多叉、退出代价 1。至少一个布局允许 1 次进入与全部布局都允许的进入代价分别为工作层 9 和 10，严格层 13 和 14。断点含并列。另见 [G51 缺值](../g51/README.md)、[G62 二叉细化](../g62/README.md)。复算用 `.venv/bin/python -SB -m tibo.choice_positions` 与 `.venv/bin/python -SB -m tibo.choice_histories --chen "$CHEN"`，补表见 [G29 来源](../marine_inputs/README.md)。
