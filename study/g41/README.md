# G41 · 单独换一项研究的树

[方案](../../docs/research/164-panel-sensitivity-protocol.md) · [独立计数](independent/README.md) · [叶和分支变化](splits/README.md) · [整层求解](constraints/README.md)

以 [G40](../g40/README.md) 为原条件，Z24 单换 retained、contracted、raw，OneKP 单换 uncontracted，Chen 单换 contracted。三项研究的材料和编号在各自口径内对齐。五个替代面板核对 310,295,564 格。在六种条件的严格层都过关且保持完整成员的新增组为 382 个。工作层全硬均无解，按各自冲突端点暂缓后，172 个新增组保持。见[汇总](results/persistence.tsv)、[每层结果](results/summary.tsv)、[冲突路径](results/paths.tsv)。不同处理复用原材料，不累计为独立支持。

在项目根目录运行 `.venv/bin/python -SB -m tibo.sensitivity_read` 核对差分。原树重放依次用 `tibo.sensitivity_counts --trees "$T" --cells "$A_NEW"`、`tibo.sensitivity_scores --cells "$A_NEW"`、`tibo.sensitivity_results`。以 `.venv/bin/python -SB -m` 为命令前缀。T 同 G40，A_NEW 需为空缺路径。见[交叉撤号](../g49/README.md)。
