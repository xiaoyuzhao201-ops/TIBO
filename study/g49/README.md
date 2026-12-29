# G49 · 换处理再撤一号

[方案](../../docs/research/174-crossed-removals-protocol.md) · [联合结果](results/joint.tsv) · [逐项](results/solutions.tsv.gz) · [独立重放](independent/README.md) · [事后阈值检查](independent/THRESHOLDS.md)

每层 10,614 个条件，含每个处理下的零撤。严格层 10,573 个可行，41 个无解均涉及 Z24 retained 的单撤与 *Eminium* 冲突。工作层没有全硬解。按原规则处理冲突后，工作层保持 170 个新增唯一组，严格层为 374 个。分别通过两种单项检验仍遗漏一次交互，`i10-n36204` 在 Z24 contracted 的 50 个撤号条件丢失唯一性。见[交互项](results/interaction.tsv.gz)。无解条件的诊断值只适用于暂缓。

从 [G41](../g41/README.md) 替代整数目录 A 出发，依次运行 `.venv/bin/python -SB -m tibo.crossed_counts --cells "$A"`、`.venv/bin/python -SB -m tibo.crossed_scores` 与 `.venv/bin/python -SB -m tibo.crossed_results`。
