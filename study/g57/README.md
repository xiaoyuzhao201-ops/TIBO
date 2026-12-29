# G57 · 撤去参照后哪些海生解释改变

[方案](../../docs/research/184-reference-histories-protocol.md) · [主条件](results/primary.tsv) · [逐项变化](results/changes.tsv.gz) · [独立定位](independent/README.md) · [原树对照](../g58/README.md)

固定 [G42](../g42/README.md) 的 362 个单位和性状，只改变 [G54](../g54/README.md) 的参照作用。严格层原码、根 0、进退等价下，除一项全硬无解的诊断外，20,437 次保持，35 次只改数量，2 次改变最优集合。

| 单独撤去 | 只留唯一组 | 完整布局中的最优解释 |
|---|---|---|
| *Maundia* | 2 进 4 退 | 2 进 3 退和 2 进 4 退各半 |
| *Phyllospadix* | 2 进 10 退 | 2 进 3 退占 4/9，3 进 3 退和 6 进 3 退各占 2/9，7 进 3 退占 1/9 |

计数对应可行位置，不能作演化概率。共核 40,952 个条件索引、64 个位置类型、9,216 项设置、37,517 行结果、32,909 次见证和 1,394 个不同实例。补表按[来源说明](../marine_inputs/README.md)准备。

```sh
P=.venv/bin/python
"$P" -SB -m tibo.reference_query tbuc596ab43cf23829a536d
"$P" -SB -m tibo.reference_query tbu58aeca9b70144b22845b
"$P" -SB -m tibo.reference_query --verify --chen "$CHEN"
```
