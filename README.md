# TIBO · 演化分类系统

**Tree of Innovations and Biological Origins** is an open research project on genetic evidence for angiosperm relationships and the representation of evolutionary events.

TIBO 从被子植物的遗传取样和已发表的基因树出发，建立可追到材料和证据的无等级分类。学名、科和目用于索引与事后检验。遇到与已发表系统树不同的分组，可以直接比较两种解释涉及的材料，并保留不确定性。

[G11 留出检验与跨版核对](study/g11/README.md) · [G23 研究结果与复算](study/g23/README.md) · [比较方案](docs/research/146-challenge-protocol.md) · [TEL 0.15.0](docs/tel/README.md) · [类型索引](docs/tel/type-index.md) · [理论模型](docs/theory/model.md) · [设计调研](docs/research/00-standards.md) · [许可及来源](NOTICE.md)

## 按遗传证据检查竞争分支

[G23 工作树](study/g23/results/working.nwk)覆盖 20,475 份 Kew 取样，保留 11,849 个非根分支。其中 208 个与其他发表树交叉。[更严格的复核](study/g23/results/challenged.nwk)要求原四侧有跨研究位点支持，遇到交叉时所有直接比较也须支持。通过该层条件的 2,833 个分支中仍有 31 个存在发表树异议。

在项目根目录复算三棵公开树和对照结果，或逐条查看实测分支。以下命令仅需 Python 标准库。

```sh
python3 -m tibo.challenge --verify
python3 -m tibo.challenge i10-n01283
python3 -IB tools/g23_controls.py
```

[比较表](study/g23/controls.tsv) · [摘要](study/g23/results/summary.json) · [方法与假设](docs/research/146-challenge-protocol.md)

## 让一份事件记录接受检验

TEL 把遗传变化、文献描述、观测、树上位置和模型解释分开。高层事件可以引用子事件与竞争假说。没有证据的因果边、序列和年代保持空缺。

以下步骤使用标明为 synthetic 的合成测试文件，供练习语义校验和版本存储。建议 CPython 3.14。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m tibo validate tests/fixtures/modern.tel
.venv/bin/python -m tibo --db demo.sqlite ingest tests/fixtures/modern.tel
.venv/bin/python -m unittest discover -s tests -p 'test_database.py'
.venv/bin/python -IB tools/language_reference.py
```

[结构规范](docs/tel/tel.schema.json)与[语义校验](tibo/validate.py)共同约束一份文档。数据库使用 SQLite，按[迁移文件](migrations/)建立。两份同名、不同内容的资料不能覆盖彼此。

## 研究范围

- [系统发育分析](tibo/systematics/)将材料登记、树上关系和名称分开保存。大尺度数值重算另用 [Python 与 C++17](tools/)。
- [事件运算](docs/theory/event-operations.md)、[状态重建](docs/theory/ancestry.md)及[时间约束](docs/theory/clock.md)讨论可逆条件、并列解释和无法恢复的信息。
- [测试集](tests/)包含自足的合成例子和基于馆藏的集成测试。`build`、`verify` 和部分分析命令需要研究者另行取得对应版本输入。原始整包、外部许可未统一的资料和本地缓存不随 Git 分发。文档中注明“本地”的路径指研究环境。
- 项目使用 AI 辅助编程、资料摘录和计算检查，科学解释仍需独立复核。发现冲突时欢迎[提交问题](https://github.com/xiaoyuzhao201-ops/TIBO/issues)，附版本、分支或事件编号、可核对的资料和复现步骤。

Original source code is released under the [MIT License](LICENSE). Scientific records and illustrations have separate use and attribution terms. See [NOTICE](NOTICE.md).
