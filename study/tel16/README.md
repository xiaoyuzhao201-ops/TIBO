# TEL 0.16.0 · 一份能从分支查回材料的研究记录

**公开资料 `p20261227.1`**　[行式 TEL](public.tel.gz) · [等价 JSON](public.tel.json.gz) · [摘要与规模](manifest.json) · [表、主键和研究的对应](bindings.tsv) · [材料表](records.tsv.gz) · [语法](../../docs/tel/README.md) · [设计决定](../../docs/decisions/0004-tel-registration.md)

这份文档记录 TIBO 在 G10、G11、G18、G20 至 G34 的 18 项研究。读者可以从同一材料的不同登记位置查到一条分支的竞争解释，再从分歧查回同一个位点的配对计数。每张证据表有自己的路径、摘要、列、主键、角色及所属研究。研究登记和分类的改变保留在相应版本中。

## 先查一个例子

在仓库根目录或 [TIBO-TEL16-research.zip](https://github.com/xiaoyuzhao201-ops/TIBO/releases/tag/p20261227.1) 解压后的同名目录中运行。资料包带有复核本版所需的声明、原表、程序和许可。其他项目文档及更早的复算任务可在[同版仓库](https://github.com/xiaoyuzhao201-ops/TIBO/tree/p20261227.1)查阅。用 [requirements.txt](../../requirements.txt) 建立 Python 环境。以下查询使用公开仓库中的固定输入，无须另备原研究整包。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m tibo.ledger
.venv/bin/python -m tibo.ledger i10-n01423 --members --sources
.venv/bin/python -m tibo.ledger i10-n40515
.venv/bin/python -m tibo.ledger g33-e951c44c1b2590d269b8 --gene 5271
.venv/bin/python -m tibo.ledger g34.inputs.matched --row g33-e951c44c1b2590d269b8 5271
```

`i10-n01423` 在 G33 跨版本比较中得到支持。这个判读仍须与 [G11 留出核查](../g11/README.md)及[材料依赖](../g33/README.md)一起阅读。`i10-n40515` 在全材料分类中找不到满足条件的补入方案。最后两条命令从解释和底表两个入口检查同一组材料在位点 5271 的直接改向。`firstWitness` 是全题的首个见证，独立标出位点与记录。换查 4471 时可见 Z 缺区，计数为零，不能将 5271 的见证移到 4471。`--row` 依[主键表](bindings.tsv)的列序给值。选定分支的投影和同号位点可以相同，实际比较的叶集仍需逐题核对。

```sh
.venv/bin/python -m tibo.ledger --views
.venv/bin/python -m tibo.ledger kew4:k4-s04369
.venv/bin/python -m tibo.ledger tbm009489 --view g33.whole.working --members
.venv/bin/python -m tibo.ledger tbg0046027e0d5dd0d27ac6 --view g33.whole.working
.venv/bin/python -m tibo.ledger --history g27_working_linked --root 0 --cost 1:1
```

第二个例子从来源与取样号开始。第三个例子中 `tbm009489` 与 `tbm019281` 在修订登记中同属一个单位。第四个例子是一个旧组切开新单位的情形。在带锚点投影的全材料视图中，`anchorView` 标明当版锚点的实际状态，`historicalExtension` 表达 G28 的补入条件。即使旧条件下成员唯一，当版仍可能收起该分支。末例同时指定了分类、根状态与代价。不能把不同取样、编码或代价下的重建值拼成一次历史。

## 公开记录覆盖到哪里

| 问题 | 已记录内容 | 解读限制 |
|---|---|---|
| 重认一份材料 | 同一批 30,770 条记录，三套政策分别得到 22,729、22,006、22,005 个单位，共有 20,475 个锚点 | 每套分类都指明登记及末端空间。同名不给出同材料证明 |
| 跨树比较 | 82 个分类视图。18 个历史视图、36 个由 G26 分组集合重建的视图、28 个有显式父边的后续视图 | 同一基因树的多种收缩和投影共享证据 |
| 重认一个组 | 30,725 个成员集合，合计 1,250,309 次成员关系。3,471 项重认中，226 项切开单位，106 项与另一组交叉，3,123 项相容，16 项为精确对照 | 旧组与现分支相容仍可能需要插入一条新边。保持实际显示状态 |
| 检查竞争分支 | [G33](../g33/README.md) 的 11,764 条判断、1,064 条候选与对手关系、2,837 道有序问题，对应 22,696 个观测范围 | 11,516 条未受检，181 条证据不足，38 条支持，29 条反向。未受检不能计入支持 |
| 追溯直接转向 | [G34](../g34/README.md) 的 50 道同材料转向题，每题附原始合计和按位点等权的结果 | 在两套树上方向不同，不能单凭这一点区分取样背景、分析方法与其他可能因素 |
| 检查生态重建 | [G29](../g29/README.md) 的 4,212 项二态重建和 936 项多态生活型结果 | 二态逐项从代价前沿重取全部并列最优。多态核对条件与归档结果，须用 G29 原程序独立重估。零观测保留为未测 |

研究文档中有 54,353 个对象和 225,738 条有类型的引用。211 张表合计 3,374,687 个数据行。表中的计数行、树的末端和 TEL 对象使用不同计量单位。

## 核对文档和实物

```sh
.venv/bin/python -m tibo validate study/tel16/public.tel.gz --resources .
.venv/bin/python -m tibo.ledger --check
.venv/bin/python -m tibo.ledger --generate check-tel16
.venv/bin/python -m tibo --db evidence.sqlite ingest study/tel16/public.tel.json.gz --resources .
.venv/bin/python -m tibo --db evidence.sqlite export --release p20261227.1 --format lines > check.tel
```

1. 快速查询比对规范 JSON 的 SHA-256。调用外表时检查实际文件。`--check` 另读行式、比对摘要与全量资源，从冻结的[外表清单](bindings.tsv)重建全部声明。清单摘要单独固定在[读取程序](../../tibo/study_files.py)。每表的摘要和字节数指解压后的完整内容，行数不含表头。
2. `--generate` 使用新目录。两种编码与清单由 211 张表再生。它不读取现有的两个公开 TEL 压缩件。校验到所附研究表为止，原始树如何进入各表见各版复算说明。
3. 数据库[增加十个查询视图](../../migrations/005.sql)。所有连接同时限定资料版本。可在 SQLite 查询下列内容。

```sql
SELECT node, decision, keep_working, keep_strict
FROM branch_outcomes
WHERE release='p20261227.1' AND node='i10-n01423';

SELECT id, policy, tips, internal_groups
FROM classification_scopes
WHERE release='p20261227.1' AND study='plan.g33';

SELECT state, COUNT(*) AS n
FROM registration_checks
WHERE release='p20261227.1'
GROUP BY state;
```

## 与旧版的关系

公开文档可以独立校验。本地资料版 `r20261227.21` 同时包含上一份本地资料 `r20261226.20` 的所有旧集合。取出新研究声明后，旧集合按原顺序还原，核对父版摘要。取出新增部分又应精确得到公开文档。两份资料的内容和 ID 各自固定。详见[投影检查](../../tibo/study_release.py)、[历史迁移](../tel_baseline/README.md)、[反例](../tel_examples/README.md)和[登记核对](../tel_registry/README.md)。

[MIT](../../LICENSE) 适用于原创软件及其软件文档。研究记录保留[各来源的署名、许可和适用范围](../../NOTICE.md)。项目没有把来源树或取样声明改授 MIT。
