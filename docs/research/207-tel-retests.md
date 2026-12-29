# 207　p20261229.4 的两类复测

2026-12-29 北京时间 · [版本入口与查询](../../study/tel_retests/README.md) · [清单](../../study/tel_retests/manifest.json) · [表和行键](../../study/tel_retests/bindings.tsv) · [上版](202-tel-windows.md)

## 新增内容和核对范围

这是读过 [G73](../../study/g73/README.md) 和 [G77](../../study/g77/README.md) 之后做的归档核对。保留两项研究原编号，各绑定 7 表。共加 31,468 行。版本合计 62 项计划、679 份附件、13,317,361 行、60,774 个对象和 233,583 处引用。124 个分类对象和 11,764 条分支判读不变。父版 p3 的负结果解释仍用[旧入口](204-tel-explain.md)。

[交叉检查](../../tibo/study_retests_checks.py)处理以下问题。

- **G73 的 O 能测，I 仍可能不能测。** G70 纳入题需要目标左右两臂。排除题可合并目标两臂，另取姊妹侧和父组外侧。旧版 1.1 有 8 个组合可判 O 而不能判 I。此时把双向结果填 0 会被拒绝。2.1 的 48 个组合分别用两题各自共同号、再用两题共同的号。两个范围内都是 Kew 无双向、Z24 有 8 例双向。两次使用同一批材料，不能把两栏相加。O 各自范围共 50,298,092 次四叶观测，含面板复用。
- 由 G73 逐号 O 联合 16 格和 G70 的 I 同叶对重建各题分母、联合数与 400 行来源判读。保留 U。各方向在全体与两半任撤一个号，撤去最高份额即得最差均值。逐值核对 3,600 个精确下界。未测格保留空值。
- **G77 分布相同也可只部分共有。** 按层、目标、来源掩码和撤参照标记核对 G66 的 12 条见证。工作层掩码 7 的 19 对冲突和 22 个暂缓端点保留。核对挂点笛卡尔积、1,285 格主谱所导出的 36 组比较。d2 和 d3 从并集反推交集，带名树可能因不同布局产生同一棵树而比共有布局所生的树更多。另由[测试](../../tests/test_study_retests.py)逐类核回 G42、G62 的原条件。
- local 为 G77 看过结果后的挂点分析，沿用同一方案。逐条比 G40 的 4 条来源判读，从 762 行局部谱对照 48 行摘要的类集合变化与分数范围。另路验证涵盖 16 个根 0 二叉可达集合，未独立重算每个局部权重。遮成未知与固定非海生不能混用。

## 复验记录

代码和命令见[版本入口](../../study/tel_retests/README.md)。增量和全链分开建目录，仅取相应数据清单与程序。增量使用 tibo 下的 Python 程序和 tools/g23_replay.py。全链另取 study/g40/constraints 下的 audit.py、history.py、solver.py、storage.py 和 study/g41/constraints/audit.py。两者沿用项目虚拟环境。增量返回规范摘要，完整 --check 的 result 与 manifest.json 全等。用新版本登记表逐版执行 p1、p2、p3 的 --replay，均回到各自原摘要。无需把整个外部原件目录交给 TEL。

另按当时 `git ls-files -co --exclude-standard -z` 建立独立候选副本，含 2,969 个文件。含未跟踪的待选文件，未代表一次提交或公开授权。下列命令在该副本验证。P 指向原有虚拟环境的 Python 绝对路径。研究程序禁用站点包，TEL 需要环境依赖。未做新安装。

```sh
"$P" -ESB -m unittest tests.test_inner_references tests.test_joint_withdrawal tests.test_legacy_distance tests.test_legacy_inner tests.test_legacy_outer tests.test_marine_identities tests.test_marine_joint tests.test_marine_projection tests.test_marine_rates tests.test_marine_removals tests.test_residual
"$P" -EB -m unittest tests.test_study_conditions tests.test_study_crosschecks tests.test_study_windows tests.test_study_explain tests.test_study_retests
for m in residual inner_references legacy_inner legacy_contrast legacy_outer legacy_distance joint_witness joint_withdrawal
do
  "$P" -ESB -m "tibo.$m" || exit 1
done
for n in 64 67 70 73 76
do
  "$P" -ISB "study/g$n/independent/check.py" || exit 1
done
"$P" -ESB -m study.g66.independent.check
"$P" -ISB study/g65/audit.py
"$P" -ISB study/g68/audit.py
"$P" -ESB -c 'from tibo.marine_joint import project, panels; print(len(panels(project())[0]))'
```

研究定向测试 26 项通过，G65、G68、G77 各一项因缺原件缓存跳过。TEL 定向测试 24 项通过。另将[示例](../../study/tel_explanations/examples.json)的 16 组 argv 逐次交给 `tibo.study_explain` 加 --sources，均返回非空来源链，argv、facts、basis 与示例一致。研究旁路核回 G66 全部 327,616 种设置、G70 的 2,592 个界、G73 的 3,600 个界和 G76 的 25,632 个界。最后一条命令只验 G77 的 12 条投影数量。

**原件边界**　从已存计数重验不包含原树提取。G64、G67、G70、G73、G76 的原件步骤见各研究说明。G65、G68 可核公开切片和判读，完整性状重算仍需另备资料。G71、G74 和 G77 的完整历史重算及相应独立脚本需要另备 Chen 补表。保留 [NOTICE](../../NOTICE.md)、[G65 的图表出处](../../study/g65/README.md)、[G40](../../study/g40/README.md)、[G62](../../study/g62/README.md) 和各研究署名限制。新附件未加入原树或工作簿。软件许可以外的上游材料仍需按来源核定。
