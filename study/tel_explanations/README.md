# 同一个空格，可能代表不同的结果

这是 [p20261229.3](../tel_windows/README.md) 的只读解释，不改变冻结表。所有判断均为程序核查，见[研究记录](../../docs/research/204-tel-explain.md)。网站可读[16 个例子](examples.json)和[逐值核查](audit.json)。

```sh
P=.venv/bin/python
"$P" -B -m tibo.study_explain panel 1.1 z24-loci
"$P" -B -m tibo.study_explain panel 2.1 z24-loci
"$P" -B -m tibo.study_explain joint strict 7 tbm015165 i10-n09963
"$P" -B -m tibo.study_explain joint strict 6 tbm021496 i10-n09963
"$P" -B -m tibo.study_explain quartet 2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601
"$P" -B -m tibo.study_explain site 2.1 i10-n02923 b2e10813dc4f2518755a0 tbm001601 8521 133
"$P" -B -m tibo.study_explain root free 1
"$P" -B -m tibo.study_explain rate li23 drop.li23-s32 --sources
"$P" -B -m tibo.study_explain rate li23 same_source
"$P" -IB study/tel_explanations/examples.py
"$P" -IB study/tel_explanations/audit.py
"$P" -B -m unittest tests.test_study_explain
```

1. panel 的 complete 计能组成完整四叶的节点与记录组合，both 计两树同过分半门槛的组合。分母为零时 both 无值。
2. joint 用层、G46 研究掩码、原参照单位号或 Kew 记录号查 G66。control 显式表示零撤。可另给新增唯一组的节点号。全硬条件无解时，membership 未定义，暂缓结果只在 deferred_membership。撤后无可测编号的例子在 vote_tbm014709。
3. quartet 以 G70 版号、处理、节点、块、记录为键。omission 复述 G67 原要求与可测单撤结果。native、loci、paired 依次表示原覆盖、共同编号、共同编号和相同四叶。K 为 Kew，Z 为 Z24。site 则只查原 Kew 四叶，用右侧编号和原位置定位。
4. root 查 G71 情景与根态，rate 查 G74 来源与变更。every_optimum 要求每棵树每个最优解都有两次进入。at_least_one 只要求每棵树至少一解如此。跨根时三种根设定都得满足。不可测时两者均无值。反事实只在假设内判读。

前端按 examples 的键取例，按 facts 子键读取 code、value、zh、en。不得用真假值或显示字符串回推状态。basis 每项给出 role、keys、rows、file、sha256 和 evidence。按 keys 的顺序取 rows 任一行字段，可传给 `tibo.ledger --release p20261229.3 ROLE --row ...`。示例中的 evidence 指向 direct_sources，完整依赖链可加 --sources。错误输出为 stderr 上双语 JSON，退出码 2。Python 入口为 `Explanations().explain(*argv, sources=True)`。一个实例缓存已验表，修改输入后请重新建立实例。该入口固定 p3，G73、G77 应按新版资料另查。
