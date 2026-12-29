# p20261229.3 · 同运行复测和代价区间

TEL 0.16.0 · 北京时间 2026-12-29 · [规范 JSON](public.tel.json.gz) · [行式 TEL](public.tel.gz) · [摘要](manifest.json) · [新增附件与行键](bindings.tsv) · [核查说明](../../docs/research/202-tel-windows.md)

本地研究快照在 [p20261229.2](../tel_crosschecks/README.md) 上追加 G70、G71、G74。编号之间留有间隔。未登记的研究不由本版认证。

## 查一项判读

从仓库根目录执行。参数顺序按绑定表的 keys 列。传入 --sources 可显示研究来源。G70 的数据包含 G67 的材料定位表。

```sh
P=.venv/bin/python
R=p20261229.3
"$P" -B -m tibo.ledger --release "$R" g70.counts.coverage --row 2.1 i10-n00496 b49855e3ed099d2c17476 tbm002004 9137
"$P" -B -m tibo.ledger --release "$R" g70.results.summary --row 2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601
"$P" -B -m tibo.ledger --release "$R" g71.results.summary --row free 1
"$P" -B -m tibo.ledger --release "$R" g74.results.summary --row li23 drop.li23-s32 --sources
"$P" -B -m tibo.ledger --release "$R" g74.results.summary --row li23 same_source
```

G70 第一行的 LC 表示缺两侧，第二行 Z_only 表示只有 Z24 达到分半一致门槛。G71 和 G74 中 `-` 表示空集，`[3,3]` 是仅在代价比恰为 3 时成立。恰有两次进入的每树每解条件看 all_roots_only_2，每树至少一解看 all_roots_allows_2。先读 status。删去 li23-s32 对应后的可测情景与 same_source 不可测情景有相同的区间摘要，不能合并判读。

## 两种离线核查

按 [requirements.txt](../../requirements.txt) 安装依赖。先在含完整研究结果的检出中列出需要的数据文件，按相对路径保留。下列命令只读本地记录，无需原始树包或作者性状表。

```sh
"$P" -B -m tibo.study_distribution "$R" --delta
"$P" -B -m tibo.study_distribution "$R" --replay
"$P" -B -m tibo.study_distribution "$R"
"$P" -B -m tibo.ledger --release "$R" --check
"$P" -B -m unittest tests.test_study_conditions tests.test_study_crosschecks tests.test_study_windows
```

- --delta 列出 32 个数据文件，共 29,664,087 字节。--replay 信任代码所固定的父版规范 JSON 摘要，检查新增文件、复用的直接输入、声明、编码与统计。配套代码为 tibo 目录内的 Python 模块与 tools/g23_replay.py。
- 省略 --delta 列出全链 687 个文件，共 275,853,481 字节。--check 不需要父版双编码，逐版从登记表重建声明并解码本版 TEL Lines。另需 study/g40/constraints 下的 audit.py、history.py、solver.py、storage.py 和 study/g41/constraints/audit.py。
- 若要另存完整重建结果，请执行 `"$P" -B -m tibo.ledger --release "$R" --generate new-windows`，目标不得已有同名编码或摘要。另行复制数据和原始署名，详见[输入与限制](../../docs/research/202-tel-windows.md)。

数据清单为运算输入，不能代替署名与来源说明。正式分发与许可决定由项目所有者确认。
