# 参与 TIBO

欢迎通过 [Issues](https://github.com/xiaoyuzhao201-ops/TIBO/issues) 提出可核查的更正，或提交包含测试的代码变更。

- 研究报告请注明树版、分支或事件编号、实际取样、资料版本和定位。直接贴可分享的主页链接即可缩小范围。请勿上传受限资料或含个人信息的原始表。
- 分类提案请给出遗传证据、竞争关系、比较范围及不可判定情况。已发表的树可以被质疑。先固定检验条件，保留相反结果，再解释名称。补充中名或异名时请注明出处，并核对改动前后拓扑一致。
- 事件更正需区分来源主张、直接观测、推断位置、模型和未验证部分。图例与正文相冲突时请保留两处定位。
- 已冻结的资料用新版本订正，说明差异。原始大包留在上游，记录版本、摘要、许可和提取步骤。代码按 [MIT](LICENSE) 授权。其他资料须具备相应的使用和传播条件，见 [NOTICE](NOTICE.md)。

## 本地核查

标准库可从公开提交核对分支、登记关系和网页投影。

```sh
python3 -B -m tibo.exterior --verify
python3 -IB tools/g25_report.py
python3 -IB study/kew-sources/audit.py
python3 -IB study/contrary/contrary.py
python3 -B -m tibo.benchmark --verify
python3 -IB tools/g24_table.py
python3 -B -m tibo.challenge --verify
python3 -IB tools/g11_compare.py
python3 -IB tools/check_portal.py
python3 -IB tools/check_papers.py
```

[首页说明](README.md)列出安装与 TEL 测试，[网站说明](docs/public/portal.md)列出离线使用和浏览器测试。[逐位点核对](study/audits/README.md)另需对应版本的数据。报告验证时请写明实际运行的命令和未覆盖部分。新合成数据放在 `tests/fixtures/` 并声明为合成。
