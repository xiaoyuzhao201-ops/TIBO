# TIBO 数据浏览器

[在线访问](https://xiaoyuzhao201-ops.github.io/TIBO/) · [源代码](../../site/) · [数据](../../site/data/) · [来源与权利](../../NOTICE.md)

`site/` 是自足的静态网站，直接读取同源数据。浏览器需支持 ES 模块、原生 SVG、HTML dialog、Fetch 和 gzip DecompressionStream。站点不会把检索词传给分析服务。外部来源、登记号和 GitHub 链接由访问者主动打开。

```sh
python3 -m http.server 8000 --bind 127.0.0.1 --directory site
```

访问 [本机预览](http://127.0.0.1:8000/)。请通过 HTTP 提供文件，浏览器通常限制从本地文件 URL 发起的请求。

## 使用与链接

- [被子植物工作树](https://xiaoyuzhao201-ops.github.io/TIBO/#tree)以大叶藻附近的 14 个末端为入口。点击路径向上查看，选分叉点检查分母和位点证据。点击三角形展开，滚动或拖动浏览。聚焦画布后可用方向键选择，回车键切换，Ctrl 或 ⌘ 加滚轮缩放。
- 用 `⌘/Ctrl K` 检索原标签、中文名、接受名、异名、IPNI 号、登记号、科目标签或记录 ID。对照名称只用于导航。按标签定位到全部匹配末端的最近共同祖先时，注意其他末端数。
- [不同取样的比较](https://xiaoyuzhao201-ops.github.io/TIBO/#tree?view=working&id=tbm014968&root=tbc969295fc8d3a1400f181&compare=tbm014968,tbm014969&dialog=1)列出最近共同祖先及路径，按完整后代集合检查跨树投影。文献示范树使用来源分类单元 ID。部分范围和多出成员不会替代所选分支。
- [G25 争议分支](https://xiaoyuzhao201-ops.github.io/TIBO/#review)在 469 个候选之间切换。逐项对照原 D 和两个近邻条件、同位点对照以及 [失去近邻的案例](https://xiaoyuzhao201-ops.github.io/TIBO/#review?id=i10-n06073)。在四区列表中导出所选范围的全部 Kew 样本编号。若 G25 已收缩，可回到 G10 候选查看旧范围。G24、G25 的分歧计入 Kew 及其他研究，G23 只计其他研究。
- [G23 发表分歧案例](https://xiaoyuzhao201-ops.github.io/TIBO/#cases?id=i10-n01605)逐对展示 XZ、XY、YZ 及未解票数比例。进入[位点不一致案例](https://xiaoyuzhao201-ops.github.io/TIBO/#cases?id=i10-n16096)可查看反向证据。通过筛选和两面板同向的含义不同。
- [海草事件](https://xiaoyuzhao201-ops.github.io/TIBO/#events?id=e02)、[家系内的单点变化](https://xiaoyuzhao201-ops.github.io/TIBO/#events?id=ath.change)和[未定坐标](https://xiaoyuzhao201-ops.github.io/TIBO/#events?id=willow.change)按 TEL 的状态与范围呈现。可查看原图、上下游关系、反例和定位记录。相关性不自动生成因果链。
- [年代切面](https://xiaoyuzhao201-ops.github.io/TIBO/#tree?view=ch18&ma=70)使用来源树和指定模型，切面按点年龄计算。末端是取样范围的后代标签，不能读成各个地质时期已经出现同名现生物种。H1 的[网络投影](https://xiaoyuzhao201-ops.github.io/TIBO/#tree?view=h1&id=h1.pair&tab=facts)另绘一条次要继承边。最近共同祖先和导出的 Newick 采用主继承骨架。
- 在任一视图点击语言切换按钮可分享带 `lang=en` 的英文地址。复制按钮保留当前焦点、树版、所选记录和比较范围。网页默认展示中文。

## 数据约定

文件由 [导出程序](../../tools/export_site.py)生成。[SHA256SUMS](../../site/data/SHA256SUMS)以解压后的 UTF-8 字节计。末端位置使用原取样范围，缺值为 null、空字段或单独的状态标签。树表的父标是从 0 起的行号，根为 −1。显示时向最近保留祖先收缩，不改变后代顺序，也不以名称添枝。

| 文件 | 可查内容 |
|---|---|
| catalog | 30,770 条来源记录，依次为登记号、研究内标识、单位、研究、原名、参考科目、名称状态、唯一接受名 ID、问题标记、可提取的公开登记号、参考标签分歧。另含科目名索引和 TEL 物种名 |
| names | WCVP 接受名 ID 下的种级用名。依次为名称 ID、学名、命名人、IPNI。第一个为接受名 |
| vernacular.tsv、wikidata.tsv | 手工定位的植物志中名和同名检索提示。Wikidata 限 P225 严格匹配及 P105 为 species 的条目，附实体号与语言标签。排除本次检索有多个给名实体的情况 |
| atlas25 | G24 与 G25 四个保留掩码。按 G10 非根内部节点顺序逐位取值，另附 469 行分歧与各入口条件 |
| review | 3,580 个来源情境、问题编号、面板和控制。scores 中的同值向量可复用存储位置，观测仍由各自的范围与面板标识。引用来自 G25 的节点、对手和登记范围三者合取 |
| regions | 按实际配对范围与 Kew 叶序列出的集合。问题行第 3 项是 D 的集合下标，负数按位取反表示从 X、Z、Y 外再排除该集合 |
| g23 | G10 树、显示层掩码、原位点检验、322 个分歧候选。每行前三项为父标、记录或组 ID、Kew 叶序，内部组另含各筛选位、原门槛、分母、q₁、gCF、撤一最低、合并比例、必选次数、通过起点、外部检验值。字段对照由 views、gates、tests、votes 给出 |
| evidence | 按 G10 分支号列出的主比较。x、z、y 指向 Kew 叶序，d 为余下登记材料数量。reused 标注与先前原四侧检验取样和计数完全相同的比较。其余比较也可能复用材料。细化处理及完整集合仍在 G23 研究输入内 |
| g11 | 另一套重拟合记录、位点门槛及早期方案标识，另含 322 行比较记录 |
| joint | G21 四项研究的联合拟合、跨版稳定和锚点复核。使用单位 tbu 与组 tbg |
| kew4、nuclear、chen、onekp | 各研究的原始核树取样切片，附原研究的支持指标 |
| dates | Zuntini 等按两套校准得到的年代树，9,511 个末端。未把原核树中缺少对应年代的另一份材料补入 |
| papers | TEL 文献示例、原图投影、事件、来源、证据定位、观测、状态及差分。限网页展示所需字段，conflicts 为暂未纳入事件清单的图文冲突。完整文档仍由 TEL 研究库维护 |

网页仅包括已核准的查询子集。不能从该子集反推未收录材料、全文、原测序文件或未测量的演化事件。数据来源、作者和授权见 [NOTICE](../../NOTICE.md)。名称资料在分支选择之后加入。

## 复查和更新

新克隆可直接核对全部公开树、匹配表与网站模型。事件模型核对需要 Node 22 或更新版本。浏览器测试采用已安装的 Playwright 和 Chromium。也可将 `PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH` 指向已安装的浏览器。仅需要在已运行的本地站点或获准的发布站点上运行。

```sh
python3 -IB tools/export_site.py --public --output /tmp/tibo-public-tables
python3 -IB tools/check_portal.py
python3 -IB tools/check_papers.py --models
node tests/portal_models.mjs
node tests/portal_exterior.mjs
node tests/portal_browser.cjs http://127.0.0.1:8000/
```

完整数据环境可使用 `python3 -IB tools/export_site.py` 从原表更新。该过程不会访问网络。已有检索名快照。需要更新 Wikidata 提示时在独立目录运行 [名称提取](../../tools/site_labels.py)，核查差异后更新 TSV 并重新导出。网上数据随时可能变化，旧研究版仍保留在 Git 历史中。

发布使用 GitHub Pages 的 `gh-pages` 分支根目录。仅从已审查的 `site/` 子树发布，不把全部研究资料或本地工作目录映射成网站。维护者可在默认分支确认切片和测试后执行以下命令，无需强推。

```sh
git push origin main
site_commit=$(git subtree split --prefix=site main)
git push origin "${site_commit}:refs/heads/gh-pages"
```

完成后重查公开地址、分支状态和下载表摘要。
