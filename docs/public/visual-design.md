# TIBO 网页视觉与交互

2026-12-27 · 本地设计与验证记录。此次调整只涉及静态浏览器。默认仍为 G25 工作树。研究索引的资料范围独立于默认树版。本轮没有产生新科学结论，未修改资料表、取样归属或系统发育推断。

## 设计与证据

暮海青 `#366978` 用于页眉底色、主操作、节点及选中状态。晨雾白 `#EDF2F3` 用于阅读背景。拉丁学名使用斜体，中文标题优先用宋体，操作和数值使用系统无衬线字体。窄屏把取样面板排到树下，并保留返回树图的操作。中英文使用相同地址结构，旧网址仍能直接进入材料、比较和证据。

普通树上实心和空心节点的含义由所选视图决定。分歧用菱形，年代切面用圆点。另加外圈标明当前选择，保留节点形状。悬停只预览路径。选取、键盘移动、折叠和定位都沿真实的父子关系更新。动效独立于证据和生物事件顺序。统计条整条淡入，不逐段放大。系统开启“减少动态效果”后关闭 CSS 动画、平滑滚动和脚本过渡。

[环形总览](../../site/js/radial.js)使用每一视图已经保留的节点。每个末端分配相同的角宽。分支角度是其首末后代的中点，半径随相对根的分支层数线性增加。不同视图各自缩放，半径不代表年代、变化量或分支支持度。外圈金弧表示所选后代占据的角度，图内金线指示选中位置。小树用虚线引到名称，空间不足时缩写或截断，选择后可查原名。左右键按末端顺序移动，上下键选父节点或第一个子节点。可切换当前子树和全树，再回到主图定位。

- 总览只提供拓扑导航。分支争议、事件、证据和原指标以主图及详情为准。年代树、带次要继承边的网络和含文献示意的研究树保留原来的专用显示。没有用传统分类名补画分支。
- 仅局部小树插值移动分叉。超过 90 个显示节点、超出当前视口或需要保留年代与网络语义的树直接重排。长树滚动只绘制视口附近的元素。环形总览用独立画布缓存静态分支，悬停时重画高亮。
- 整棵大树的末端可能在屏幕上重叠。查找具体材料请用名称、编号或键盘定位。环形图不代替精确检索。字体和滚动条依操作系统而异。

## 沿分支逐层探索

在系统树中点分叉，或点三角形及其旁边的名称。桌面端在右侧「分支」页签的「直接子支」中继续选，手机和展开画布时在树图上方继续选。点上箭头返回上一级并标出刚才的子支。手机沿列表走到末端时仍停留在树图，点「详情」才移到资料区。直接点树中的末端名仍可查看取样。方向键左右分别走到上一级或第一个直接子支，回车仍可展开或折叠。

[直接子支](../../site/js/branches.js)按所选树的 children 原序展示，每组三项。子支较多时可在原位输入子支名、编号或其中的取样名。只要下一层仍有匹配就沿用筛选词，清空输入框可看同级其他子支。只显示主树中实际保留的相邻节点，网络按主继承骨架导航。分组翻页、筛选和提示名称均不补建节点。列表里的数字为该支所含末端数，叶片标记单个末端。

沿分支移动只调整树图内部视口。比较项、显示比例、年代模型与时间切面不重置。上溯超出当前子树时才把根扩至上一级，导出仍以顶部路径显示的根为准。链接记录所选节点和根，局部筛选词、页码和缩放是本次浏览的临时状态。

## 研究入口

`#research` 和 `#research?lang=en` 由 [路由](../../site/js/lib.js)和[主导航](../../site/js/app.js)加载[研究索引](../../site/js/study-index.js)。索引链接到 G23–G31 的研究目录和方案。未把新研究结论混入 G25 查询表。后续整合研究视图时可把动态导入指向研究模块，沿用 `render(lib, p, signal)` 接口。异步操作需检查 `signal.aborted`。维护时同步更新索引入口的浏览器断言。

## 视觉素材

[页眉花枝](../../site/assets/magnolia.webp)由内置 Image Gen 生成，WebP 转码质量 88，2172 × 724 像素。文件 SHA-256 为 `f8db7fa8424985dfc4ee70bb24bef0423ce635528d45d9cfefee278d3b51e233`。此图仅作装饰，没有作为任何物种、取样、性状或祖先状态的证据。大叶藻继续使用 [Lindman 第 491 图版](../../site/assets/lindman-491.jpg)，资料来源见[说明](../../NOTICE.md)。站标沿用原图形并换色。无新增外部字体、统计脚本或网络依赖。

<details>
<summary>页眉生成提示词</summary>

A single ultra-wide panoramic original botanical engraving, aspect ratio 3.5 to 1 or the widest possible landscape. A LUMINOUS NEGATIVE ENGRAVING in white ink on a perfectly solid pitch BLACK (#000000) ground, suitable to overprint as a single ink layer. No words or characters. A sophisticated natural history museum frieze of flowering plants in a continuous lyrical composition. Centerpiece is an exquisite large open magnolia bloom in three-quarter view, elegant curled petals facing slightly up to the left with an elaborate whorl of detailed stamens, centered horizontally at x=48%, y=50%, bloom is 58% of image height. A scaly woody branch supports it, sweeping from the lower right diagonally, wrapped in several graceful lanceolate magnolia leaves with astonishingly fine branching veins and rolled edges, a smaller pointed furry magnolia bud at upper right. Secondary little sprays of much smaller delicate botanical wildflowers and slender curved grassy leaves receding at far left and right in softer, fainter grey line. Some gentle leaves may bleed off the top and bottom, continuing beyond the frame. Both far left and right edges taper to black. Leave breathing room between forms. Dramatic variations of scale. Faithfully capture the very fine, painstaking flowing hand-cut parallel hatching, stippled shading and elegant, accurate contours of an outstanding 19th-century copperplate botanical illustration. White hairline intaglio strokes and sparse parallel hatching on BLACK. Dense fine shading with absolutely no solid white silhouettes or opaque white petals. Black still dominates. Sophisticated, poetic and highly detailed. No color, no greyscale photo, no paper, no border, no frame, no lines enclosing the artwork, no labels, no numbers, no lettering, no watermarks, no page mockup.

</details>

## 恢复与验证

在仓库根目录运行静态服务器。

```sh
python3 -m http.server 8630 --bind 127.0.0.1 --directory site
```

浏览器打开 [TIBO 本地首页](http://127.0.0.1:8630/)。环境与依赖见[网站说明](portal.md)。下列测试从仓库根目录的另一终端执行。浏览器测试使用本机已安装的 Playwright 和 Chromium，可通过 NODE_PATH 和 PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH 指定路径。

```sh
python3 -IB tools/check_portal.py
python3 -IB tools/check_papers.py --models
node tests/portal_models.mjs
node tests/portal_exterior.mjs
node tests/portal_radial.mjs
node tests/portal_browser.cjs http://127.0.0.1:8630/
node tests/portal_visual.cjs http://127.0.0.1:8630/
node tests/portal_branches.cjs http://127.0.0.1:8630/
```

### 本次结果

以上八项均通过。32 个视图的模型与事件页检查覆盖 565,476 次节点出现。23 个适用视图的环形坐标检查覆盖 546,207 次节点出现，其中 384,657 次为末端。这些是各视图重复计入的绘图数量，不是独立材料数。网页原有回归在 1366 和 390 像素宽度通过，新增视觉测试在 1440、1024、820、390 和 320 像素宽度通过，包含两组减少动效测试。检查包括争议菱形、切面标记、图示虚线、网络、菜单边界、环形图空白点击和键盘定位。

本地完整研究环境还执行了 `.venv/bin/python -m tibo verify` 和 `.venv/bin/python -m tibo supplement --verify`，分别返回 OK 和 verified。没有覆盖或重建冻结材料。本轮以本机内置浏览器和 Chromium 验证，未做实体手机、跨平台屏幕阅读器或线上部署测试。下一步可用真实设备核对触控密度，在新增研究模块后复跑以上检验。


### 分支连续浏览验收

[新增回归](../../tests/portal_branches.cjs)在 1366×768、820×1024、390×844、320×640 四种浏览器视口通过。以 G25 严格复核树的 1,199 个直接子支为起点，输入一次 Zostera marina，沿八条相邻边走至 tbm014968 再原路返回。测试点击前确认目标未被遮挡，直接按屏幕坐标点击或触摸，逐步检查页面纵坐标、画布顶边及选中节点。回退时验证筛选词、分页及上一条选择。另测 G25 工作树、长英文名、120% 缩放、比较、键盘焦点、链接重载、手机查看详情与返回、英文年代树全屏和切面。未进行实体手机测试。
