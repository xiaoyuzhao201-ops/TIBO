import {t,tx,h,s,repo,paper,commons,textLink,treeLink,eventLink,caseLink,$,fold,reviewLink,link} from "./lib.js";
import {viewName} from "./models.js";

const raw=repo.replace("github.com","raw.githubusercontent.com")+"/main/study/g23/results/";
const release=repo+"/releases/tag/g20261227.";
function section(i,title,inner) {
  return `<section class="chapter"><div class="chapter-name"><span>${i}</span><h2>${title}</h2></div><div class="chapter-content">${inner}</div></section>`;
}
export function render(lib,p,signal) {
  const citations=lib.papers.sources.filter(r=>r.url.startsWith("https://"));
  const data=[
    ["Kew · Plant and Fungal Trees of Life 4.0","https://sftp.kew.org/pub/paftol/releases/4.0/kew_tree_of_life_release_notes_4.0.txt","CC BY 4.0"],
    ["Baker et al. 2022 · Systematic Biology 71, 301–319","https://doi.org/10.1093/sysbio/syab035","Kew 4.0"],
    ["Zuntini, Carruthers et al. 2024 · Zenodo","https://doi.org/10.5281/zenodo.10778207","CC BY 4.0"],
    ["Chen et al. 2022 · Figshare v9","https://doi.org/10.6084/m9.figshare.16967767.v9","CC BY 4.0"],
    ["One Thousand Plant Transcriptomes Initiative 2019 · CyVerse","https://doi.org/10.25739/8m7t-4e85","PDDL 1.0"],
    ["Govaerts R. (ed.), Royal Botanic Gardens, Kew · WCVP v16 · 2026-06-04","https://doi.org/10.34885/egs6-cp24","CC BY 3.0"],
    ["OneKP · Supplementary Fig. 8","https://doi.org/10.1038/s41586-019-1693-2","CC BY 4.0"],
    ["Li et al. 2023 · Fig. 2","https://doi.org/10.1186/s12870-023-04125-x","CC BY 4.0"],
    ["Ma et al. 2024 · Fig. 2 · Accepted manuscript","https://doi.org/10.1038/s41477-023-01608-5","CC BY 4.0"],
    ["刘冰等 2015 · 科属概览附图","https://www.biodiversity-science.net/fileup/PDF/w2015-052-3.pdf",t("参考标签","Reference labels")],
    ["Wikidata · P225","https://www.wikidata.org/wiki/Wikidata:Licensing","CC0"],
    ["C. A. M. Lindman · Bilder ur Nordens Flora · Pl. 491 · Kilom691",commons,"Public domain"]
  ];
  const supplements=[
    ["g37work","11,734","414",t("默认工作树。在 G33 后续复核中，再收起一组受早期反证影响的候选。","The initial working tree. Earlier releases challenge one further clade after G33.")],
    ["g37strict","2,753","38",t("早期版本没有再改变严格层。","Earlier-release challenges leave the strict tree unchanged.")],
    ["g37wholework","6,241","177",t("延用 G28 的联动块，只保留成员集唯一的组。","Unique member sets with the linked blocks from G28.")],
    ["g37wholestrict","1,081","10",t("G37 严格层对应的完整成员。","Full membership of G37 strict clades.")],
    ["g40wholework","6,415","193",t("19 对要求相冲突，暂缓 22 条后求解。仅供诊断。","Defers 22 demands in 19 conflicting pairs. Diagnostic only.")],
    ["g40wholestrict","1,468","15",t("整层求解，保留所有要求。","Jointly feasible with all demands retained.")],
    ["g33work","11,735","415",t("加入 Kew 3.0 的反向检验。","Includes Kew 3.0 challenges.")],
    ["g33strict","2,753","38",t("按同一批材料复核旧版分歧。","Tests earlier conflicts with matched samples.")],
    ["g33wholework","6,241","177",t("G33 工作层的唯一成员。","Unique members in the G33 working layer.")],
    ["g33wholestrict","1,081","10",t("G33 严格层的唯一成员。","Unique members in the G33 strict layer.")],
    ["g31nwork","11,764","270",t("在各研究自身可见的范围内检验。","Compare each study on its own coverage.")],
    ["g31nstrict","2,788","24",t("沿用各自可测范围，另加严格层条件。","Strict filter on study-specific coverage.")],
    ["g31nwholework","6,256","104",t("G31 N 工作层的唯一成员。","Unique members in the G31 N working layer.")],
    ["g31nwholestrict","1,090","5",t("G31 N 严格层的唯一成员。","Unique members in the G31 N strict layer.")],
    ["g27work","11,782","288",t("新增蜡梅属登记配对后，工作树未变。","The new Chimonanthus match leaves the working tree unchanged.")],
    ["g27strict","2,795","31",t("恢复可比较的一组。","One additional clade becomes comparable and passes.")],
    ["g28wholework","6,266","114",t("在 18 棵树上检查联动块的完整成员。","Check full membership with linked blocks across 18 trees.")],
    ["g28wholestrict","1,093","8",t("G27 严格层的唯一成员。","Unique members in the G27 strict layer.")]
  ];
  const views=[
    ["g25work","11,782","288",t("在 G24 工作树上，两棵树各选一组最近的外部取样。出现稳健反证即收缩。","From the G24 working tree, remove clades with robust contrary votes under either near exterior.")],
    ["g25strict","2,794","31",t("G24 严格层中，要求所有适用的近邻检验均支持候选。","The G24 strict layer with all applicable near tests supporting the candidate.")],
    ["g24work","11,805","311",t("另检验与 Kew 4.0 原树交叉的分组。","G23 working clades tested against the Kew 4.0 source topology.")],
    ["g24strict","2,800","37",t("每个 Kew 对手至少有一项可比投影，可比检验均支持候选。","All comparable tests support the candidate, with at least one projection per Kew rival.")],
    ["working","11,849","208",t("通过局部与删一检验，未遇到稳健反证。包括尚无外部材料的分支。","Passes local and deletion checks with no robust contrary vote. Some clades lack external coverage.")],
    ["replicated","2,846","44",t("另要求至少一项其他研究在指定处理下都支持原四侧。","At least one additional panel supports the original neighbourhood across its treatments.")],
    ["challenged","2,833","31",t("遇到发表树交叉时，每项直接比较的两边也必须稳健支持候选。","For published conflicts, both panels must support the candidate in every direct test.")]
  ];
  $("#main").innerHTML=`<section class="shell about">
    <div class="intro-row"><div class="head-left"><h1>${t("研究方法与资料","Methods and data")}</h1>
      <p class="scope">TIBO · Tree of Innovations and Biological Origins</p></div>
      ${textLink(repo,t("开源仓库","Source code"),"btn")}</div>
    ${section("01",t("这棵树的范围","What is classified"),`
      <p>${t("TIBO 研究被子植物取样之间的演化关系。每个末端是一份研究记录或按登记号对应的取样单位。按名录附上的学名、科名和目名只用于查询与建树后比较。",
        "TIBO studies evolutionary relationships between sampled flowering plants. Tips represent study records or units linked by registration. Names, families and orders are attached for lookup and retrospective comparison.")}</p>
      <p>${t("G23 至 G25 以 Kew 4.0 的 20,475 个被子植物末端和 353 棵核基因树为基础。另有 10 份外部材料。G10 在有限候选集中重新搜索。原有基因树仍可能受选样、同源判定和引导树影响。",
        "G23–25 start from 20,475 Kew 4.0 angiosperm tips and 353 nuclear gene trees, with 10 exterior records. G10 searches a finite candidate set. Sampling, homology calls and guide trees can still influence the inputs.")}</p>
      <p>${t("四项研究共有 30,770 条来源记录。G20 的扩展登记对应 22,006 个单位，G21 的联合拟合含 1,531 个无 Kew 记录的补充单位。相同学名可以对应多份独立记录。",
        "Four nuclear studies contribute 30,770 records. G20 resolves 22,006 units. The G21 joint fit includes 1,531 units without a Kew record. A name can label more than one record.")}</p>
      <a class="more" href="${treeLink("joint")}">${t("浏览全材料树","Explore all units")} ${s("arrow",15)}</a>`)}
    ${section("02",t("分支保留条件","Branch filters"),`
      <p>${t("分支号对应实际后代记录集合。折叠表示没有通过该视图的保留条件，既不补画分叉，也不假设各支同时出现。表中不计根和末端。",
        "Clade IDs refer to exact descendant sets. Contracted relationships remain unresolved. Counts exclude roots and tips.")}</p>
      <p>${t("G27 依据共同运行号修订了一对蜡梅属取样的对应关系。后续全登记树含 22,005 个单位。G37 默认显示锚点工作树。G40 另加整层成员条件，工作层需要暂缓冲突。点树名可直接对照。",
        "G27 revises one Chimonanthus match using a shared run. Later expanded trees contain 22,005 units. G37 working anchors open by default. G40 also enforces layer-wide membership, with conflicts deferred in its working layer. Select any tree below.")}</p>
      <table class="method-table"><thead><tr><th>${t("树","Tree")}</th><th>${t("分支","Clades")}</th><th>${t("有分歧","Conflicts")}</th><th>${t("保留条件","Filter")}</th></tr></thead>
        <tbody>${[...supplements,...views].map(([v,n,d,label])=>`<tr><td><a href="${treeLink(v)}">${viewName(v)}</a></td>
          <td>${n}</td><td>${d}</td><td>${label}</td></tr>`).join("")}</tbody></table>
      <p>${t("G23 分歧只计其他研究，G24、G25 加入 Kew 原树。G25 的 31 个严格分歧组中，5 个与 Kew 原树交叉、27 个与其他研究交叉，重合 1 个。移除的 6 组中有 4 组位于根部的同一条路径或其下方，严格树根下直接分支从 18 增至 1,199。这表示大量关系尚未分清。",
        "G23 excludes Kew from the conflict count. G24 and G25 include it. Five strict G25 clades cross Kew and 27 cross other studies, with one overlap. Four contractions near the root take the number of immediate children from 18 to 1,199. This records unresolved relationships.")}</p>
      <div class="paper-links"><a href="${reviewLink("i10-n28351","z24-10eaced933a7658d","literal_runs")}">${t("同位点反向案例","Reversal at fixed loci")} ${s("arrow",14)}</a>
      <a href="${reviewLink("i10-n06073")}">${t("近邻缺失","Missing exterior")} ${s("arrow",14)}</a>
      ${textLink(repo+"/tree/main/study/g25",t("G25 研究与数据","G25 study and data"))}
      ${textLink(repo+"/tree/main/study/kew-sources",t("原研究材料核对","Source comparison"))}</div>
      <p>${t("G23 对 322 个交叉分支逐一检验。在原四侧已有跨研究支持的 94 个候选中，31 个通过全部直接比较，13 个未分清，50 个遇到反证。后 50 个之中，仅 14 个有一场比较的双方都支持发表方向。",
        "Of 322 conflicting clades, 94 also had cross-study support in their original neighbourhoods. Of these, 31 passed every challenge, 13 were open and 50 met counterevidence. Only 14 of the 50 had a test where both panels supported the published split.")}</p>
      <p>${t("31 个分支中，20 个经交替分半仍稳健，24 个通过 G11 另行拟合至位点复核阶段，16 个同时通过。这些检验复用了位点。按共享的非 D 区材料连边，31 个分支只分布在 13 个连通分量内。",
        "Among the 31, 20 survived alternating locus splits, 24 passed through G11 locus review after separate refits and 16 passed both. These checks reuse loci. The 31 lie in 13 connected components defined by shared non-D samples.")}</p>
      <p>${t("这 31 组涉及的 231 场直接比较全部针对 Zuntini 等的核树。两种登记范围相互嵌套。16 组中有 15 组在 G11 也有外部面板全处理同向支持，另 1 组仅通过无一致反证筛选。",
        "All 231 comparisons for those 31 clades involve the Zuntini nuclear tree. The two sample scopes are nested. Of the 16, 15 also have a consistently supporting G11 panel. One passes only the no-consistent-opposition filter.")}</p>
      <div class="paper-links">
        <a href="${caseLink("i10-n01605")}">${t("支持案例","Supported case")} ${s("arrow",14)}</a>
        <a href="${caseLink("i10-n16096")}">${t("反证案例","Counterexample")} ${s("arrow",14)}</a>
        ${textLink(paper,t("比较报告","Comparison report"))}</div>`)}
    ${section("03",t("如何读数值","Reading support"),`
      <p>${t("候选树中的 q₁ 对四侧可测的位点取等权平均。合并比例则给每个取样四元组同样的权重。gCF 统计整条分割一致的位点比例。发表树上的支持指标沿用原方法，不能与这些值直接互换。",
        "On fitted branches, q₁ is averaged over loci with four observable sides. Pooled support weights individual quartets equally. gCF measures agreement with the whole split. Published support metrics retain their own definitions.")}</p>
      <p>${t("在候选与发表分组的交集中取 X，仅属候选的取 Z，仅属发表分组的取 Y，共同外部取 D。逐位点统计 XZ、XY、YZ 与未解的比例。至少两个位点可测，任删一个后同一方向仍严格过半才记稳健。缺测以横线标示，实测零值写作 0。",
        "X is shared, Z is candidate-only, Y published-only and D outside both. Each locus contributes proportions for XZ, XY, YZ and unresolved quartets. At least two loci and a strict majority after any single deletion are required. Missing values are dashes, observed zeros are explicit.")}</p>
      <p>${t("G23 的交叉范围为 Zuntini、Chen 和 OneKP 三项研究。另以 Kew 4.0 原树核对，31 组中 29 组已有完全相同的成员范围，包含通过分半和 G11 筛选的全部 16 组。",
        "G23 challenges concern Zuntini, Chen and OneKP. Checking the Kew 4.0 source tree separately recovers identical membership for 29 of 31 clades, including all 16 passing the split and G11 screens.")}</p>
      <p>${t("2,220 项比较中有 141 项与早先的原四侧检验取样和计数完全相同，其中 76 项按同单位、65 项按同运行号配对。其余比较也可能复用材料和位点。",
        "Of 2,220 comparisons, 141 reproduce the exact regions and counts of an earlier neighbourhood test, 76 by unit and 65 by run. Other tests may also share samples and loci.")}
        ${textLink(repo+"/tree/main/study/audits",t("复核结果","Recounts"))}</p>
      <p>${t("G11 测试重新拟合、留出位点和根敏感性。它使用早期登记，原方案仍按发表树交叉排除分支。网站单列其排除前的位点检验结果，以便跨版本核对。不能把 G11 的留出支持当成新采样的独立验证。",
        "G11 tests refitting, held-out loci and root sensitivity under an earlier registry. The original protocol vetoes published conflicts. A separate view stops after locus review for comparison. Held-out evidence does not supply independent samples.")}</p>
      <div class="paper-links">${textLink(repo+"/tree/main/study/g11",t("查看 G11","G11 results"))}
        ${textLink(repo+"/blob/main/docs/research/146-challenge-protocol.md",t("G23 研究方案","G23 protocol"))}</div>`)}
    ${section("04",t("时间与事件","Time and events"),`
      <p>${t("年代树保留原研究的校准方案。154 Ma 与 247 Ma 是不同根年龄设置，不能当成同一个区间的端点。Chen 的 18 末端树另列 95% 最高后验密度区间。时间切面只计当前子树在所选模型下跨越该时点的边。",
        "Dated views preserve study calibrations. The 154 Ma and 247 Ma settings are different root assumptions. The 18-tip Chen tree includes 95% highest posterior density intervals. Time slices count branches in the focused subtree at the selected model’s point ages.")}</p>
      <p>${t("研究附件使用 TEL 0.16。各资料版逐次登记，保留原表行键、父版和校验摘要。", "Research attachments use TEL 0.16. Each edition preserves row keys, its parent and content digests.")}
      <a href="${link("research",{study:"tel"})}">${t("查证据表与实际案例","Explore evidence tables and examples")}</a></p>
      <p>${t("事件示例沿用 TEL 0.15，分别将发生、文献叙述、观测、位置和模型分开。A 有明确的序列前后态和坐标。B 有遗传依据，解释仍不完整。C 缺少明确遗传解释。相同标签只提供查询入口。没有记录的环节保持空缺。",
        "TEL 0.15 separates occurrences, claims, observations, positions and model interpretations. A has mapped sequence states and coordinates. B has a partial genetic account. C lacks one. A matching label is a lookup aid. Missing links remain open.")}</p>
      <div class="paper-links"><a href="${treeLink("ch18")}">${t("试用时间切面","Explore time slices")}</a>
      <a href="${eventLink("e01")}">${t("海生起源","Marine origins")}</a>
      <a href="${eventLink("ath.change")}">${t("家系替换","Pedigree substitution")}</a>
      ${textLink(repo+"/tree/main/docs/tel",t("TEL 规范","TEL reference"))}</div>`)}
    ${section("05",t("下载与复算","Downloads"),`
      <p>${t("打开下列 Newick 文件可取得以稳定编号为标记的树。在系统树的显示菜单中还可导出当前子树和末端对照表。",
        "Newick trees use stable IDs. The display menu also exports the current subtree and a tip mapping.")}</p>
      <div class="paper-links">${views.map(([key])=>{
        const ed=key.startsWith("g2")?key.slice(0,3):"g23";
        const name=ed==="g23"?key:key.endsWith("work")?"working":"strict";
        return textLink(raw.replace("/g23/","/"+ed+"/")+name+".nwk",ed.toUpperCase()+" · "+name+".nwk");
      }).join("")}</div>
      <pre>git clone https://github.com/xiaoyuzhao201-ops/TIBO.git
cd TIBO
python3 -m tibo.exterior --verify
python3 -m tibo.benchmark --verify
python3 -m tibo.challenge --verify
python3 -IB tools/g11_compare.py
python3 -m http.server 8000 --directory site</pre>
      <div class="paper-links">${[25,24,23].map(i=>textLink(release+i,"G"+i+" · "+t("逐位点四叶计数","Locus counts"))).join("")}
      ${textLink(repo+"/tree/main/site/data",t("网页数据与摘要","Portal data and hashes"))}
      ${textLink(repo+"/issues",t("报告问题","Report an issue"))}</div>`)}
    ${section("06",t("来源与许可","Credits and reuse"),`
      <p>${t("原创代码按 MIT 开源，请保留版权与许可声明。外部数据库、文献和图版各有其许可。本站重新编号、筛选和计算了公开资料，来源作者未审定本项目的新分支。",
        "Original software is under MIT. Keep the copyright and license notice. Source data and illustrations retain their own terms. TIBO renumbered, filtered and recomputed records. New clades have not been endorsed by the source authors.")}</p>
      <div class="data-credits">${data.map(([label,url,lic])=>`<div>${textLink(url,label)} <small>${lic}</small></div>`).join("")}</div>
      <p class="method-note">${t("页眉的花枝是 AI 生成的装饰插画。大叶藻图版出自 Lindman 原著，不能据此鉴定取样。",
        "The floral header is AI-generated decoration. Lindman’s eelgrass plate illustrates the species and cannot identify a sample.")}</p>
      <p>${t("中文科目名参考刘冰等的附图等资料。种名优先用 TEL 和植物志记录，部分检索提示来自 Wikidata 的同名条目，未经逐条审校。WCVP 只显示有唯一接受名对应的种级名称。",
        "Chinese rank labels use Liu et al. and related sources. Species labels prioritize TEL and floras. Wikidata suggestions are not individually reviewed. WCVP links use unique accepted targets at species rank.")}</p>
      <div class="paper-links">${textLink(repo+"/blob/main/NOTICE.md",t("来源声明","Attribution"))}
      ${textLink(repo+"/blob/main/LICENSE","MIT")} <a href="data/vernacular.tsv">${t("植物志中名表","Flora labels")}</a>
      <a href="data/wikidata.tsv">${t("Wikidata 检索名","Wikidata hints")}</a></div>
      <details class="plain-details bibliography"><summary>${t("TEL 外部来源索引","External TEL sources")} · ${citations.length} ${s("down",15)}</summary>
      ${citations.map(r=>`<p><strong>${h(r.id)} · ${r.year}</strong><br>${textLink(r.url,r.title)}
        <br><small>${h(r.authors)} · ${h(r.license)}</small></p>`).join("")}</details>
      <p class="method-note">${t("事件示例来自 r20261226.20。各项补充研究单独编号。项目使用 AI 辅助整理和计算，结论仍待独立复审。",
        "Event examples use r20261226.20. Each subsequent study has its own identifier. AI-assisted extraction and analysis await independent review.")}</p>`)}
    </section>`;
}
