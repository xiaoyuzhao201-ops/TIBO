import {file,t,h,unique} from "./lib.js";
import {heading,bar,tabs,table,note,tree,choose,pick,material,fmt,metric,rec,sourceList,ref,href,label,rate,e} from "./journal.js";

import {exterior,clearExterior} from "./journal-exterior.js";

const z24=["z24-loci","z24-retained","z24-contracted","z24-raw"];
const zPanel=k=>z24.includes(k)?k:"z24-loci";
const selectors=["00496","08258","08415"];
const names=()=>[["61",t("冲突图","Conflict graph")],["64",t("剩余记录","Residual conflicts")],
  ["67",t("撤参照","References")],["70",t("旧版同叶","Matched leaves")],["73",t("排除与纳入","Exclusion and inclusion")],["76",t("外侧范围","Exterior layers")],["79",t("外侧权重","Exterior weights")],["82",t("同五叶","Five leaves")],["85",t("模拟暂缓","Deferrals")],["88",t("按记录暂缓","Record deferrals")],["91",t("联合成员","Joint choices")],["106",t("兰科换样","Orchid swaps")],["63","Eminium"]];
const status=v=>v?h(label(v)):t("未过线","No call");
const half=k=>k==="all"?t("全体","All"):k==="0"||k==="even"?t("偶半","Even"):t("奇半","Odd");
const windowName=k=>({native:t("各自实见","Each observed set"),paired:t("同号同叶","Same loci and leaves"),
  loci:t("仅限同号","Same loci"),scope_only:t("只补编号","Add loci only"),shares_only:t("只换份额","Replace shares only")})[k];
const flag=k=>k==="in"?t("纳入","Include"):t("排除","Exclude");
const focus=r=>r.node+"/"+r.record;
const selectFocus=(data,rows,mark)=>choose("target",t("节点与记录","Node and record"),
  rows.map(r=>[focus(r),r.node.slice(-5)+" · "+r.record+" · "+data.materials[r.record].scientific_name]),focus(mark));
const sampleLine=(lib,data,r)=>`<p>${tree("g37work",r.node)}　${material(lib,r.record)}　${e(data.materials[r.record].accession)}<br>
  <code class="j-number">${h(r.block)}</code></p>`;
export const clear=(key,p)=>["76","79"].includes(p.study)?clearExterior(key):key==="target"||key==="version"?["compare"]:key==="mask" ? ["edge",...(p.mask==="0"||p.window==="native"?["window"]:[])] :
  key==="panel"||key==="window"?["edge"]:[];

function pathText(s) {
  return s.split(",").map(pair=>tree("g37work",pair.split("/")[0])).join(" → ");
}
function graph(lib,data,p) {
  const panels=Object.keys(data.rules);
  const panel=pick(p.panel,panels,"g40");
  const all=data.cases.filter(r=>r.panel===panel);
  const mask=pick(p.mask,unique(all.map(r=>r.mask)),"0");
  const windows=all.filter(r=>r.mask===mask).map(r=>r.window);
  const window=pick(p.window,windows);
  const row=all.find(r=>r.mask===mask&&r.window===window);
  const {edges}=row;
  const edge=pick(p.edge,edges.map((r,i)=>String(i+1))), witness=edges[Number(edge)-1];
  const masks=unique(all.map(r=>r.mask)).map(m=>[m,+m?selectors.filter((s,i)=>(+m)&(1<<i)).join(" + "):t("原三处不变","Original conditions")]);
  const chart=panels.map(k=>{
    const find=w=>data.cases.find(r=>r.panel===k && r.window===w && (w==="native"||r.mask==="7"));
    return [href(ref(61,{panel:k}),label(k),"j-tree"),...["native","paired","balanced","base_A","omit"].map(w=>
      href(ref(61,{panel:k,window:w,mask:find(w).mask}),fmt(find(w).conflicts),"j-tree")),fmt(find("native").unique)];
  });
  return `${heading("G61",t("换一批观测，冲突会消失吗？","Can a change in coverage remove the conflicts?"))}
    <p>${t("原工作层有 19 对要求无法同时满足。把三处都限制在共同编号上，还剩 18 对。选中下表的数字，可以展开每一对冲突的传播路径。","The working layer starts with 19 incompatible pairs. Matching loci at all three targets leaves 18. Select a count below to trace the paths between demands.")}</p>
    ${table([t("处理","Treatment"),t("原条件","Original"),t("同号","Matched loci"),t("等权","Balanced"),t("基准 A","Baseline A"),t("撤回","Omitted"),t("暂缓后唯一组","Unique after deferral")],chart)}
    ${bar(choose("panel",t("处理","Treatment"),panels,panel),choose("mask",t("改变哪几处","Targets"),masks,mask),choose("window",t("观测条件","Window"),windows,window))}
    <div class="j-feature"><div class="j-kicker">${label(panel)}　/　${label(window)}</div>
    <h3>${+row.feasible?t("所有要求可同时成立","All demands are compatible"):t("这些要求没有共同解","No solution meets every demand")}</h3>
    <dl class="j-metrics">${metric(t("有效要求","Active demands"),fmt(row.demands))}${metric(t("冲突对","Conflicting pairs"),fmt(row.conflicts))}
      ${metric(t("至少需撤","Minimum removals"),fmt(row.min_removed))}${metric(t("暂缓两端时撤去","All endpoints deferred"),fmt(row.deferred))}</dl>
    ${witness?`${bar(choose("edge",t("追查一对","Trace one pair"),edges.map((r,i)=>[String(i+1),String(i+1)+"　"+r.node.slice(-5)+" "+flag(r.action)+" · "+r.other_node.slice(-5)+" "+flag(r.other_action)]),edge))}
     <p><b>${flag(witness.action)}</b>　${pathText(witness.first_path)}<br><code class="j-number">${h(witness.block)}</code></p>
     <p><b>${flag(witness.other_action)}</b>　${pathText(witness.second_path)}<br><code class="j-number">${h(witness.other_block)}</code></p>
     ${note(witness.kind==="exclusive"?t("两处都要求纳入，传播后落在互斥分支。","Both demand inclusion in mutually exclusive clades."):t("纳入要求沿树向上传播，在同一位置遇到排除要求。","An inclusion propagates up the tree and meets an exclusion at the same location."))}
     ${witness.shared?`<p>${t("同一份记录可触发两端","One record triggers both ends")}　${material(lib,witness.shared)}</p>`:""}`:""}
     </div>
    <p>${t("表中每次改变的对象是三处预先选出的节点与联动块。全硬无解时暂缓每对冲突的两个端点。这样得到的唯一组在同一处理的 29 个条件下保持相同。","The targets are three preselected combinations of clade and block. Infeasible runs defer both endpoints of every conflict. The resulting unique groups stay unchanged across 29 windows per treatment.")}</p>
    ${note(t("只取基准 A 会按观测结果筛选。剩余冲突减少本身不能证明该条件更可靠。","Baseline A filters on an observed result. Fewer conflicts alone do not validate this choice."))}
    ${rec(64,t("还剩哪些记录","Inspect residual records"),{panel:zPanel(panel)})}　${rec(67,t("逐份撤去参照","Check single-reference removals"),{panel})}`;
}

function records(lib,data,p) {
  const panel=pick(p.panel,z24,"z24-retained");
  const window=pick(p.window,["native","scope_only","shares_only"]);
  const vars=data.variables.filter(r=>r.panel===panel&&r.window===window);
  const row=data.extra[panel==="z24-loci"?"g40":panel];
  const col=k=>k? k.split(",").map(r=>material(lib,r)).join("<br>") : "—";
  return `${heading("G64",t("一条记录为什么会同时要求纳入和排除？","When can one record trigger opposing demands?"))}
    <p>${t("三处同时取基准 A，三种 Z24 替代处理还剩 30、7 和 22 对冲突。逐对复查，每一对的两端都可以由同一条记录触发。","With baseline A at all three targets, the three alternative Z24 treatments leave 30, 7 and 22 conflicts. For every pair a single record can trigger both ends.")}</p>
    ${table([t("处理","Treatment"),t("剩余冲突对","Remaining pairs"),t("双向变量","Dual variables"),t("只撤其纳入后","Omit inclusion"),t("只撤其排除后","Omit exclusion")],
       Object.entries(data.extra).map(([k,r])=>[href(ref(61,{panel:k,mask:7,window:"base_A"}),label(k),"j-tree"),...["pairs","dual","drop_in","drop_out"].map(v=>fmt(r[v]))]))}
    ${bar(choose("panel",t("核位点处理","Nuclear treatment"),z24,panel),
      tabs("window",t("改变的部分","Component"),["native","scope_only","shares_only"].map(k=>[k,windowName(k)]),window))}
    <h3>${t("四处候选变量中有","Dual variables among four candidates")} ${vars.filter(r=>+r.dual).length} ${t("处双向","")}</h3>
    ${table([t("节点及块前缀","Clade and block"),t("可提出纳入","Include"),t("可提出排除","Exclude"),t("共同记录","Shared record")],
      vars.map(r=>[tree("g37work",r.node,r.node.slice(-5))+" · "+h(r.block.slice(0,6)),col(r.include),col(r.exclude),e(r.shared)]))}
    ${note(t("只补编号时沿用共用编号的原份额。只换份额时仅在共有编号上替换。两种假设用于定位差异，整图删边数仅适用于实见处理。","Adding loci holds original shares on shared loci fixed. Replacing shares changes those shared loci alone. These are diagnostics. Graph totals above apply only to the observed treatments."))}
    ${+row.pairs?rec(61,t("沿剩余冲突的路径回查","Trace residual conflicts"),{panel,mask:7,window:"base_A"}):""}　${rec(67,t("撤参照后还能重现吗","Repeat after removing references"),{panel:panel==="z24-loci"?"g40":panel})}`;
}

function withdrawn(lib,data,p) {
  const panel=pick(p.panel,Object.keys(data.rules),"z24-raw");
  const cases=data.singles.filter(r=>r.panel===zPanel(panel));
  const target=pick(p.target,cases.map(focus),"i10-n08258/tbm008235");
  const r=cases.find(v=>focus(v)===target), rows=data.subsets.filter(v=>v.panel===r.panel&&focus(v)===target);
  const stat=({original_failed:t("原来未通过","No baseline call"),untestable:t("无法单撤复测","No testable removal"),failed:t("存在未重现的单撤","Some removals fail"),passed:t("所有可测单撤均重现","All testable removals pass")})[r.status];
  const names={native:t("原面板","Original"),testable:t("能测的单撤都须过","All testable removals pass"),required:t("还需有可测单撤","Also require a testable removal"),subsets:t("右侧任一非空子集","Every nonempty right subset"),any_side:t("每侧均可撤且过","Removal on every side possible and passes")};
  return `${heading("G67",t("一份参照能改变纳入要求吗？","Can one reference change an inclusion demand?"))}
    <p>${t("从原工作层出发，只复查七处纳入要求。保留所有能测的单撤都通过的要求，六种处理还剩 11 到 18 对冲突。","Starting from the original working layer, recheck seven inclusion targets. Requiring every testable single withdrawal to pass leaves 11 to 18 conflicts across six treatments.")}</p>
    ${bar(choose("panel",t("整图处理","Treatment"),Object.keys(data.rules),panel))}
    ${table([t("纳入要求的复查条件","Inclusion condition"),t("原有要求","Before"),t("保留要求","Kept"),t("整图冲突对","Conflicts in graph")],
      Object.entries(names).map(([k,n])=>{const v=data.rules[panel][k];return [n,fmt(v.before),fmt(v.kept),fmt(v.remaining)];}))}
    ${note(t("七处的左侧和姊妹侧各只有一份参照。若要求每侧都能撤去一份，七处自然全部退出。由此得到的零冲突不支持相反方向。","Left and sister arms each contain one reference. Requiring removal on every arm necessarily excludes every target. The resulting zero conflicts cannot support an opposite direction."))}
    ${bar(selectFocus(data,cases,r))}
    <h3>${stat}</h3>${sampleLine(lib,data,r)}
    <p>${t("纳入测定使用","Inclusion test from")} ${label(r.panel)} · ${t("原方向","Original call")} ${status(r.direction)} · ${t("撤后未重现的编号","Failed after dropping")} ${e(r.failed)}</p>
    ${table([t("右侧保留编号","Right references kept"),t("可测号","Loci"),t("全体","All"),t("偶半","Even"),t("奇半","Odd"),t("三者同向","Joint call")],
      rows.map(v=>[h(v.kept),fmt(v.n),status(v.vote),status(v.half0),status(v.half1),status(v.direction)]))}
    ${note(t("统一按 L、R、待测材料、姊妹侧排列。B 或 C 才要求纳入。非 Z24 替换使用 Z24 原处理的纳入检验。","The order is left, right, focal sample, sister. Only B and C require inclusion. Non-Z24 replacements use the original Z24 inclusion test."))}
    ${r.node==="i10-n00496"?rec(63,t("Eminium 的旧版覆盖","Eminium coverage")):rec(70,t("拿这份记录查旧版","Check this record in earlier data"),{panel:r.panel,target})}`;
}

function legacy(lib,data,p) {
  const panel=pick(p.panel,z24,"z24-raw");
  const cases=data.earlier.filter(r=>r.panel===panel);
  const target=pick(p.target,cases.map(focus),"i10-n08258/tbm008235");
  const r=cases.find(v=>focus(v)===target), select=v=>v.panel===panel&&focus(v)===target;
  const limits=data.limits.filter(select), votes=data.profiles.filter(select);
  const part=pick(p.half,["all","0","1"]);
  const name=k=>k==="K"?"Kew 2.1":label(panel);
  const total=k=>fmt(String(cases.reduce((s,v)=>s+Number(v[k]),0)));
  return `${heading("G70",t("旧树上的同一批四叶支持哪个方向？","Which direction survives on the same four leaves?"))}
    <p>${t("七处中有六处可在 Kew 2.1 上复测。限定到相同运行号、位点和四叶后，未见两版都能通过的方向。00496 缺左侧及姊妹侧参照。","Kew 2.1 covers six of seven targets. On the same runs, loci and quartets, no case passed in both versions. Target 00496 lacks left and sister references.")}</p>
    ${bar(choose("panel",t("核位点处理","Treatment"),z24,panel),selectFocus(data,cases,r))}
    <div class="j-feature">
    <div class="j-kicker">Kew 2.1　/　${label(panel)}</div>
    ${sampleLine(lib,data,r)}
    <dl class="j-metrics">${metric(t("共同编号","Shared loci"),fmt(r.loci))}${metric(t("成对四叶","Quartet pairs"),fmt(r.quartets))}
      ${metric(t("方向有别","Different"),fmt(r.changed))}${metric(t("双方已解的改向","Resolved changes"),fmt(r.resolved_change))}</dl>
    ${table([t("范围","Window"),t("处理","Source"),t("可测号","Loci"),t("全体","All"),t("偶半","Even"),t("奇半","Odd"),t("三者同向","Joint call")],
      votes.flatMap(v=>["K","Z"].map(k=>[windowName(v.window),name(k),fmt(v[k+"_n"]),status(v[k+"_vote"]),status(v[k+"_half0"]),status(v[k+"_half1"]),status(v[k+"_direction"])])))}
    </div>
    <h3>${t("先对齐编号，再对齐四叶","Match loci first, then match leaves")}</h3>
    ${bar(tabs("half",t("分半","Partition"),["all","0","1"].map(k=>[k,half(k)]),part))}
    ${table([t("范围","Window"),t("来源","Source"),t("编号","Loci"),t("四叶","Quartets"),"A","B","C",t("本组方向","Call")],
      limits.filter(v=>v.half===part).map(v=>[windowName(v.window),name(v.source),fmt(v.n),fmt(v.quartets),e(v.A),e(v.B),e(v.C),status(v.direction)]))}
    ${note(t("A、B、C 列为任撤一号后的最低平均份额，须严格超过一半。未解四叶留在分母。此处只测纳入题，A 表示左右两侧成对，B、C 才要求纳入。","A, B and C show minimum mean shares after any one locus is removed. They must exceed one half. Unresolved quartets stay in the denominator. This tests inclusion only. A pairs the two child clades, while B and C require inclusion."))}
    <p>${t("本处理中，12 组节点与记录共有","Across 12 clade and record combinations for this treatment,")} ${total("quartets")} ${t("次对照，其中","comparisons include")} ${total("resolved_change")} ${t("次两树都已解而方向有别。不同题可复用材料。","changes resolved in both trees. These tests reuse samples.")}</p>
    ${rec(73,t("用相同记录复测排除题","Test exclusion on this record"),{panel,target})}　${rec(67,t("检查同一份记录的参照敏感性","Check sensitivity to references"),{panel:panel==="z24-loci"?"g40":panel,target})}　${rec(63,t("Eminium 能比较哪一题","Which Eminium test is possible?"))}`;
}


function outer(lib,data,p) {
  const panel=pick(p.panel,z24,"z24-loci");
  const version=pick(p.version,["2.1","1.1"]);
  const rows=data.coverage.filter(r=>r.version===version);
  const target=pick(p.target,rows.map(focus),"i10-n08258/tbm000017");
  const r=rows.find(v=>focus(v)===target);
  const match=v=>v.panel===panel&&v.version===version&&focus(v)===target;
  const windows=data.outer.filter(match);
  const window=pick(p.compare,windows.map(v=>v.window));
  const row=windows.find(v=>v.window===window);
  const selected=v=>match(v)&&v.window===window;
  const missing=key=>({e:t("待测材料","Focal sample"),A:t("目标侧","Target arm"),C:t("姊妹侧","Sister arm"),D:t("父组外","Exterior")})[key];
  const details=row?data.outer_votes.filter(selected).map(v=>{
    const bounds=data.outer_limits.filter(a=>selected(a)&&a.question===v.question&&a.source===v.source);
    const lower=["all","0","1"].map(k=>bounds.find(a=>a.half===k));
    return [v.question+" · "+(v.source==="K"?"Kew "+version:label(panel)),fmt(v.n),status(v.vote),status(v.half0),status(v.half1),status(v.direction),v.question==="O"?lower.map(a=>rate(a.C,4)).join(" / "):"—"];
  }):[];
  const cells=data.outer_joint.filter(selected), letters=["A","B","C","U"];
  return `${heading("G73",t("同样的材料，排除和纳入能分别重现吗？","Do exclusion and inclusion reproduce on matched material?"))}
    <p>${t("每种 Z24 处理都能和 Kew 1.1 比两项，和 2.1 比十二项。所有可测排除题 O 两版都判 C。旧版可测的纳入题 I 没有重现纳入要求。","Each Z24 treatment matches two comparisons in Kew 1.1 and twelve in 2.1. Every measurable exclusion test O gives C in both trees. No measurable earlier inclusion test I reproduces an inclusion demand.")}</p>
    ${bar(tabs("version",t("旧版","Earlier release"),[["2.1","Kew 2.1"],["1.1","Kew 1.1"]],version),
      choose("panel",t("处理","Treatment"),z24,panel),selectFocus(data,rows,r))}
    ${sampleLine(lib,data,r)}
    ${table([t("排除题","Exclusion"),"e · "+t("待测号","Focal"),"A · "+t("目标侧","Target"),"C · "+t("姊妹侧","Sister"),"D · "+t("外侧数","Outside count")],
      [["Kew "+version+" / Z24",r.missing?.includes("e")?"—":e(r.e),e(r.A),e(r.C),fmt(r.D)]])}
    ${!row?note(t("共同登记不全，不能测 O。缺少","O cannot be tested. Missing ")+[...r.missing].map(missing).join(" · ")):`
    ${bar(tabs("compare",t("对齐范围","Alignment"),windows.map(q=>[q.window,q.window==="own"?t("各题可测号","Question-specific loci"):t("O 和 I 的共同号","Shared O and I loci")]),window))}
    <dl class="j-metrics">${metric(t("O 的编号","O loci"),fmt(row.O_n))}${metric(t("O 的四叶","O quartets"),fmt(row.O_quartets))}
      ${metric(t("I 的编号","I loci"),fmt(row.I_n))}${metric(t("I 的四叶","I quartets"),fmt(row.I_quartets))}</dl>
    ${table([t("题与来源","Test and source"),t("编号","Loci"),t("全体","All"),t("偶半","Even"),t("奇半","Odd"),t("三者同向","Call"),t("O 题 C 下界 · 全 / 偶 / 奇","O lower bounds for C · all / even / odd")],details)}
    ${!+row.I_available?note(t("1.1 缺共同左侧参照，不能测 I。O 可以使用右侧 8115，姊妹侧只有 8113。","Release 1.1 has no shared left reference for I. O uses right reference 8115 and the single sister reference 8113.")):""}
    <details><summary>${t("逐四叶转向矩阵","Paired quartet counts")}</summary>
    ${cells.map(a=>table([a.question+" · Kew ↓　Z24 →",...letters],letters.map(w=>[w,...letters.map(b=>fmt(a[w+b]))]))).join("")}</details>`}
    ${note(t("同一题的两版使用相同运行、编号和四叶。O 与 I 的四叶不同，判读字母不能跨题合并。O 的 C 指待测叶与父组外配对。每个实测 O 的姊妹侧都只有一份参照，缺少独立重复。","Within a test the two releases share runs, loci and leaves. O and I use different quartets, so their letters cannot be pooled. C in O pairs the focal leaf with the exterior. Every measured O has just one sister reference and lacks independent replication."))}
    ${rec(82,t("同一组五叶能通过吗","Can the same five leaves pass?"),{panel,target,version})}
    ${row?rec(76,t("检查外侧范围","Check exterior layers"),{panel,target,version}):""}
    ${r.node==="i10-n00496"?rec(63,t("查看 Eminium 的另一道题","See another Eminium test")):rec(70,t("对照 2.1 纳入题","Check the 2.1 inclusion test"),{panel,target})}`;
}

function eminium(lib,data,p) {
  const policy=pick(p.policy,["all","omit"]), options=["0","231","232","255","260","261","262"];
  const drop=pick(p.drop,options), part=pick(p.part,["all","even","odd"]);
  const select=v=>v.policy===policy&&v.drop===drop;
  const rows=data.eminium.filter(select);
  const r=data.pairs.find(v=>select(v)&&v.part===part), cols=["A","B","C","U"];
  return `${heading("G63",t("Eminium 的六道题，旧版只能复测一道","Only one of six Eminium tests can be repeated"))}
    <p>${t("同一运行 ERR7618832 在 00468 节点的排除题有三侧共同参照。原范围的 97 个共同编号中，Kew 2.1 全体与两半均判 C。Z24 全体与偶半判 A，奇半未通过。试着只撤去参照 232。","Run ERR7618832 has all three reference arms for the exclusion test at 00468. In the original 97 shared loci Kew 2.1 gives C overall and in each half. Z24 gives A overall and in the even half, with no call in the odd half. Try removing reference 232.")}</p>
    <p>${tree("g37work","i10-n00468")}　${material(lib,"tbm002004")}</p>
    ${bar(choose("drop",t("撤去参照","Drop reference"),options.map(k=>[k,+k?k:t("全留","Keep all")]),drop),
         tabs("policy",t("更正范围","Corrections"),[["all",t("全部参照","All references")],["omit",t("排除更正名单","Omit corrected references")]],policy))}
    ${table([t("来源","Source"),t("范围","Partition"),t("编号","Loci"),t("方向","Call"),"A · "+t("下界","Min"),"B · "+t("下界","Min"),"C · "+t("下界","Min"),"U · "+t("均值","Mean")],
        rows.map(v=>[v.tree==="kew"?"Kew 2.1":"Z24",half(v.part),fmt(v.n),status(v.vote),...["A","B","C"].map(k=>rate(v["min_"+k],4)),rate(v.mean_U,5)]))}
    ${note(t("下界取任撤一个可测编号后的最低平均份额。依次用待测材料、内侧、姊妹侧、外侧组成四叶。C 表示与外侧成对，在本题要求排除。A 不自动要求纳入。","The minimum is the lowest mean share after any one usable locus is dropped. Leaves are focal sample, inside, sister and outside. C pairs the sample with the outside and demands exclusion here. A does not require inclusion."))}
    <h3>${t("逐四叶方向对照","Paired quartet directions")}</h3>
    ${bar(tabs("part",t("分半","Partition"),["all","even","odd"].map(k=>[k,half(k)]),part))}
    <dl class="j-metrics">${metric(t("同号同叶","Paired quartets"),fmt(r.quartets))}${metric(t("方向不同","Different"),fmt(r.different))}${metric(t("均已解的改向","Resolved changes"),fmt(r.resolved_changes))}</dl>
    ${table(["Kew 2.1 ↓　Z24 →",...cols],cols.map(k=>[k,...cols.map(a=>fmt(r[k+a]))]))}
    ${note(t("U 为未解。矩阵按四叶计数，判读按每个编号内先算份额再对编号等权。其他五题缺臂，无法据此认定原冲突重现。","U is unresolved. The matrix counts quartets, while calls weight loci equally after calculating shares within loci. The other five tests lack coverage, so the original conflict remains unverified."))}
    ${rec(61,t("查看 Eminium 在原面板的传播","Trace Eminium in the original panel"),{panel:"g40",mask:"0",edge:"1"})}`;
}

export async function content(lib,p) {
  const data=await file("conflicts");
  const studies={"61":graph,"64":records,"67":withdrawn,"70":legacy,"73":outer,"76":exterior,"79":exterior,"82":exterior,"85":exterior,"63":eminium};
  const key=pick(p.study,Object.keys(studies),"61");
  return `<article class="j-paper"><div class="j-sub">${names().map(([id,k])=>href(ref(id),"G"+id+" · "+k,key===id?"active":"")).join("")}</div>
    ${studies[key]===exterior?await exterior(lib,data,p):studies[key](lib,data,p)+sourceList([43,61,63,64,67,70,73],[data])}</article>`;
}
