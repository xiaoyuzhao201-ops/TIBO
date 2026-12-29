import {states} from "./journal-states.js";
import {t,h,file} from "./lib.js";
import {heading,choose,tabs,table,bar,metric,note,rec,sourceList,ref,href,range,fmt,levels,pick,tree,level,material} from "./journal.js";

const names=()=>({free:t("不增加质体条件","No plastid constraint"),p21:"Li 2021",li23:"Li 2023",joint:t("两项同时","Both studies")});
const roots=()=>[["0",t("非海生","Non-marine")],["1",t("海生","Marine")],["free",t("自由","Free")]];
const costs=()=>["1:1","2:1","1:2"];
const interval=x=>x==="-"?t("空集","Empty set"):x==="[3,3]"?"{3}":h(x).replace("inf","∞");
const rangeTitle=r=>r.lo===r.hi?"r = "+r.lo:r.lo==="0"?"0 < r < "+r.hi:r.hi==="inf"?"r > "+r.lo:r.lo+" < r < "+r.hi;
export const clear=(k,p)=>({policy:p?.study==="86"?["unit"]:["terminal"],node:["phase"],source:["sample","window"],root:["window"],sample:["window"],panel:["withdraw"],layer:["withdraw"],view:["cost"]}[k]||[]);
function nav(id) {
  return `<div class="j-sub">${[["65",t("并列历史","Tied histories")],["71",t("根与代价","Roots and costs")],["74",t("撤去对应","Withdraw matches")],
    ["77",t("联合撤除","Joint withdrawals")],["80",t("凭证追溯","Vouchers")],["83",t("撤去借值","State transfers")],["86",t("单项恢复","Restore one")],["92",t("供值单位","Donor units")],["95",t("换样复查","Sample swaps")],["107",t("同步撤参照","Paired withdrawals")],["62",t("位置与细化","Placements")],["29",t("原树对照","Earlier trees")]].map(([i,k])=>href(ref(i),k,id===i?"active":"")).join("")}</div>`;
}
function spectrum(data,p) {
  const source=pick(p.source, Object.keys(names()),"p21");
  const r=data.choices[source];
  const slots=Array.from({length:4},(_,i)=>i+2);
  const rows=r.spectrum.filter(x=>BigInt(x.local_pairs)>0n);
  const cells=rows.map(x=>{
    const present=x.optima.split("|").map(v=>+v.split(",")[1]);
    return [fmt(x.score),...slots.map(i=>present.includes(i)?
      `<span class="j-mark" aria-label="${t("退出","Exits")} ${+x.score-i}">${t((+x.score-i)+" 退",(+x.score-i)+" out")}</span>`:"—"),fmt(x.local_pairs)];
  });
  return `${heading("G65",t("海草进入海洋，最少需要几次？","How many times did these lineages enter the sea?"))}
    <p>${t("在固定的 362 个取样单位中，137 个有狭义海生编码。这里限定严格层、根非海生、进退等代价。每棵允许的二叉树至少需要两次进入。","Of 362 units, 137 have a narrow marine coding. With the strict layer, non-marine root and equal costs, every allowed binary refinement requires at least two gains.")}</p>
    ${bar(tabs("source",t("加入质体三叶要求","Plastid triplet constraints"),Object.entries(names()),source))}
    <section class="j-feature">
      <div class="j-kicker">${names()[source]} · i10-n00092 / i10-n00114</div>
      <dl class="j-metrics">${metric(t("同分集合","Optimum sets"),r.classes,t("类","classes"))}
        ${metric(t("每树最小代价","Minimum cost per tree"),range(r.min_score,r.max_score))}
        ${metric(t("最优进入次数","Gains at optimum"),range(r.min_gain,r.max_gain))}
        ${metric(t("两处三叶要求","Triplets at two nodes"),r.rules92+" + "+r.rules114)}</dl>
      <p>${+r.classes===7?t("原有 18 类中保留 7 类。每类都容纳两次进入，有些还允许三、四或五次进入并列。","Seven of 18 sets remain. Every set admits two gains, sometimes tied with three, four or five."):
        t("18 类均可出现。有的树必须进入至少三次，即使也有树只需两次。","All 18 sets occur. Some trees require at least three gains, even though others permit two.")}</p>
      ${note(t("质体条件来自学名相同的取样。只接受来源号全等时没有可检验的三叶。撤去 Li 2021 中川蔓藻的对应，7 类即恢复为 18 类。","Plastid constraints use matched names. Exact source identifiers yield no testable triplets. Dropping the Li 2021 Ruppia match restores all 18 sets."))}
      ${rec(74,t("检验川蔓藻的影响","Test the Ruppia match"),{source:"p21",sample:"drop.p21-s0218"})}
    </section>
    <h3>${t("同一行里的解并列最优","Tied optima share a row")}</h3>
    <p>${t("列头是进入次数，有色格子是对应的退出次数。横线表示这组最优解没有该组合。末列只数两个多叉处的局部二叉组合，不能读成支持率。","Columns give gains. Shaded cells show the corresponding exits. A dash excludes that pairing from the set. The last column counts pairs of local refinements, with no probability interpretation.")}</p>
    ${table([t("代价","Cost"),...slots.map(n=>t(n+" 进",n+" in")),t("局部组合","Local pairs")],cells,t("并列解释","Tied histories"),"j-matrix")}
    <p>${t("两个位置共有","Across the two locations,")} ${fmt(r.local_pairs)} ${t("种局部组合。不能从性状代价反推核树分支。","local pairs. Trait costs cannot establish nuclear clades.")}</p>
    ${rec(71,t("改变根态或进入代价","Change root or cost"),{source:source==="joint"?"p21":source})}　
    ${tree("g40wholestrict","i10-n00092",t("定位到条件树","Locate in the conditional tree"))}
    ${sourceList([62,65,68,71,74],[data])}`;
}

function ratios(data,p,withdraw) {
  const source=pick(p.source,withdraw?["p21","li23"]:["free","p21","li23"],"p21");
  const root=pick(p.root,["0","1","free"],"0");
  const opts=Object.entries(names()).filter(([k])=>k!=="joint"&&(!withdraw||k!=="free"));
  const samples=data.removals[source];
  const sample=withdraw?pick(p.sample,Object.keys(samples),p.study==="68"&&source==="p21"?"drop.p21-s0218":"full"):"full";
  const selected=withdraw?samples[sample]:null;
  const challenge=data.sensitivity.find(r=>r.source===source&&r.case===sample);
  const all=withdraw?data.removal_windows:data.windows;
  const windows=all.filter(r=>r.case===(withdraw?selected.profile:source)&&r.root===root);
  const windowKey=r=>r.lo+".."+r.hi;
  const chosen=pick(p.window,windows.map(windowKey),windowKey(windows.find(r=>r.lo===r.hi&&r.lo==="3") || windows.find(r=>r.lo==="1"&&r.hi==="1") || windows[0]));
  const current=windows.find(r=>windowKey(r)===chosen);
  const sampleText=k=>{
    const id=k.slice(5);
    return k.startsWith("drop.")?t("撤 ","Omit ")+data.matches[id].name+" · "+id:
      ({full:t("同名全投影","All exact name matches"),common:t("仅共同学名","Shared names only"),same_source:t("仅来源号全等","Identical source IDs only"),
      first:t("固定首个对应","First match only"),counterfactual_Ruppia:t("反事实 · 替换川蔓藻属种名","Counterfactual · replace the Ruppia name")})[k];
  };
  const rootOnly=k=>interval(withdraw?selected["root_"+k+"_only_2"]:data.intervals[source][k].all_only_2);
  const empty=selected?.status==="untestable";
  const total=BigInt(current.trees);
  const freq=x=>BigInt(x)===0n?t("无","None"):BigInt(x)===total?t("全部树","All trees"):t("部分树","Some trees");
  // G74's two untestable identifier-only cases carry the exact unconstrained baseline.
  const row=withdraw?selected:source==="free"?data.removals.p21.same_source:data.removals[source].full;
  if (!withdraw && source==="free" && (row.status!=="untestable" || row.rules92!=="0" || row.rules114!=="0"))
    throw new Error("Expected the unconstrained G74 baseline");
  const compare=source==="free"?"p21":source;
  return `${heading(withdraw?"G68 · G74":"G71",withdraw?t("换一份对应，结论会变吗？","What changes when a match is removed?"):t("何时每棵树都恰好两次进入？","When does every tree require exactly two gains?"))}
    <p>${t("固定 362 个单位和严格层原码。r 是进入海生状态相对退出的代价。分别考察根为非海生、海生或允许两者并保留并列。","Hold 362 units and the strict coding fixed. The ratio r is the cost of a marine gain relative to an exit. The root can be non-marine, marine or free with ties retained.")}</p>
    ${bar(tabs("source",t("质体资料","Plastid source"),opts,source),withdraw?choose("sample",t("样本对应","Matching"),Object.keys(samples).map(k=>[k,sampleText(k)]),sample):"")}
    ${empty?note(t("没有来源号完全一致的可检验三叶。下列数值为没有附加要求的基线。","No testable triplet has identical source IDs. Values below are the unconstrained baseline.")):""}
    ${selected?.status==="counterfactual"?note(t("反事实情景。把 Li 2023 的 Ruppia brevipedunculata 当成 R. maritima，仅用于检查跨种替换的影响。","Counterfactual. Treating Ruppia brevipedunculata in Li 2023 as R. maritima tests a cross-species substitution.")):""}
    ${withdraw&&challenge&&!empty?`<p>${t("在根态为 0、进退等代价下，当前对应保留","With a non-marine root and equal costs, this selection retains")} <b>${fmt(challenge.classes)}</b> ${t("类同分集合。撤去对应不会删除核树上的末端。","sets of optima. Removing a match leaves nuclear tips in place.")}</p>`:""}
    <div class="j-feature"><h3>${t("所有树的所有最优解均为两次进入","Every optimum of every tree has two gains")}</h3>
      <dl class="j-metrics">${roots().map(([k,v])=>metric(t("根 · ","Root · ")+v,rootOnly(k))).join("")}
      ${metric(t("三种根设定的交集","All three root settings"),interval(row.all_roots_only_2))}</dl>
      <p>${t("若每棵树只需有一个两次进入的最优解，三种根设定都满足的 r 为","If just one two-gain optimum per tree suffices, the intersection is")} <b>${interval(row.all_roots_allows_2)}</b>。</p>
      ${note(t("圆括号不含端点，方括号含端点。区间描述模型条件，真实代价和祖先状态仍未知。","Round brackets exclude endpoints. Square brackets include them. True costs and ancestral states are unknown."))}</div>
    <h3>${t("检查每一个临界点","Inspect an exact breakpoint")}</h3>
    ${bar(choose("root",t("根状态","Root"),roots(),root),choose("window",t("代价比","Cost ratio"),windows.map(r=>[windowKey(r),rangeTitle(r)]),chosen))}
    <p><b>${h(rangeTitle(current))}</b> · ${t("最优解释的进入次数","Gains among optima")} <strong>${range(current.min_gain,current.max_gain)}</strong></p>
    ${table([t("进入次数","Gains"),t("至少一解满足","At least one optimum"),t("所有解满足","Every optimum")],[0,1,2].map(k=>[String(k),freq(current["allows_"+k]),freq(current["only_"+k])]))}
    ${note(t("若根已是海生，零次进入可以表示起始时已处于该状态。同一棵带名树在此只计一次。","Zero gains can mean a marine root. Each distinct labelled tree is counted once."))}
    <details><summary>${t("查看精确树数","Exact tree counts")}</summary>${bulky([[t("全部","All"),current.trees],[t("至少一解两进","At least one two-gain optimum"),current.allows_2],[t("所有解两进","Only two-gain optima"),current.only_2]])}</details>
    ${rec(65,t("查看原对应、根非海生时的等代价解释","Inspect original matches with equal costs and a non-marine root"),{source})}　
    ${!withdraw?rec(74,source==="free"?t("对照 Li 2021 的撤样条件","Compare Li 2021 withdrawals"):t("撤去一份对应","Withdraw a match"),{source:compare,root}):rec(71,t("不撤对应的代价区间","Compare original cost ranges"),{source,root})}
    ${sourceList([65,68,71,74],[data])}`;
}
function bulky(fields) {
  return fields.map(([k,v])=>`<p>${h(k)}<br><code class="j-number">${h(v)}</code></p>`).join("");
}
function early(data,p) {
  const view=pick(p.view,Object.keys(data.views),"g27_working");
  const v=data.views[view], c=v.profiles.marine.all;
  const root=pick(p.root,["0","1","free"],"0"), cost=pick(p.cost,costs(),"1:1");
  const fit=c.exact[root][cost];
  return `${heading("G29",t("固定原多叉时，哪些解释同分？","Which histories tie on the original tree?"))}
    <p>${t("39 个取样视图各自诱导一棵树，分别含 6 至 388 个单位，其中 16 个视图有 362 个单位。此处使用狭义海生编码和全部已知记录，比较时还需核对建树条件。","The 39 sampling views induce separate trees with 6 to 388 units. Sixteen views contain 362 units. Narrow marine coding uses all known records. Check the tree conditions before comparing views.")}</p>
    ${bar(choose("view",t("视图","View"),Object.keys(data.views),view),choose("root",t("根状态","Root"),roots(),root),choose("cost",t("进退代价","Gain / exit costs"),costs(),cost))}
    <dl class="j-metrics">${metric(t("单位","Units"),v.units)}${metric(t("有观测","Observed"),c.observed)}${metric(t("未知","Unknown"),c.unknown)}</dl>
    ${c.evidence==="no_observations"?note(t("此视图没有观测，不能将模型零分视作没有转变。","No observations. A model score of zero cannot establish absence of transitions.")):
    table([t("实际根","Root"),t("进入","Gains"),t("退出","Exits"),t("代价","Cost")],fit.optima.map(row=>[...row,fit.score]))}
    ${sourceList([29])}`;
}
function placements(data,p) {
  const layers=levels();
  const panel=pick(p.panel,[...new Set(data.rates.map(r=>r.panel))],"g40");
  const layer=pick(p.layer,["working","strict"],"strict"),root=pick(p.root,["0","1","free"],"0"),cost=pick(p.cost,costs(),"1:1");
  const options={native:t("狭义海生原码","Narrow marine"),masked:t("遮盖川蔓藻","Mask Ruppia"),one:t("假设川蔓藻为 1","Assume Ruppia = 1"),direct:t("限直接对应","Direct"),screened:t("排除标记","Screened"),direct_screened:t("直接且筛选","Direct and screened"),marine_broad:t("宽义海生","Broad marine"),submerged:t("主要沉水","Submerged")};
  const treatment=pick(p.trait,Object.keys(options),"native");
  const rows=data.rates.filter(r=>r.panel===panel&&r.layer===layer&&r.treatment===treatment&&r.root===root&&r.cost===cost);
  const id=pick(p.withdraw,rows.map(r=>r.representative||"none"),"none"),v=rows.find(r=>(r.representative||"none")===id);
  // G57 positions/index.tsv.gz has one strict withdrawal with hard_feasible=0.
  const diagnostic=panel==="g40"&&layer==="strict"&&id==="tbuf8473715781a38cf67ec";
  return `${heading("G62",t("改变位置和多叉细化","Vary placements and binary refinements"))}
    <p>${t("固定 362 个单位。每棵树各自取最优，范围保留不同树和所有并列解。撤去参照改变成员约束，不删除末端。","Hold 362 units fixed. Ranges cover optimum histories on each tree, including ties. Reference withdrawals change membership constraints while retaining tips.")}</p>
    ${bar(choose("layer",t("层","Layer"),layers,layer),choose("panel",t("处理","Panel"),[...new Set(data.rates.map(r=>r.panel))],panel),
      choose("withdraw",t("撤参照代表","Reference"),rows.map(r=>[r.representative||"none",r.representative||t("不撤","No removal")]),id),
      choose("trait",t("性状","Trait"),Object.entries(options),treatment),choose("root",t("根状态","Root"),treatment==="submerged"?[["0",t("非主要沉水","Not primarily submerged")],["1",t("主要沉水","Submerged")],roots()[2]]:roots(),root),choose("cost",t("进退代价","Gain / exit costs"),costs(),cost))}
    ${diagnostic?note(t("撤去 Typhonium 的参照作用后，严格层全部硬约束无解。以下仅为暂缓所有冲突端点后的诊断结果。","With the Typhonium reference withdrawn, the strict hard constraints have no solution. The figures below are diagnostic only and defer all conflicting endpoints.")):""}
    <dl class="j-metrics">${metric(t("原多叉代价","Original cost"),range(v.hard_min,v.hard_max))}${metric(t("二叉代价","Binary cost"),range(v.min_score,v.max_score))}
    ${metric(t("进入状态 1","Gains of state 1"),range(v.min_gain,v.max_gain))}${metric(t("同分集合类","Optimum sets"),fmt(v.tree_classes))}</dl>
    ${note(t("工作层对冲突端点采用暂缓规约。进入指进入选定性状的状态 1。各数值是模型输出，不能视作分支支持。","Conflicting endpoints are deferred where required. A gain enters state 1 of the selected trait. These model results do not measure branch support."))}
    <details><summary>${t("对照位置、配对和去重树的精确计数","Exact placement, pair and distinct-tree counts")}</summary>
      ${bulky([[t("位置安排","Placements"),v.placements],[t("位置与细化的组合","Placement–refinement pairs"),v.pairs],[t("去重带名树","Distinct labelled trees"),v.trees]])}</details>${sourceList([57,62],[data])}`;
}
function reduced(a,b){
  let x=BigInt(a),y=BigInt(b);
  while(y!==0n)[x,y]=[y,x%y];
  const n=BigInt(a)/x,d=BigInt(b)/x;
  return d===1n?String(n):n+"/"+d;
}
function projected(lib,data,p) {
  const nodes=[...new Set(data.cases.map(v=>v.node))];
  const node=pick(p.node,nodes,"i10-n00165");
  const rows=data.cases.filter(q=>q.node===node), layer=rows[0].layer, strict=layer==="strict";
  const phase=pick(p.phase,["baseline","additional"],node==="i10-n00165"?"additional":"baseline");
  const root=pick(p.root,["0","1","free"],"0");
  const measures={trees:t("去重带名树","Distinct labelled trees"),pairs:t("位置与细化","Placement–refinement pairs"),placements:t("原多叉位置","Unrefined placements")};
  const measure=pick(p.measure,Object.keys(measures),"trees");
  const base=rows.find(r=>r.mask===(phase==="additional"?"6":"7")&&r.omit==="0");
  const last=rows.find(r=>r.mask==="6"&&r.omit==="1");
  const a=base.profile,b=last.profile;
  const matched=data.changes.find(q=>q.before===a&&q.after===b&&q.root===root&&q.measure===measure);
  const stats=data.counts.filter(q=>q.root===root&&q.measure===measure);
  const old=stats.filter(r=>r.profile===a), after=stats.filter(r=>r.profile===b);
  const both=matched?reduced(matched.shared,matched.old):"1";
  const changed=Object.keys(data.domains[a]).filter(k=>data.domains[a][k].owners!==data.domains[b][k].owners);
  const titles=[t("原条件","Original"),t("撤参照","Withdraw reference"),t("撤 Z24","Without Z24"),t("联合撤除","Both")];
  const text=t("单独撤研究或撤参照，成员集都保持唯一。两项一起撤后有两个解。362 个单位的位置域只在撤研究时改变。","Each withdrawal alone preserves unique membership. Together they allow two sets. Only the study withdrawal changes the 362-unit projection.");
  const localChoice=pick(p.other,["d4","d5"],"d4");
  const local=data.local.filter(r=>r.other_blocks===localChoice&&r.measure==="trees");
  const historyRows=after.map(v=>[v.score,h(v.optima.replaceAll("|","  /  ")),old.some(q=>q.optima===v.optima&&q.score===v.score)?t("原有","Existing"):t("新增","New")]);
  return `${heading("G77",t("最优解释相同，允许的树也相同吗？","Do identical optimum counts imply identical trees?"))}
    <p>${t("先重算 G66 的整层要求，再投影到 362 个单位。狭义海生保持原编码，进退等代价。每棵树各自取最优，保留所有并列。","Recompute the G66 layer before projecting onto 362 units. Keep narrow marine coding and equal costs. Optimize each tree independently and retain all ties.")}</p>
    ${bar(choose("node",t("G66 目标","G66 target"),nodes.map(n=>[n,level(data.cases.find(q=>q.node===n).layer)+" · "+n]),node),
      choose("root",t("根状态","Root state"),roots(),root),choose("measure",t("计数对象","Count"),Object.entries(measures),measure))}
    ${table([t("条件","Condition"),t("目标成员集数","Target sets"),t("冲突对","Conflicts"),t("位置域","Domain"),t("并列解释类","Optimum sets")],rows.map((r,i)=>[titles[i],fmt(r.ways),fmt(r.conflicts),r.profile,String(stats.filter(v=>v.profile===r.profile).length)]))}
    ${!strict?note(t("工作层前两行暂缓 22 个冲突端点后才能求解。位置域编号只在 362 个单位上可比。","The first two working rows require deferral of 22 conflicting endpoints. Domain IDs refer only to this 362-unit projection.")):note(text)}
    <div class="j-feature">
      ${bar(tabs("phase",t("起点","Start"),[["baseline",t("原条件 → 联合撤除","Original → both")],["additional",t("撤 Z24 → 再撤参照","Without Z24 → both")]],phase))}
      <h3>${a} → ${b}　${a===b?t("位置域相同","Identical projected domains"):t("位置域发生变化","Projected domains differ")}</h3>
      <dl class="j-metrics">${metric(t("变动块","Changed blocks"),changed.length)}${metric(t("原有解释类","Prior classes"),old.length)}
        ${metric(t("变动后解释类","Classes after"),after.length)}${metric(t("原对象仍保留","Retained from start"),both)}</dl>
      ${matched?`<p>${t("新增","Added")} ${fmt(matched.new_only)} · ${t("不再出现","Lost")} ${fmt(matched.old_only)} · ${t("份额改变的类别（含新增与消失）","Changed shares (including gains and losses)")} ${fmt(matched.reweighted)}</p>
       <details><summary>${t("查看整数及交集","Exact counts and overlap")}</summary>${bulky([[t("原有","Prior"),matched.old],[t("变动后","After"),matched.new],[t("共有","Shared"),matched.shared]])}</details>`:""}
      ${a==="d2"&&b==="d3"?note(t("只改变了 Limnocharis flava 的挂点。两边各类最优解释的计数完全相同，实际共有的去重带名树却仅占 571/617。","Only the placements of Limnocharis flava change. Counts for every optimum set agree, yet only 571/617 of distinct labelled trees are shared.")):""}
      ${strict?note(t("严格层只要撤去 Z24 的要求就已到达 d5。再撤参照没有改变这个投影。","Removing Z24 alone already gives d5. Withdrawing the reference does not change this projection.")):""}
    </div>
    ${changed.length?`<details><summary>${t("比较发生变化的挂点","Compare changed placements")}</summary>
      ${table([t("块","Block"),a,b],changed.map(k=>[h(k),...[a,b].map(d=>data.domains[d][k].owners.split(",").map(v=>h(v.replace("i10-n",""))).join(" · "))]))}
      ${note(t("挂点只显示 G10 编号的末五位。","Only the last five digits of G10 clade IDs are displayed."))}</details>`:""}
    <details><summary>${t("查看联合撤除后的并列解","See optimum sets after both withdrawals")}</summary>
      ${note(t("每组三个数依次是实际根、进入、退出。斜杠分开同一棵树的并列向量。","Triples show actual root, gains and exits. Slashes separate tied optima on the same tree."))}
      ${table([t("代价","Cost"),t("并列向量","Tied optima"),t("相对起点","From start")],historyRows)}</details>
    <h3>${t("严格层的关键条件是一个借用值","A borrowed state matters in the strict layer")}</h3>
    <p>${t("以下固定严格层、根非海生、二叉细化。只改变一份大叶藻单位的许可挂点，或把按同名借用的海生状态改为未知。","This separate comparison fixes the strict layer, a non-marine root and binary refinement. Change one Zostera marina unit’s placements or mask the marine state borrowed by name as unknown.")}</p>
    <p>${material(lib,"tbm000134")} · ERR4180097</p>
    ${bar(tabs("other",t("其他块","Other blocks"),[["d4","d4"],["d5","d5"]],localChoice))}
    ${table([t("许可挂点","Allowed placements"),t("借用原码","Borrowed state"),t("遮为未知","Masked as unknown")],local.filter(r=>r.treatment==="native").map(r=>[r.owners.split(",").map(v=>h(v.slice(-5))).join(" / "),fmt(r.classes),fmt(local.find(v=>v.owners===r.owners&&v.treatment==="hide_one").classes)]))}
    ${note(t("仅在本页的挂点比较下，原 18 类之外的 23 类都依赖该借用值。遮盖该值没有把它改成非海生，树数也不表示概率。","In this placement comparison, all 23 additional classes depend on the borrowed state. Masking leaves it unknown. Tree counts are not probabilities."))}
    <p>${rec(92,t("比较另一种位置变化和 41 类的交集","Compare another placement change and the overlap of 41 classes"))}</p>
    ${rec(80,t("核查海草取样凭证","Trace the seagrass voucher"))}　${rec(83,t("撤掉同名赋值","Remove name transfers"))}　${rec(66,t("回查该分支的成员","Inspect this clade’s membership"),{node,layer})}　${rec(62,t("比较其他代价与编码","Other costs and codings"))}
    ${sourceList([42,62,66,77],[data])}`;
}

export async function content(lib,p) {
  const id=p.study==="68"?"74":p.study;
  if (id==="80"||id==="83"||id==="86"||id==="89"||id==="92") return `<article class="j-paper">${nav(id==="89"?"92":id)}${states(lib,await file("marine-states"),p)}</article>`;
  const data=await file(id==="29"?"g29":id==="77"?"joint-marine":"marine");
  const html=id==="77"?projected(lib,data,p):id==="29"?early(data,p):id==="62"?placements(data,p):id==="65"?spectrum(data,p):ratios(data,p,id==="74");
  return `<article class="j-paper">${nav(id)}${html}</article>`;
}
