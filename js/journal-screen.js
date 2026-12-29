/** Query the exact G27–38 observation windows. A missing arm is distinct from a zero. */
import {file,t,h,unique,reviewLink,caseLink} from "./lib.js";
import {heading,bar,tabs,table,note,tree,choose,pick,material,fmt,range,metric,rec,sourceList,ref,href,label,rate,e,level,invalid} from "./journal.js";

const windows=()=>({M:t("共同可测","Matched loci and leaves"),S:t("同号放宽材料","Same loci, own leaves"),N:t("各自可测","Own coverage"),E:t("额外编号","Extra loci")});
const roles=()=>({base:t("D 全部外侧","D · All outside"),a:t("DA 候选近外","DA · Candidate side"),b:t("DB 对手近外","DB · Rival side"),common:t("C 近外交集","C · Intersection"),fresh_a:t("重找 DA","New DA"),fresh_b:t("重找 DB","New DB")});
const rolesShort={base:"D",a:"DA",b:"DB",common:"C",fresh_a:"DA′",fresh_b:"DB′"};
const directions=["xz","xy","yz"];
const letters=["x","z","y","d"];
const format=k=>h(label(k));
const kept=n=>+n?t("保留","Kept"):t("未保留","Not retained");
const names=()=>[["37",t("逐枝判读","Decisions")],["38","Hydrolea"],["33",t("两版对照","Two releases")],["34",t("同四叶","Quartets")],
  ["36",t("四版对照","Four releases")],["35",t("禾本科","Grasses")],["31",t("取样范围","Coverage")],
  ["30",t("无患子科","Sapindaceae")],["27",t("取样登记","Registration")],["28",t("完整成员","Membership")]];
const prefix=(data,prefix="study/")=>({sources:Object.fromEntries(Object.entries(data.sources.tables).map(([k,v])=>[prefix+k,v]))});
const guide=()=>note(t("X 为共有，Z 为候选独有，Y 为对手独有，外侧为 D 或指定近外。XZ 支持候选，XY 支持对手，YZ 为第三方向。未解 U 计入分母，缺区时无票。每个位点内先归一，再给可测位点等权。至少两个位点且任撤一个仍严格过半才判方向。","X is shared, Z candidate-only, Y rival-only. The exterior is D or a specified subset. XZ favors the candidate, XY the rival, YZ a third split. Unresolved quartets count in the denominator. A missing arm has no vote. Loci receive equal weight after normalization. A call requires at least two usable loci and a majority after any one deletion."));
const screenLabel=k=>({empty:t("无对应","Empty"),singleton:t("只对应一份","Singleton"),universe:t("覆盖全部","All samples"),displayed:t("投影可见","Displayed"),crossing:t("交叉","Crossing")})[k];
const options=(vs,k)=>vs.map(v=>[v,k(v)]);
const rowsFor=c=>unique(c.flatMap(row=>Object.keys(rolesShort).map(k=>row[k])));
const choices=(name,vs,active)=>choose(name,t("题号","Question"),vs,active);
const defaultKey=(p,keys,preferred)=>pick(p,keys,keys.includes(preferred)?preferred:keys[0]);
const rating=(v)=>v===null?"—":rate(v,3);
const lookup=(obj,k)=>Object.hasOwn(obj,k)?obj[k]:invalid(k);
const sources=(ids,ds)=>sourceList(ids,ds);
const zoneTitle=(r,test)=>Object.keys(rolesShort).filter(k=>r[k]===test).map(k=>rolesShort[k]).join(" / ");
const originLinks=(lib,node)=>[lib.reviews.has(node)?href(reviewLink(node),t("G25 争议记录","G25 dispute"),"j-tree"):"",
  lib.cases.has(node)?href(caseLink(node),t("G23 直接检验","G23 test"),"j-tree"):""].filter(Boolean).join("　");
const presets=()=>["i10-n36051","i10-n20653","i10-n07351","i10-n01423","i10-n07643","i10-n21335","i10-n38161","i10-n04989"];
const whichNode=(p,keys,preferred)=>defaultKey(p.node,keys,preferred);
const chooseNode=(keys,active,title=t("锚点分支","Anchor clade"))=>choose("node",title,keys,active);
const tabNodes=(keys,selected)=>chooseNode(unique([selected,...presets().filter(k=>keys.includes(k)),...keys]),selected,t("已查分支","Reviewed clade"));
const caseOptions=(p,cases)=>{
  const keys=cases.map((r,i)=>String(i+1));
  const pos=cases.findIndex(r=>Object.keys(rolesShort).some(k=>r[k]&&r[k]===p.test));
  const index=pick(p.opponent,keys,pos===-1?"1":String(pos+1));
  const selected=cases[Number(index)-1];
  const select=choose("opponent",t("发表对手","Published rival"),cases.map((r,i)=>[keys[i],r.published?r.published.join(" / "):r.branch+" · "+r.policy]),index);
  return {selected,select};
};
const testOptions=(p,r)=>{
  const keys=rowsFor([r]), test=pick(p.test,keys);
  return {test,select:choose("test",t("外侧","Exterior"),options(keys,k=>zoneTitle(r,k)+" · "+k),test)};
};
const panelRows=(rows,half=true)=>table([t("版本与范围","Source and scope"),t("编号数","Loci"),t("方向","Call"),...(half?[t("偶半","Even"),t("奇半","Odd")]:[]),"XZ","XY","YZ","U"],
  rows.map(([k,r])=>[k,fmt(r.usable),format(r.vote),...(half?[format(r.half0),format(r.half1)]:[]),
    ...directions.map(v=>rating(r[v])+"<br><small>"+rating(r["min_"+v])+"</small>"),rating(r.unresolved)]));
const panelGuide=()=>note(t("各方向上行是位点等权均值，下行是任撤一号的最低值。奇偶分半按原编号位置从零起算。舍入后的比例仅供阅读。","For each direction the mean is above the minimum after any one deletion. Halves use zero-based positions in the original order. Display rounding never determines a vote."));
const panelRecords=(r,side,label1,label2)=>Object.entries(windows()).flatMap(([k,name])=>
  ["left","right"].map(a=>[(a==="left"?label1:label2)+" · "+k+" "+name,{...r[k][a],...side?.[k]?.[a]}]));
export const clear=(k,p)=>({
  node:["item","opponent","test","gene","zone","tip","removed"],opponent:["test","gene","zone","tip"],
  test:["item","gene","zone","tip","removed"],mode:["gene"],zone:["tip"],item:["removed"],scope:["removed"]
})[k]||[];

async function history(lib,p) {
  const d=await file("windows");
  const node=p.node||({"27":"i10-n40169","28":"i10-n28663","31":"i10-n12972"})[p.study];
  const row=lookup(d.nodes,node), w=row.windows;
  const picks=unique([node,"i10-n40169","i10-n28663","i10-n12972","i10-n04428","i10-n00011","i10-n40515",...(p.study==="31"?d.questions:[])].filter(k=>d.nodes[k]));
  const decisions=table([t("范围","Scope"),t("判读","Decision"),t("工作层","Working"),t("严格层","Strict")],
      Object.entries(windows()).map(([k,v])=>[k+" · "+v,format(w[k]),...["working","strict"].map(f=>k==="E"?"—":kept(w[k+"_"+f]))]));
  const views=["working","strict"].filter(k=>row[k]);
  const claims=table([t("锚点层","Anchor layer"),t("锚点","Anchors"),t("可能的成员集","Member sets"),t("单位数边界","Unit bounds"),t("记录数边界","Record bounds"),t("完整组","Full group")],
    views.map(k=>{const r=row[k], flag=k==="working"?"work":"strict";return [tree("g27"+flag,node,level(k)),fmt(r.anchors),fmt(r.ways),range(r.min_units,r.max_units),range(r.min_records,r.max_records),
     r.status==="one"?tree("g28whole"+flag,node,t("查看唯一组","Unique group")):r.status==="none"?t("无解","Infeasible"):t("多解","Multiple")];}));
  let extra="", ds=[d];
  if (p.study==="31"&&+w.contexts) {
    const a=await file("panel31"); ds.push(a);
    const cases=a.contexts[node];
    const opts=caseOptions({...p,test:p.test||(!p.opponent&&node==="i10-n12972"?"g25-5ab5685cdd375db8686c":undefined)},cases);
    const {test,select}=testOptions(p,opts.selected);
    extra=`${bar(opts.select,select)}${panelRows(panelRecords(a.tests[test],null,"Kew 4.0","Z24"))}${panelGuide()}
      ${note(t("M、S、N 单独列示，E 是 N 中未进入 S 的编号。C、重找的近外只作诊断。","M, S and N are separate windows. E contains the loci in N outside S. C and recomputed exteriors are diagnostic."))}`;
  }
  if (p.study==="27") extra=`<h3>${t("蜡梅属的配对依据","Matching Chimonanthus samples")}</h3>
    <p>${t("G27 只增加一个直接共用运行号 SRR11109040 的对应。这让 40169 的第二个子侧可测，严格层多保留一枝。另一个只对应组装的记录仍单列。","G27 adds a single match through shared run SRR11109040. The second child of 40169 becomes testable and the strict layer gains one clade. A separate assembly-only record stays separate.")}</p>
    <p>${material(lib,"tbm019281")}　↔　${material(lib,"tbm009489")}　${tree("g27strict","i10-n40169","i10-n40169")}</p>
    ${note(t("同一运行号说明重复使用观测，不能单独证明同一单株或馆藏标本。","A shared run identifies reused observations. It cannot by itself establish a shared individual or voucher."))}`;
  return `${heading("G"+p.study,({"27":t("从登记号回到分支","From accessions to clades"),"28":t("十八棵历史树能容纳同一组成员吗？","Can 18 trees share one membership?"),"31":t("取样范围能改变结论吗？","Can the observation window change the result?")})[p.study],tree(row.working?"g27work":"candidate",node))}
    ${bar(chooseNode(picks,node,t("当前分支及示例","This clade and examples")),originLinks(lib,node))}
    ${row.working?"":note(t("该候选在 G27 工作层已收起，G28 未就此组求解。这里仍可查到 G31 的复测题。","This candidate was already contracted in G27. G28 did not fit its membership. Its G31 comparisons remain available."))}
    ${p.study==="31"?`<p>${t("先在同一编号固定共同材料，再放宽材料或纳入额外编号。G31 N 只保留未被各自可测范围反驳的原工作组。","Start with shared samples at a locus. Then allow more leaves or additional loci. G31 N retains working clades without counterevidence under study-specific coverage.")}</p>
    ${decisions}${extra||note(t("本分支没有 G31 的对照题，沿用原层状态。","No G31 question for this clade. Earlier decisions carry over."))}${guide()}
    `:`${extra}<h3>${t("完整成员的条件范围","Conditional bounds on full membership")} · ${node}</h3>
    <p>${t("以 G27 的锚点组为目标，要求同一份完整成员同时符合十八棵历史树的约束。只能在指定登记和约束下读作唯一。","For each G27 anchor clade, one full membership must satisfy all 18 historical trees. Uniqueness applies only within that registry and those constraints.")}</p>
    ${views.length?claims:""}${note(t("表中只列本来保留该锚点组的层。多个可能集合的上下界不保证中间所有值都可行。","Only layers retaining the target are listed. Bounds on multiple sets do not imply that all intermediate values are attainable."))}
    ${rec(31,t("检查该分支的观测范围","Check the coverage of this clade"),{node})}`}
    <p>${+w.N_working?rec(37,t("继续到 G37 判读","Follow to G37"),{node}):t("本分支在进入 G37 前已收起。","This clade was contracted before G37.")}
    ${["i10-n12952","i10-n12972"].includes(node)?rec(30,t("查看无患子科取样","Inspect Sapindaceae samples"),{node}):""}</p>
    ${sources([27,28,31],ds)}`;
}

function earlierComparison(r,role) {
  const records=Object.entries(r);
  return `<h3>${t("同一问题在早期版本中能否重测？","Can earlier releases repeat this test?")}</h3>
    <p>${t("同一版本在原范围与三版共同范围都有同一个稳健的 XY 或 YZ，才构成双范围反向。","The same early version must give the same robust XY or YZ on its own and on the shared three-version set.")}
    ${role?t("此处为主问题。","This is a primary comparison."):t("此处为诊断，不能据此收起候选。","This is a diagnostic window and cannot trigger contraction.")}</p>
    ${table([t("早期版","Release"),t("范围","Window"),t("位点","Loci"),t("方向","Vote"),t("偶半","Even"),t("奇半","Odd"),"Kew 3.0","Kew 4.0"],
      records.flatMap(([k,v])=>["native","shared"].map(q=>[k==="1"?"1.1":"2.1",q==="native"?t("原范围","Native"):t("三版共同","Three releases"),fmt(v["n_"+q]),format(v[q]),format(v[q+"0"]),format(v[q+"1"]),q==="shared"?format(v.k3):"—",q==="shared"?format(v.k4):"—"])))}
    ${note(t("分半只作敏感性检查。3.0 与 4.0 两列也限定在各行三版共同可见的四叶。","Halves diagnose sensitivity only. The 3.0 and 4.0 columns also use the quartets jointly visible to the three releases in that row."))}`;
}
async function arms(lib,p,test) {
  const data=await file("kew33-arms"), r=data.tests[test];
  const zone=pick(p.zone,letters,"z");
  let tips=r[zone];
  if (zone==="d"&&r.mode==="exclude") {
    const remove=new Set(letters.flatMap(k=>r[k]));
    tips=Object.keys(data.pairs).map(Number).filter(k=>!remove.has(k));
  }
  const selected=pick(p.tip,tips.map(String));
  const item=data.pairs[selected];
  const page=Math.floor(tips.indexOf(Number(selected))/100);
  const opts=tips.slice(page*100,page*100+100).map(id=>[String(id),id+" · "+data.pairs[id].record]);
  const groups=Array.from({length:Math.ceil(tips.length/100)},(_,i)=>[String(tips[i*100]),(i*100+1)+"–"+Math.min(tips.length,i*100+100)]);
  return `<h3>${t("按完整运行集合核对取样","Match samples by the full set of runs")}</h3>
    ${bar(tabs("zone",t("分区","Arm"),options(letters,k=>k.toUpperCase()),zone),
    groups.length>1?choose("tip",t("序号范围","Range"),groups,groups[page]?.[0]):"",item?choose("tip",t("Kew 末端","Kew tip"),opts,selected):"")}
    ${item?`<p>${material(lib,item.record)}　${h(item.runs)}<br>Kew 3.0 · ${t("行","row")} ${fmt(item.k3_row)}　Kew 4.0 · ${t("行","row")} ${fmt(item.k4_row)}</p>`:note(t("该区无共同材料。","This arm has no shared sample."))}`;
}
async function screen(lib,p) {
  const [d,k]=await Promise.all([file("screen"),file("kew33")]);
  const node=p.node||(p.study==="37"?"i10-n36051":"i10-n01423"), row=lookup(d.nodes,node);
  const c=k.nodes[node], show37=p.study==="37";
  const keep=+row.working, original=+row.before_working;
  const inTree=show37&&keep?"g37work":original?"g33work":"g31nwork";
  let details="",extra=[],recs=[];
  if (c?.cases.length) {
    const {selected,select}=caseOptions(p,c.cases), q=testOptions(p,selected), test=q.test;
    const item=k.tests[test];
    const sizes=letters.map(key=>metric(key.toUpperCase(),fmt(item[key]))).join("");
    const a=await file("kew34");
    const votes=await file("kew33-detail");
    const primary=["base","a","b"].some(v=>selected[v]===test);
    const old=earlierComparison(d.tests[test],primary);
    const newer=`<h3>${t("同号同叶与各自范围","Matched observations and original coverage")}</h3>
      ${panelRows(panelRecords(item.panels,votes.tests[test].panels,"Kew 4.0","Kew 3.0"))}
      ${panelGuide()}${note(t("G33 用 M 和 N 判定，S 和 E 用于定位取样差异。C 仅作诊断，若与主问题完全同题，按主问题位置另计。","G33 uses M and N for decisions, S and E for sensitivity. C is diagnostic. If identical to a primary test, it also appears in that primary role."))}`;
    if (a.tests[test]&&a.nodes[node]?.includes(test)) {
      recs.push(rec(34,t("看同一四叶如何改向","Inspect matched quartet switches"),{node,test}));
      recs.push(rec(36,t("加入早期版本","Add earlier versions"),{node,test}));
    }
    if (d.grass[node]) recs.push(rec(35,t("检查禾本科取样","Check grass samples"),{node}));
    if (d.hydro.some(v=>v.test===test)) recs.push(rec(38,t("切换 Hydrolea","Swap Hydrolea samples"),{test}));
    details=`<h3>${t("对手与取样分区","Rival and sampling regions")}</h3>${bar(select,q.select)}
      <dl class="j-metrics">${sizes}</dl>${guide()}
      ${show37?old+newer:newer+old}${recs.join("　")}
      ${await arms(lib,p,test)}`;
  } else {
    if (p.opponent||p.test||p.tip||p.zone) invalid(p.test||p.opponent||p.tip||p.zone);
    details=note(t("没有 Kew 3.0 的交叉问题。未进行新增四叶检验，沿用相应旧判。","There is no Kew 3.0 crossing. The earlier decision is retained without a new quartet test."));
  }
  const opening=show37?t("G37 只新收起一枝。它有七项双范围反向，全部依赖同一份 Hydrolea。","G37 contracts just one additional clade. All seven counterresults across both windows depend on a single Hydrolea sample."):
    t("与 Kew 3.0 交叉的 248 个候选中，38 个全部支持，29 个遇到反证，181 个证据不足。","Of 248 candidates crossing Kew 3.0 groups, 38 pass all primary tests, 29 meet counterevidence and 181 are inconclusive.");
  const headingText=show37?t("哪些分支经得住早期版本的检验？","Which clades withstand checks against earlier releases?"):t("同一批取样能重现旧版分歧吗？","Can matched samples reproduce an earlier disagreement?");
  return `${heading("G"+p.study,headingText,tree(inTree,node,"G"+inTree.slice(1,3)+" · "+node))}
    <p>${opening}</p>${bar(tabNodes(Object.keys(k.nodes),node),originLinks(lib,node))}
    <div class="j-feature"><div class="j-kicker">${node}　/　Kew 3.0 · ${screenLabel(row.k3_status)}</div>
      <h3>${show37?format(row.state):format(row.g33)} · ${t("工作层","Working layer")} ${kept(show37?row.working:row.before_working)}</h3>
      <dl class="j-metrics">${metric(t("锚点取样","Anchor tips"),fmt(row.full))}${metric(t("跨版对应","Matched tips"),fmt(row.projected))}
        ${metric(t("对手投影","Rival projections"),fmt(String(c?.cases.length||0)))}
        ${show37?metric(t("双范围反向","Both windows counter"),fmt(row.double)):metric(t("去重问题","Distinct tests"),fmt(String(c?.tests||0)))}</dl>
      ${show37?table([t("阶段","Stage"),t("判读","Decision"),t("锚点工作层","Working anchors")],[["G33",format(row.g33),kept(row.before_working)],["G35",format(row.g35),kept(row.before_working)],["G37",format(row.state),kept(row.working)]])+
        `<p>${t("G37 严格层","G37 strict")} · ${kept(row.strict)}　${t("全登记工作层","All units, working")} · ${kept(row.whole_working)}　${t("全登记严格层","All units, strict")} · ${kept(row.whole_strict)}</p>`:""}
      ${node==="i10-n36051"?rec(38,t("把 18512 换成 18513 会怎样？","What changes when 18513 replaces 18512?")):""}
    </div>
    ${details}
    <p>${rec(31,t("查看更早的取样条件","Earlier sampling conditions"),{node})}　${rec(show37?33:37,show37?t("回查 G33","Check G33"):t("转到 G37","Go to G37"),{node,...(p.test?{test:p.test,opponent:p.opponent}:{})})}</p>
    ${sources([31,33,34,35,36,37,38],[d,prefix(k),...extra])}`;
}

const letters4=["XZ","XY","YZ","U"];
const matrix=(numbers)=>table(["4.0 ↓　3.0 →",...letters4],letters4.map((k,i)=>[k,...numbers.slice(4*i,4*i+4).map(fmt)]));
const lociMenu=(genes,current,loci)=>choose("gene",t("位点","Locus"),genes.map(g=>[g,g+" · "+(!loci[g]?t("缺文件","Missing file"):loci[g].slice(0,4).some(x=>!x)?t("缺区","Arm missing"):t("可测","Usable"))]),current);
function locusLabel(row) {
  return letters.map((v,i)=>v.toUpperCase()+" "+fmt(row[i])).join("　");
}
async function quartet(lib,p) {
  const four=p.study==="36";
  const [d,loci,k]=await Promise.all([file("kew"+p.study),file("kew"+p.study+"-loci"),file("kew33")]);
  const node=whichNode(p,Object.keys(d.nodes),"i10-n20653");
  const tests=d.nodes[node], test=pick(p.test,tests), r=d.tests[test];
  const lead=`${bar(chooseNode(Object.keys(d.nodes),node),choices("test",tests,test))}
    <p>${tree("g31nwork",node)}　${e(unique(r.contexts.filter(v=>v.node===node).flatMap(v=>v.branch)).join(" · "))}</p>`;
  let body;
  if (!four) {
    const a=loci.tests[test], witness=r.first, gene=pick(p.gene,k.genes,witness.gene), item=a[gene];
    body=`${heading("G34",t("同一位点的同四份材料，分组变了吗？","Do the same four leaves switch at the same locus?"))}
      <p>${t("选取 50 道题，把 Kew 4.0 和 3.0 在同一个编号都实见的四叶逐一对照。矩阵按四叶计数，两个方向的支持比例按位点等权。","Across 50 comparisons, pair quartets visible at the same locus in Kew 4.0 and 3.0. The matrix counts quartets. Support proportions weight loci equally.")}</p>
      ${lead}
      <div class="j-feature"><div class="j-kicker">Kew 4.0 · ${format(r.M_left)}　/　Kew 3.0 · ${format(r.M_right)}</div>
      <dl class="j-metrics">${metric(t("可测位点","Usable loci"),fmt(r.usable))}${metric(t("四叶对","Quartets"),fmt(r.choices))}
      ${metric(t("双方已解的改向","Resolved switches"),fmt(r.switched_count))}${metric(t("位点等权改向率","Mean switch rate"),rate(r.switched))}</dl>
      ${matrix(r.counts)}
      ${note(r.M_opposed?t("两版优势方向不同。两种优势方向之间直接改向的四叶有 ","The two robust calls differ. Direct switches between those calls total ")+fmt(r.actual_count)+t(" 个。"," quartets."):t("两版没有同时过线且方向不同。仍可检查不同方向之间的具体切换。","No pair of opposing robust calls. Individual quartets can still switch."))}
      </div>
      <h3>${t("逐位点计数","Counts at one locus")}</h3>
      ${bar(lociMenu(k.genes,gene,a))}<p>${locusLabel(item)}</p>
      ${item.slice(0,4).every(Boolean)?matrix(item.slice(4)):note(t("四区没有同时可见，无法给出四叶方向。","No direction is observable without all four arms."))}
      <h3>${t("本题第一个已解改向实例","First resolved switch for this test")} · ${witness.gene}</h3>
      <p>Kew 4.0 · ${format(witness.left)}　→　Kew 3.0 · ${format(witness.right)}</p>
      ${table([t("分区","Arm"),t("编号","Tip"),t("取样","Sample"),t("运行","Runs")],letters.map(v=>[v.toUpperCase(),e(witness[v]),material(lib,witness.records[v]),e(witness[v+"_run"])]))}
      ${note(t("实例固定在本题首次改向的位点。该方向不一定是两版各自的优势方向。","The example stays on the first switched locus for this question. Its two directions may differ from the aggregate calls."))}
      ${rec(36,t("把当前位点放进四版比较","Compare this locus across releases"),{node,test,gene})}`;
  } else {
    const mode=pick(p.mode,Object.keys(d.modes),"1234"), w=r.windows[mode], meta=d.modes[mode], a=loci.tests[test][mode];
    const first=k.genes.find(g=>a[g]?.[4]);
    const gene=pick(p.gene,k.genes,node==="i10-n20653"&&test==="g33-e951c44c1b2590d269b8"?"5271":first||k.genes[0]);
    const item=a[gene], missing=loci.missing[mode][gene];
    const why=({retained:t("仍有相反方向","Opposed calls retained"),lost:t("不再同时反向","Opposition lost"),not_opposed:t("原本没有双向对立","No prior opposition"),missing:t("无共同四叶","No shared quartet"),new:t("新增相反方向","New opposition")})[w.status];
    body=`${heading("G36",t("纳入早期版本后，分歧还在吗？","What remains after adding earlier releases?"))}
      <p>${t("原先 25 题在 3.0 和 4.0 方向不同。要求 2.1 也能测同一批四叶后，20 题仍相反。四版共同可测的只剩一题。","Among 25 tests with opposed calls in 3.0 and 4.0, 20 remain opposed with 2.1 required. Only one of those 25 is measurable across all four releases.")}</p>
      ${lead}
      ${bar(choose("mode",t("版本组合","Releases"),options(Object.keys(d.modes),key=>d.modes[key].order.join(" + ")+(key.endsWith("x")?t(" · 排除更正名单"," · corrected runs excluded"):"")),mode))}
      <div class="j-feature"><div class="j-kicker">3.0 · ${format(w.M3)}　/　4.0 · ${format(w.M4)}　·　G34</div>
      <h3>${why}</h3><p>${fmt(w.usable)} ${t("个可测位点","usable loci")} · ${fmt(w.choices)} ${t("组共同四叶","shared quartets")}</p>
      ${panelRows(meta.order.map(v=>[v,w.profiles[v]]))}${panelGuide()}</div>
      ${bar(lociMenu(k.genes,gene,a))}
      ${missing?note(t("该位点缺少树文件","Tree file absent at this locus")+" · "+missing.map(h).join(", ")):
        `<p>${locusLabel(item)}</p>${item[4]?table([...meta.order,t("四叶数","Quartets")],item[4].split(",").map(pair=>{
          const [code,n]=pair.split(":");return [...[...code].map(v=>({A:"XZ",B:"XY",C:"YZ",U:"U"})[v]),fmt(n)];
        })):note(t("有树文件，但缺少共同取样区。","Trees are available but at least one arm lacks matched samples."))}`}
      ${note(t("不再相反也可能是一版变成未决。表中按版本从早到晚排列，末两列的次序与 G34 的行列相反。","Losing opposition can mean an inconclusive result in one version. Releases are chronological here. The 3.0 and 4.0 order reverses the G34 matrix axes."))}
      ${rec(34,t("回看当前位点的两版矩阵","See the matrix for this locus"),{node,test,gene})}`;
  }
  return `${body}　${rec(33,t("查看分区与取样","Check the sampling arms"),{node,test})}${guide()}${sources([33,34,36],[prefix(d)])}`;
}

async function grasses(lib,p) {
  const [d,k,g]=await Promise.all([file("screen"),file("kew33"),file("grass")]);
  const node=whichNode(p,Object.keys(d.grass),"i10-n07351"), r=d.grass[node];
  const tests=Object.keys(g.tests).filter(id=>k.tests[id].nodes.includes(node));
  const test=defaultKey(p.test,tests,"g33-ccd787eba5bf46743321");
  const a=g.tests[test], keys=unique(a.map(q=>q.removed).filter(q=>q!=="0"));
  const drop=defaultKey(p.removed,keys,"4039");
  const which=lib.ord.get(+drop), rows=a.filter(q=>q.removed==="0"||q.removed===drop);
  const sides={main:t("作者主处理","Main analysis"),k3:"Kew 3.0",k4:"Kew 4.0"};
  return `${heading("G35",t("撤去一份禾本科取样，方向还能保持吗？","Does a grass comparison survive one sample removal?"))}
    <p>${t("248 个交叉候选中只有 11 个取得可测的补充对照。出现反向的 07643 已在 G33 收起。以下撤样检验用来找出敏感之处，分类沿用 G33。","Only 11 of 248 crossing clades have measurable grass comparisons. Clade 07643, with counterevidence, had already been contracted in G33. These withdrawals diagnose sensitivity. Classification follows G33.")}</p>
    ${bar(chooseNode(Object.keys(d.grass),node),choices("test",tests,test))}
    <p>${tree("g31nwork",node)}　${format(r.state)} · ${fmt(r.observed_slots)} / ${fmt(r.slots)} ${t("个主问题位置可测","primary contexts measured")}</p>
    ${bar(choose("removed",t("撤去取样","Withdraw tip"),options(keys,key=>key+" · "+lib.ord.get(+key).name),drop))}
    <p>${material(lib,which.id)}　${e(which.accession)}</p>
    ${panelRows(rows.map(q=>[(q.scope==="native"?t("原范围","Native"):t("共同","Matched"))+" · "+sides[q.side]+" · "+(q.removed==="0"?t("原值","Original"):t("撤后","Withdrawn")),q]),false)}
    ${note(t("上行是等权均值，下行是任撤一个编号的最低值。共同范围取作者主处理及 Kew 两版都看到的叶和编号。这些研究共用材料。","Each cell gives the mean and the minimum after dropping any one locus. The matched window uses samples and loci shared by the main analysis and both Kew releases. These studies reuse material."))}
    ${guide()}${rec(33,t("核对原对手","Inspect the original comparison"),{node,test})}${sources([33,35],[d,g])}`;
}

async function hydrolea(lib,p) {
  const d=await file("screen"), tests=unique(d.hydro.map(v=>v.test));
  const test=defaultKey(p.test,tests,d.hydro.find(r=>r.result==="one_support").test);
  const rows=d.hydro.filter(r=>r.test===test);
  const key=r=>r.scope+" / "+r.version, mark=pick(p.item,rows.map(key),key(rows.find(r=>r.version==="4.0")));
  const row=rows.find(v=>key(v)===mark), name=v=>v.version.startsWith("z24")?"Z24":"Kew "+v.version;
  const title=r=>(r.scope==="34"?t("两版共同","Two versions"):t("再限 Z24","With Z24"))+" · "+name(r);
  return `${heading("G38",t("用另一份 Hydrolea，反向还会出现吗？","Does the counterresult recur with another Hydrolea sample?"))}
    <p>${t("G37 的七项反向都依赖 18512。早期两版没有 18513 的合格对应。只在两份都能测的较新树上互换时，30 项中 15 项都支持 XZ，14 项都未过线，1 项只有 18513 支持 XZ。","All seven earlier counterresults depend on 18512. Neither early version has a qualified match for 18513. Swapping them in later trees gives 15 paired XZ calls, 14 cases with neither called and one XZ call for 18513 alone.")}</p>
    ${bar(choices("test",tests,test))}
    ${table([t("范围与来源","Scope and source"),t("可测号","Loci"),"18512","18513",t("已解改向率","Switch rate")],rows.map(r=>[href(ref(38,{test,item:key(r)}),title(r),"j-tree"),fmt(r.usable),format(r.vote_18512),format(r.vote_18513),rate(r.switch,3)]))}
    ${bar(choose("item",t("查看细节","Details"),rows.map(r=>[key(r),title(r)]),mark))}
    ${table([t("材料","Sample"),t("方向","Call"),"XZ",t("XZ 下界","XZ min"),"XY",t("XY 下界","XY min"),"YZ","U"],["18512","18513"].map(id=>[material(lib,lib.ord.get(+id).id),format(row["vote_"+id]),...["xz","low_xz","xy","low_xy","yz","u"].map(v=>rating(row[v+"_"+id]))]))}
    <h3>${t("位点等权的两份材料方向","Paired directions with equal locus weights")}</h3>
    ${table(["18512 ↓　18513 →",...letters4],letters4.map(k=>[k,...letters4.map(v=>rate(row["mean_"+k.toLowerCase()+"_"+v.toLowerCase()],4))]))}
    ${note(t("每次只换 Z 侧取样，保持 X、Y、D 不变。不同版本共享大量编号和材料。这项诊断无法补齐早期版本的缺测。","Only the Z sample changes. X, Y and D remain fixed. Versions share many loci and samples. These checks cannot fill missing observations in the earlier releases."))}
    ${rec(37,t("查看原先收起的分支","Inspect the original contraction"),{node:"i10-n36051",test})}${guide()}${sources([37,38],[d])}`;
}

async function sapindaceae(lib,p) {
  const d=await file("g30"), cases=d.cases;
  const node=whichNode(p,unique(cases.map(c=>c.node)),"i10-n12952");
  const rows=cases.filter(c=>c.node===node), id=pick(p.item,rows.map(c=>c.id)), r=rows.find(c=>c.id===id);
  const drop=defaultKey(p.removed,r.withdrawals.map(v=>String(v.tip)),"10990");
  const altered=r.withdrawals.find(q=>String(q.tip)===drop), m=d.tips[drop];
  const mode=pick(p.weight,["row","quartet"]);
  const menu={raw:t("原始作者行","Original rows"),lt10:t("收缩处理","Contracted"),astral:"ASTRAL",raxml:"RAxML",kew:"Kew",z24:"Z24",kew_paired:t("Kew 共同","Kew paired"),z24_paired:t("Z24 共同","Z24 paired")};
  const panel=r=>[fmt(r.usable),format(r.direction),rate(r.xz),rate(r.xz_low),rate(r.xy),rate(r.yz),rate(r.unresolved)];
  const head=[t("可测","Usable"),t("方向","Call"),"XZ",t("XZ 下界","XZ min"),"XY","YZ","U"];
  return `${heading("G30",t("四项比较为什么依赖同一份取样？","Why do four comparisons rely on the same sample?"))}
    <p>${t("无患子科四项主比较都使用同一批 25 行。每项的候选独有侧都只有一份 10990。撤去后四项全部失测。","All four Sapindaceae contrasts reuse the same 25 rows. Tip 10990 is the only candidate-only sample in each. Removing it makes every test unmeasurable.")}</p>
    ${bar(chooseNode(unique(cases.map(c=>c.node)),node),choose("item",t("发表对手","Published rival"),rows.map(c=>[c.id,c.branch]),id))}
    ${bar(tabs("weight",t("权重","Weights"),[["row",t("各行等权","Rows weighted equally")],["quartet",t("四叶等权","Quartets weighted equally")]],mode))}
    ${table([t("来源","Source"),...head],Object.entries(menu).map(([k,title])=>[title,...panel(r.weights[k][mode])]))}
    ${note(t("汇总树各自只有一棵。四叶等权得到的票不能当作多棵树的独立重复。下方固定为原始作者行等权。","Each summary tree is a single tree. Weighting quartets equally does not create replicate trees. Below, the original author rows have equal weight."))}
    ${bar(choose("removed",t("撤去材料","Drop sample"),r.withdrawals.map(v=>[String(v.tip),v.tip+" · "+d.tips[v.tip].label.replaceAll("_"," ")]),drop))}
    <p>${material(lib,m.record)}　${t("所在分区","Arm")} ${h(altered.side.toUpperCase())}</p>
    ${table([t("作者原行","Original rows"),...head],[[t("撤前","Before"),...panel(r.weights.raw.row)],[t("撤后","After"),...panel(altered)]])}
    ${guide()}${rec(31,t("沿同一分支检查更宽的取样","Widen this sampling window"),{node})}
    ${sources([30,31],[prefix(d,"study/g30/")])}`;
}

export async function content(lib,p) {
  const studies={"27":history,"28":history,"30":sapindaceae,"31":history,"33":screen,"34":quartet,"35":grasses,"36":quartet,"37":screen,"38":hydrolea};
  const key=pick(p.study,Object.keys(studies),"37");
  return `<article class="j-paper"><div class="j-sub">${names().map(([id,k])=>href(ref(id),"G"+id+" · "+k,key===id?"active":"")).join("")}</div>
    ${await studies[key](lib,{...p,study:key})}</article>`;
}
