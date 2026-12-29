/** Query the fixed G37 working layer. All integer calculations use exact decimal strings. */
import {file,h,t,textLink,unique} from "./lib.js";
import {bar,choose,fmt,heading,href,material,metric,note,pick,rate,rec,ref,sourceList,table,tabs,tree} from "./journal.js";

const node=n=>tree("g37work",n,n.slice(-5));
const D=(title,body)=>`<details><summary>${title}</summary>${body}</details>`;
const metrics=(...args)=>`<dl class="j-metrics">${args.map(x=>metric(...x)).join("")}</dl>`;
const exact=(s,name=t("精确整数","Exact integer"))=>s.length<24?fmt(s):D(`${name} · ${s[0]}.${s.slice(1,8)}… × 10<sup>${s.length-1}</sup>`,`<p class="j-number">${h(s)}</p>`);
const boundary=()=>note(t("固定 G37 工作层与 G28 登记块。这里只数可行的成员赋值，不数树的细化或演化历史。赋值多表示留下的可能性多，不能当作生物学支持度或概率。",
  "The G37 working layer and G28 blocks are fixed. Counts cover feasible memberships. Tree refinements and evolutionary histories are outside this count. More assignments mean more possibilities, without implying biological support or probability."));
const choosePlan=(d,id)=>choose("plan",t("方案号与七处选择","Plan and seven choices"),d.plans.map(v=>[v.plan,"#"+v.plan+" · "+v.choices+" · "+t("撤 ","drop ")+v.cost]),id);
const keyTitle=()=>t("I 纳入，O 排除。七位按 G100 的 0 至 6 排列，最后两位属于同一块。","I includes and O excludes. The seven positions use G100 indices 0–6. The last two share one block.");
const choices=d=>d.effects.filter(v=>v.family==="pooled"&&v.choice==="I");
const act=a=>a==="in"?t("纳入","Include"):t("排除","Exclude");
const blockName=(d,b)=>d.units.filter(r=>r.block===b).flatMap(r=>r.records.split(",")).join(", ");
const opt=(d,b)=>d.units.find(r=>r.block===b).records;
const links=(lib,records)=>records.split(",").map(k=>material(lib,k)).join("<br>");
const planRef=(v,index)=>href(ref(100,{plan:v.plan,index}),"#"+v.plan+" · "+v.choices,"j-tree");
export function clear(key){return key==="kind"?["plan"]:key==="pair"?["a","b"]:[];}

function release(lib,d,p){
  const kinds=[["demand",t("要求","Demand")],["record",t("记录","Record")],["unit",t("登记单位","Unit")]];
  const kind=pick(p.kind,kinds.map(x=>x[0])),opts=d.options.filter(v=>v.kind===kind);
  const id=pick(p.plan,opts.map(v=>v.plan)),x=opts.find(v=>v.plan===id),single=kind==="demand";
  const demand=v=>{
    const [n,b,a]=v.split("/"),w=d.witnesses.find(r=>r.term===v);
    return [node(n),act(a),href(ref(103,{block:b}),b,"j-tree"),links(lib,w.records)];
  };
  const rows=single?x.dropped.split(",").map(demand):x.released.split(",").map(code=>{
    const v=d.units.find(y=>kind==="record"?y.records===code:y.unit===code);
    return [links(lib,v.records),h(v.unit),href(ref(103,{block:v.block}),v.block,"j-tree")];
  });
  return heading("G88",t("要解除冲突，需停用哪些判读？","Which calls must be suspended?"))+
    `<p>${t("六个处理合并去重后有 47,356 条要求。51 条涉及 50 对冲突。按要求撤项与停用一份记录的全部直接判读，代价不同。","Pooling six treatments leaves 47,356 distinct demands. Fifty conflicts involve 51 demands. Dropping individual demands has a different cost from suspending every direct call from a record.")}</p>`+
    table([t("口径","Scope"),t("包含极小方案","Inclusion-minimal sets"),t("最小代价","Minimum cost"),t("达到最小","At minimum")],
      d.summary.map((v,i)=>[kinds[i][1],fmt(v.minimal),fmt(v.minimum),fmt(v.solutions)]))+
    note(t("包含极小表示不能再少撤其中任何一项。它允许别的方案撤得更少。","Each dropped item is necessary within an inclusion-minimal set. Another set may still drop fewer items."))+
    bar(tabs("kind",t("范围","Scope"),kinds,kind),single?choosePlan(d,id):"")+
    metrics([t("停用对象","Items suspended"),fmt(x.cost)],[t("失去要求","Demands lost"),fmt(x.dropped.split(",").length)],[t("其中原无冲突","Originally conflict-free"),fmt(x.off_graph)],[t("成员唯一的组","Fixed groups"),fmt(x.unique)])+
    (single?note(keyTitle()):note(t("仍保留树上的记录，停用的是直接判读。另有材料触发的要求继续保留。27 个原先唯一的组各出现 16 种成员选择。","Records stay on the tree. A demand survives if any active record still triggers it. Each of 27 previously fixed groups now has 16 membership options.")))+
    table(single?[t("节点","Node"),t("撤去要求","Dropped demand"),t("块","Block"),t("直接来源","Direct records")]:[t("记录","Record"),t("登记单位","Unit"),t("块","Block")],rows)+
    (single?rec(100,t("比较这份方案的整层赋值数","Compare full assignments for this plan"),{plan:id}):rec(91,t("检验 27 组能否共存","Check the 27 groups together")));
}

function joint(lib,d,p){
  const code=v=>v.node+"/"+v.other;
  const id=pick(p.pair,d.pairs.map(code)),r=d.pairs.find(v=>code(v)===id);
  const bits=d.patterns.filter(v=>v.option==="0").sort((v,w)=>Number(v.bit)-Number(w.bit));
  const names=Array.from({length:16},(_,i)=>[String(i),i+" · "+(bits.filter((v,j)=>i&(1<<j)).map(v=>v.record.slice(3)).join(" + ")||t("都不取","None"))]);
  const masks=names.map(x=>x[0]),a=pick(p.a,masks,"1"),b=pick(p.b,masks,"0");
  const value=r.counts.split(",")[16*Number(a)+Number(b)];
  const index=n=>Number(d.nodes.find(v=>v.node===n).index);
  const weights=d.blocks.map(v=>{
    const patterns=d.patterns.filter(k=>k.block===v.block);
    if(!patterns.length)return v.options;
    const i=index(r.node),j=index(r.other);
    return String(patterns.reduce((sum,k)=>sum+(Number(k.bits[i])===((a>>k.bit)&1)&&Number(k.bits[j])===((b>>k.bit)&1)?Number(k.positions):0),0));
  });
  const expanded=weights.reduce((x,y)=>x*BigInt(y),1n).toString();
  const factors=d.blocks.map((v,j)=>[material(lib,v.record),fmt(weights[j])]);
  return heading("G91",t("两个目标能同时这样取吗？","Can these two choices coexist?"))+
    `<p>${t("停用六份记录的直接判读后，27 个目标各有 16 种选择。同一单位只能沿祖先链出现。四个单位各有 27 个最深位置及全部不取一种，故共有 28⁴ 种联合配置。","With six records suspended, each of 27 targets has 16 options. Each unit follows one ancestral chain. Its 27 deepest positions plus absence yield 28⁴ configurations across four units.")}</p>`+
    metrics([t("联合配置","Joint configurations"),fmt(d.joint[0].joint)],[t("本对可行","Feasible pairs"),fmt(r.possible)," / 256"])+
    bar(choose("pair",t("目标对","Target pair"),d.pairs.map(v=>[code(v),v.node.slice(-5)+" + "+v.other.slice(-5)]),id),
      choose("a",r.node.slice(-5),names,a),choose("b",r.other.slice(-5),names,b))+
    `<div class="j-answer">${node(r.node)} · ${a}　${node(r.other)} · ${b}<h3>${value==="0"?t("无法同时实现","Incompatible"):t("可同时实现","Compatible")}</h3>
    ${metrics([t("G91 配置","G91 configurations"),fmt(value)],[t("G94 延伸","G94 extensions"),fmt(expanded)])}
    <p class="j-number">G94 · ${weights.map((v,i)=>i?"<span style='white-space:nowrap'>× "+v+"</span>":v).join(" ")}</p>
    ${t("G91 只计 27 个目标。G94 扩到五个块的 2,364 个变量。选择器中编号为 tbm 之后的六位数。","G91 covers 27 targets. G94 extends them to 2,364 variables in five blocks. Selectors show the six digits after tbm.")}</div>`+
    table([t("可选记录","Optional record"),r.node.slice(-5),r.other.slice(-5)],bits.map((v,i)=>[material(lib,v.record),...[a,b].map(k=>k&(1<<i)?t("取","In"):t("不取","Out"))]))+
    D(t("分解 G94 的五个乘数","The five G94 factors"),table([t("记录","Record"),t("匹配位置数","Matching positions")],factors))+
    note(t("每一对都只有 81 种可行组合。祖先不取时子目标不能取，分开的两支不能同时取同一单位。","Every pair admits 81 combinations. A child requires its ancestors, and separate branches cannot both take the same unit."))+
    rec(94,t("看新增的 2,364 个变量","Explore 2,364 newly optional variables"));
}

function expanded(lib,d,p){
  const r=d.expanded[0],ids=unique(d.boundary.map(v=>v.node)),id=pick(p.target,ids,"i10-n34119");
  const rows=d.boundary.filter(v=>v.node===id);
  return heading("G94",t("哪些新增选择会牵动其他块？","Which choices constrain other blocks?"))+
    `<p>${t("与只撤最少要求相比，停用六份记录后有 2,364 个变量从固定变为可选。只看这五个块，每个块取一个最深位置或全部不取。","Compared with dropping the fewest demands, suspending six records frees 2,364 variables. Within this projection, each of five blocks can take one deepest position or none.")}</p>`+
    metrics([t("目标","Targets"),fmt(r.nodes)],[t("投影配置","Projected configurations"),fmt(r.joint)],[t("跨块要求","Cross-block requirements"),fmt(r.cross)])+
    table([t("记录","Record"),t("新增可选","Newly optional"),t("原强制入","Previously required"),t("可取位置","Positions")],
      d.blocks.map(v=>[material(lib,v.record),fmt(v.variables),fmt(v.original_in),fmt(v.options)]))+
    note(t("相乘只适用于这 2,364 个变量的投影。其余变量的不同延伸合并计算。118 条跨块要求涉及投影外的 30 个块。","Multiplication applies within this projection. Extensions into other variables are counted together. The 118 cross-block requirements reach 30 other blocks."))+
    bar(choose("target",t("查看跨块约束的起点","Source of a cross-block requirement"),ids.map(n=>[n,n.slice(-5)]),id))+
    table([t("选中目标","Chosen target"),t("选中记录","Chosen record"),t("还需在该处纳入","Also required here"),t("所需块","Required block")],
      rows.map(v=>[node(v.node),material(lib,opt(d,v.block)),node(v.other_node),h(v.other_block)]))+
    D(t("G91 每种配置有几种延伸？","How many extensions per G91 configuration?"),
      table([t("延伸数","Extensions"),t("配置数","Configurations")],d.histogram.map(v=>[fmt(v.extensions),fmt(v.configurations)])))+
    rec(97,t("把投影外的变量也计入","Include all remaining variables"));
}

function full(lib,d,p){
  const modes=[["record",t("停用最少记录","Fewest records")],["demand",t("停用最少要求","Fewest demands")],["prior",t("原共同暂缓","Prior deferral")]];
  const mode=pick(p.mode,modes.map(x=>x[0])),r=d.full.find(v=>v.mode===mode);
  return heading("G97",t("整层有多少种成员赋值？","How many full assignments remain?"))+
    bar(tabs("mode",t("条件","Condition"),modes,mode))+
    metrics([t("总变量","Variables"),fmt(r.variables)],[t("仍可选","Free"),fmt(r.free)],[t("独立分量","Components"),fmt(r.components)])+
    `<div class="j-answer">${exact(r.assignments,t("可行赋值","Feasible assignments"))}${exact(r.independent,t("忽略阶段限制的上界","Upper bound without stage rules"))}</div>`+
    note(t("同块的最深位置决定祖先值。选择晚阶段时必须满足早阶段。只在没有共用阶段条件的分量间相乘。这三种方案的解集可能重叠，不能相加。","A block’s deepest position determines its ancestor values. Later stages require earlier stages. Products apply across components without shared stage constraints. The three solution sets may overlap and cannot be added."))+
    (mode==="record"?`<h3>${t("原 27 处的组合","Original 27-target configuration")}</h3>`+
      exact(r.prior_projection,t("此配置的全层延伸","Full extensions of this configuration"))+
      note(t("00037 取四份，另 26 处全不取。该组合的延伸数最大，占此条件下整层赋值数约 78.2047%。","All four units enter 00037 and none enter the other 26 targets. This configuration has the most extensions, about 78.2047% of assignments in this setting."))+
      table([t("记录","Record"),t("匹配位置","Matching positions"),t("无需额外条件","No extra conditions"),t("其他组合最多","Best alternative")],
        d.dominance.map(v=>[material(lib,opt(d,v.block)),fmt(v.positions),fmt(v.neutral),fmt(v.strongest_other)])):"")+
    boundary()+rec(100,t("比较全部 96 份方案","Compare all 96 plans"));
}

function ratio(rows){
  const [a,b]=rows.map(v=>BigInt(v.assignments));
  let x=a,y=b;
  while(y)[x,y]=[y,x%y];
  const q=(a/x).toString()+" / "+(b/x).toString();
  const title=t("纳入与排除的赋值数之比","Assignment ratio for inclusion vs exclusion");
  return q.length<32?note(title+" · "+q):D(title,`<p class="j-number">${q}</p>`);
}

function pooled(lib,d,p){
  const id=pick(p.plan,d.plans.map(x=>x.plan)),r=d.plans.find(v=>v.plan===id);
  const list=choices(d),index=pick(p.index,list.map(v=>v.index)),x=list.find(v=>v.index===index);
  const other=r.choices.slice(0,+index)+r.choices.slice(+index+1);
  const pair=d.neighbors.find(v=>v.index===index&&v.other===other);
  const title=v=>"#"+v.plan+" · "+v.choices;
  const rows=pair?[pair.plan_in,pair.plan_out].map(k=>d.plans.find(v=>v.plan===k)):[r];
  const first=v=>v.plan===id?h(title(v)):planRef(v,index);
  const stat=d.effects.filter(v=>v.family==="pooled"&&v.index===index);
  return heading("G100",t("只换一处取舍，会多出多少可能？","What changes with one decision?"))+
    `<p>${t("方案 0 只撤七项，按可行赋值数排第二。改为纳入 00496 的 tbm002004，方案 1 撤九项，赋值数为前者的 9/5。","Plan 0 drops seven demands and ranks second by assignment count. Including tbm002004 at 00496 leads to plan 1, which drops nine demands and has 9/5 as many assignments.")}</p>`+
    bar(choosePlan(d,id),choose("index",t("改变哪一位","Position to change"),list.map(v=>[v.index,v.index+" · "+v.node.slice(-5)+" · "+d.witnesses.find(y=>y.term===v.node+"/"+v.block+"/in").records]),index))+
    note(keyTitle())+
    metrics([t("当前名次","Current rank"),fmt(r.rank)," / 96"],[t("撤项数","Dropped"),fmt(r.cost)],[t("仍可选","Free"),fmt(r.open)])+
    `<p>${node(x.node)}　${links(lib,blockName(d,x.block))}</p>`+
    table([t("方案","Plan"),t("本位","Here"),t("撤项数","Dropped"),t("名次","Rank"),t("六面分别极大","Maximal in each panel")],
      rows.map(v=>[first(v),v.choices[index],fmt(v.cost),fmt(v.rank),v.six?h(v.six):t("否","No")]))+
    rows.map(v=>exact(v.assignments,title(v))).join("")+
    (pair?ratio(rows)+note(t("固定的另六位","Other six held fixed")+" · "+other):
      note(t("没有只改此位的另一方案。最后两位共用同一块，不能同时纳入两个分支。","No other plan flips only this position. The last two share a block and cannot both include it.")))+
    rec(103,t("查看这块的实际位置和乘数","Inspect this block’s positions and factors"),{block:x.block})+
    rec(88,t("查看本方案撤了哪些要求","Inspect dropped demands"),{kind:"demand",plan:id})+
    `<h3>${t("本位在全部方案中","This position across all plans")}</h3>`+
    stat.map(v=>exact(v.assignments,v.choice+" · "+v.count+t(" 份方案"," plans"))).join("")+
    `<h3>${t("哪些方案可以相加？","Which counts can be added?")}</h3>`+
    note(t("每份方案保留的相容要求都不能再增加。任意两份合并都会冲突，4,560 对均有见证。因此这些方案的赋值集合互斥。总和只覆盖满足某个极大集的赋值。并列时按严格更大的份数加一排名。","Each compatible set is maximal. Every pair conflicts when merged, with witnesses for all 4,560 pairs. The disjoint sum covers only assignments satisfying a maximal set. Rank is one plus the number of strictly larger counts."))+
    d.pooled.map(v=>exact(v.assignments,({pooled:t("全部极大方案","All maximal plans"),each:t("六面分别极大","Maximal in each panel"),other:t("其余方案","Remaining plans")})[v.family]+" · "+v.plans)).join("")+
    boundary();
}

function factors(lib,d,p){
  const blocks=unique(d.factors.map(v=>v.block));
  const b=pick(p.block,blocks,blocks[2]),rows=d.factors.filter(v=>v.block===b);
  const entries=d.positions.filter(v=>v.block===b),omitted=entries.filter(v=>!v.choice);
  const names=["K","P","Q"];
  return heading("G103",t("位置数为什么有时不能直接相乘？","When do position counts need adjustment?"))+
    `<p>${t("五个二选一、一个三选一，覆盖全部 96 个方案。每块选一个乘数，六项相乘得到整层赋值数。只有 tbm008235 这一项已经计入其余非冲突块的赋值。","Five binary choices and one three-way choice cover all 96 plans. Multiply one factor from each of six blocks. The factor for tbm008235 already accounts for all remaining blocks.")}</p>`+
    bar(choose("block",t("位次与记录","Positions and records"),blocks.map(k=>[k,d.factors.find(v=>v.block===k).indices+" · "+(k===blocks[5]?t("四份兰科记录","Four orchid records"):opt(d,k))]),b))+
    `<p>${links(lib,blockName(d,b))}<br><code class="j-number">${h(b)}</code></p>`+
    note(keyTitle())+
    table([t("选择","Choice"),t("位置","Positions"),t("有阶段限制","Guarded"),t("乘数","Factor")],
      rows.map(v=>[v.choice,fmt(v.positions),fmt(v.guarded),v.includes_rest==="1"?(v.choice==="I"?"K":"97K + P + Q"):fmt(v.factor)]))+
    rows.map(v=>(v.includes_rest==="1"?exact(v.factor,v.choice+" · "+t("完整乘数","Full factor")):"")+
      D(v.choice+" · "+t("最深入选目标","Deepest included target")+" ("+v.positions+")",
        `<p>${entries.filter(w=>w.choice===v.choice).map(w=>node(w.owner)+(w.requires?" *":"")).join("　")}</p>`)).join("")+
    D(t("共同条件下可行、极大方案未采用","Allowed under common constraints but unused in maximal plans")+" ("+omitted.length+")",
      `<p>${omitted.map(v=>node(v.owner)).join("　")}</p>`)+
    (b===blocks[5]?note(t("08258 与 08415 位于不同分支。四个登记单位在这个框架内绑定，不能同时进入两支。","08258 and 08415 occupy different branches. The four units are bound in this framework and cannot enter both branches."))+rec(106,t("换一份兰科材料检验","Compare orchid samples")):"")+
    `<h3>${t("为什么 99 个位置不等价","Why the 99 positions differ")}</h3>`+
    note(t("tbm008235 排除时有 97 个位置允许其余块照常取值，每个配 K 种。另两个带星号的位置需先满足下列条件，各只剩 P 或 Q 种。星号表示登记阶段的前提，不表示时间顺序。","For exclusion of tbm008235, 97 positions each allow K assignments of the remaining blocks. Two starred positions also require the earlier blocks below and allow P or Q assignments. Stage order expresses a constraint, not chronology."))+
    table([t("余数","Count"),t("目标","Target"),t("先决记录","Prerequisite records")],
      d.guards.map((v,i)=>[names[i+1],node(v.node),links(lib,blockName(d,v.early))]))+
    d.other.map((v,i)=>exact(v.assignments,names[i])).join("")+
    boundary()+rec(100,t("比较该位的两个方案","Compare two plans at this index"),{plan:"0",index:rows[0].indices.split(",")[0]});
}

function orchid(lib,d,p){
  const panels=["z24-loci","z24-retained","z24-contracted","z24-raw"],panel=pick(p.panel,panels);
  const n=pick(p.node,["i10-n08415","i10-n08258"]);
  const selected=v=>v.panel===panel&&v.node===n;
  const changes=d.changes.filter(selected),profiles=d.profiles.filter(selected);
  const calls=r=>["I","left","right"].map(k=>r[k]||"·").join(" ");
  const min=v=>`<span title="${h(v)}">${rate(v,4)}</span>`;
  const name=m=>material(lib,m);
  const native=profiles.filter(r=>r.window==="native");
  const matched=profiles.filter(r=>r.record==="tbm008561"&&r.window!=="native");
  return heading("G106",t("换掉待测兰科材料，哪一票会改变？","Does changing the orchid alter a vote?"))+
    `<p>${t("四个种有四个样本登记，来自三个项目。保持同一棵树、同一核编号和同一组参照，只替换 tbm008561。四种处理、两个节点、三份替换材料共 24 对，三票组合的变化全为零。","Four species have four sample registrations across three projects. Replace tbm008561 while holding the tree, locus and references fixed. Across four treatments, two nodes and three alternatives, all 24 comparisons preserve every observed vote triple.")}</p>`+
    bar(tabs("node",t("节点","Node"),["i10-n08415","i10-n08258"].map(k=>[k,k.slice(-5)]),n),choose("panel",t("处理","Treatment"),panels,panel))+
    `<h3>${t("各自可测范围","Each sample’s coverage")}</h3>`+
    table([t("记录","Record"),t("编号数","Loci"),"I · Oₗ · Oᵣ",t("联合","Joint")],native.map(v=>[name(v.record),fmt(v.n),calls(v),v.joint||"·"]))+
    `<h3>${t("同号同参照换样","Matched swaps")}</h3>`+
    table([t("与 tbm008561 比较","Compared with tbm008561"),t("编号数","Loci"),t("同参照次数","Contexts"),t("改变","Changed"),"I · Oₗ · Oᵣ",t("联合","Joint")],
      matched.map(r=>[r.peer?name(r.peer):t("四份同时可测","All four observable"),fmt(r.n),fmt(r.observations),
        fmt(changes.find(v=>v.window===r.window&&(!r.peer||r.peer===v.peer)).changed),calls(r),r.joint||"·"]))+
    note(t("前表各用自己的编号。后表中各行换样前后的判读完全相同。点表示未过线。I 的 B、C 要求纳入，左右 O 的 C 要求排除。三个方向分别过线仍可能没有同五叶联合多数。",
      "The first table uses each sample’s loci. In each matched row the calls agree before and after the swap. A dot means no call. B or C in I requires inclusion. C in either O test requires exclusion. Three marginal calls can coexist without a joint majority on the same five leaves."))+
    D(t("查看共同范围的下界","Matched lower bounds"),table([t("范围","Scope"),t("偶 / 奇","Even / odd"),"I · B","I · C","Oₗ · C","Oᵣ · C","BCC","CCC"],
      matched.map(v=>[v.peer||t("四份","All four"),v.n0+" / "+v.n1,...["I_B","I_C","left_C","right_C","joint_BCC","joint_CCC"].map(k=>min(v[k]))]))+
      note(t("每个编号等权，未解留在分母。全体与原序奇偶两半任撤一号，最低均值须严格超过 50%。","Loci have equal weight, including unresolved votes in each denominator. The minimum after any single removal overall and in both parity halves must exceed 50%.")))+
    `<h3>${t("哪些证据在重复使用？","Which evidence is reused?")}</h3>`+
    `<p>${node(n)}　${d.arms.filter(v=>v.node===n).map(v=>v.arm+" · "+v.tips).join("　")}</p>`+
    note(t("左侧 L 与姊妹侧 C 各只有一份参照，换样无法消除复用。四种处理都来自 Z24。其他种只能检验整块绑定的条件，不能替 Neottia 作独立重复。","L and sister arm C each have only one reference. All treatments reuse Z24 data. Other species test the grouping assumption and cannot replicate a Neottia sample."))+
    table([t("记录","Record"),"ENA","BioSample","BioProject"],d.materials.map(v=>[name(v.record),textLink("https://www.ebi.ac.uk/ena/browser/view/"+v.accession,v.accession),
      textLink("https://www.ebi.ac.uk/ena/browser/view/"+v.sample,v.biosample),textLink("https://www.ebi.ac.uk/ena/browser/view/"+v.project,v.project)]))+
    `<h3>${t("固定共同要求，只换冲突项的直接来源","Vary only direct sources of conflicting demands")}</h3>`+
    table([t("保留记录","Kept records"),"08258","08415",t("要求数","Demands"),t("相容方案","Compatible choices")],d.conditions.map(v=>[v.kept.split(",").join("<br>"),v.at_08258,v.at_08415,fmt(v.terms),v.compatible||t("冲突","Conflict")]))+
    note(t("节点栏的 IO 表示同处兼有纳入和排除。末栏的 OO 表示两个节点都排除。表中只改变相撞要求的直接证据，不能据此决定删除哪份材料。","IO in a node column means opposing calls there. OO in the last column excludes the block at both nodes. This intervention on conflicting calls cannot justify removing a sample."))+
    rec(103,t("返回同块两处的取舍","Review both choices for this block"),{block:d.factors.find(v=>v.indices==="5,6").block});
}

export async function content(lib,p){
  const d=await file("plans");
  const pages=[["88",t("停用代价","Suspensions"),release],["91",t("目标配对","Target pairs"),joint],
    ["94",t("跨块要求","Dependencies"),expanded],["97",t("整层计数","Full counts"),full],
    ["100",t("方案对比","Plan comparison"),pooled],["103",t("位置限制","Positions"),factors],
    ["106",t("兰科换样","Orchid swaps"),orchid]];
  const id=pick(p.study,pages.map(v=>v[0]),"88");
  const nav=pages.map(([k,title])=>href(ref(k),"G"+k+" · "+title,id===k?"active":"")).join("");
  return `<article class="j-paper"><div class="j-sub">${nav}</div>${pages.find(x=>x[0]===id)[2](lib,d,p)}${sourceList(pages.map(x=>x[0]),[d])}</article>`;
}
