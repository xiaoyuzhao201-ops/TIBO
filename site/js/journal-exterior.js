/** G76 and G79 share one layer selector. All fractions are archived ratios. */
import {file,h,t} from "./lib.js";
import {bar,choose,fmt,heading,label,material,metric,note,pick,rate,rec,sourceList,table,tabs,tree} from "./journal.js";

const focus=r=>r.node+"/"+r.record;
const call=s=>({no_registration:t("无登记","No registration"),unobserved:t("无实测","No observations"),
  insufficient:t("半边不足","Too few loci"),unresolved:t("未过线","No call")})[s]||h(s);
const windowName=k=>({closest:t("最近可测","Closest observed"),second:t("次近可测","Second closest"),
  farthest:t("最远可测","Farthest observed"),leaf:t("全域叶等权","All leaves equally"),
  equal:t("全域层等权","All layers equally")})[k];
const percent=s=>s==null?"—":`<span title="${h(s)}">${rate(s,4)}</span>`;
const lower=(r,p)=>[fmt(r[p+"n"]),fmt(r[p+"n0"])+" / "+fmt(r[p+"n1"]),
  call(r[p+"K"]),percent(r[p+"K_C"]),call(r[p+"Z"]),percent(r[p+"Z_C"])];
const bounds=(version,panel,rows)=>table([t("范围","Scope"),t("编号","Loci"),t("偶 / 奇","Even / odd"),
  "Kew "+version,t("C 下界","Min C"),label(panel),t("C 下界","Min C")],rows);
const rules=()=>note(t("C 指待测叶与父组外配对，在排除题 O 中要求排除。各编号等权，未解票计入分母。全体和奇偶两半分别任撤一号，最低均值严格超过 50% 才通过。未过线不能据此要求纳入。",
  "C pairs the focal leaf with the exterior and supports exclusion in test O. Loci have equal weight and unresolved quartets count in the denominator. The minimum after any one removal overall and in each parity half must exceed 50%. No call does not support inclusion."));

export function clearExterior(key){
  return key==="version"?["target","step"]:key==="target"?["step"]:[];
}

export async function exterior(lib,conflicts,p){
  const data=await file("exteriors"),weighted=p.study==="79";
  if(p.study==="85")return graph85(lib,p,data);
  const version=pick(p.version,["2.1","1.1"]),panels=["z24-loci","z24-contracted","z24-retained","z24-raw"];
  const panel=pick(p.panel,panels);
  if(p.study==="82")return five(lib,conflicts,p,data,version,panel,panels);
  const choices=data.distance.filter(r=>r.version===version&&r.panel===panel);
  const target=pick(p.target,choices.map(focus),version==="2.1"?"i10-n08258/tbm008235":"i10-n08258/tbm000017");
  const same=r=>r.panel===panel&&r.version===version&&focus(r)===target;
  const distance=choices.find(same),weight=data.weight.find(same),layers=data.layers.filter(same);
  const step=pick(p.step,layers.map(r=>r.step),weighted?distance.first_C:"1");
  const layer=layers.find(r=>r.step===step),equal=data.equal.find(r=>same(r)&&r.step===step);
  const controls=bar(tabs("version",t("旧版","Release"),["2.1","1.1"].map(k=>[k,"Kew "+k]),version),
    choose("panel",t("处理","Treatment"),panels,panel),
    choose("target",t("可测节点与记录","Measurable node and record"),choices.map(r=>[focus(r),
      r.node.slice(-5)+" · "+r.record+" · "+conflicts.materials[r.record].scientific_name]),target),
    choose("step",t("外侧层 · 累计登记","Layer · registered so far"),layers.map(r=>[r.step,r.step+" · "+fmt(r.cumulative)]),step));
  const intro=weighted?
    t("让每号的各个可测层等权，取全域仍有 56 项全部两版判 C。逐层加入时，48 格只在按叶等权时两版通过，35 格只在按层等权时两版通过。",
      "All 56 comparisons still give C in both trees with equal weight per observed layer over the full exterior. Along the way, 48 steps pass in both trees only with equal leaf weights and 35 only with equal layer weights."):
    t("最近一层有足够编号，Kew 2.1 的 12 项却没有一项和 Z24 同时判 C。四种处理都如此。Kew 1.1 前两层无登记，到第 3 层两项才可测。",
      "At the nearest layer all 12 Kew 2.1 comparisons have enough loci, yet none gives C in both trees under any Z24 treatment. Both Kew 1.1 comparisons lack registered leaves in the first two layers and become measurable at layer 3.");
  const leaf=t("累计 · 叶等权","Cumulative · leaves"),balanced=t("累计 · 层等权","Cumulative · layers");
  const rows=weighted?[[leaf,...lower(layer,"near_")],[balanced,...lower(equal,"")]]:
    [[t("仅此层","This layer"),...lower(layer,"shell_")],[leaf,...lower(layer,"near_")],
      [t("同号 · 用全域份额","Same loci · full shares"),...lower(layer,"scope_")]];
  return `${heading("G"+p.study,weighted?t("大层的样本多，是否左右了排除要求？","Do larger layers drive exclusion?"):
    t("外侧只取最近一层，还能排除吗？","Does exclusion hold with just the nearest layer?"))}
    <p>${intro}</p>${controls}
    <p>${tree("g37work",distance.node)}　${material(lib,distance.record)}　${h(conflicts.materials[distance.record].accession)}
      <br><code class="j-number">${h(distance.block)}</code></p>
    <dl class="j-metrics">${metric(t("本层登记","Registered in layer"),fmt(layer.size))}
      ${metric(t("累计登记","Registered so far"),fmt(layer.cumulative))}
      ${metric(t("叶等权首次双 C 层","First joint C · leaves"),distance.first_C)}
      ${weighted?metric(t("层等权首次双 C 层","First joint C · layers"),weight.first_C):metric(t("首次可测层","First observed layer"),distance.first_measured)}</dl>
    <p>${t("G10 从目标父组向根逐层加入姊妹分支，层号表示嵌套顺序。本层分支","G10 adds each sister branch from the parent toward the root. Layers track nesting. Current branch")} <code>${h(layer.sister)}</code></p>
    ${bounds(version,panel,rows)}
    ${weighted?positions(data,same,version,panel):note(t("累计按每号实见外侧叶等权。最末行保留累计可测编号，换回全域份额。全部 1,488 个可测累计格换回后两版都判 C。08258 在 2.1 前两层各只有一份登记，不能视为多份近侧重复。",
      "Within each locus, observed exterior leaves have equal weight. The last row restores full exterior shares on the same loci. All 1,488 measurable steps then give C in both trees. In 2.1 the first two layers at 08258 have only one registered leaf each."))}
    ${rules()}
    ${rec(weighted?76:79,weighted?t("检查同层和同号对照","Check the same layer and loci"):t("同一层改按层等权","Reweight this step by layer"),{panel,target,version,step})}
    ${rec(73,t("对照全域排除与纳入","Check full exterior and inclusion"),{panel,target,version})}
    ${rec(82,t("同一组五叶的联合检验","Joint test on the same five leaves"),{panel,target,version})}
    ${sourceList([73,76,79],[data])}`;
}

function positions(data,same,version,panel){
  return `${note(t("每号内先对各可测层等权，单份层也占一票。只有一层时两法相同。更换层权改变的是份额，未增加独立取样。",
    "Within each locus every observed layer receives equal weight, including singletons. With one layer the rules coincide. Reweighting changes shares without adding independent samples."))}
    <h3>${t("全域逐号只选一个位置","One observed position per locus across the full exterior")}</h3>
    <p>${t("下表不随所选层号改变。只取至少三层可测的编号。逐号选层，最近可测层可因缺测而变。每层算均匀抽一份外侧的期望票，未估计实际抽样后通过的概率。",
    "This full-range comparison ignores the layer selector and requires at least three observed layers per locus. The closest available layer can vary by locus. Each layer gives the expected vote of one uniform exterior draw, not a pass probability.")}</p>
    ${bounds(version,panel,data.positions.filter(same).map(r=>[windowName(r.window),...lower(r,"")]))}
    <h3>${t("C 份额比最近可测层高多少？","Change in C share from the closest observed layer")}</h3>
    ${table([t("位置","Position"),t("来源","Source"),t("增","Higher"),t("降","Lower"),t("平","Tied"),t("平均差","Mean change"),t("差值下界","Min change")],
      data.changes.filter(same).map(r=>[windowName(r.window),r.source==="K"?"Kew "+version:label(panel),fmt(r.positive),fmt(r.negative),fmt(r.tied),percent(r.mean),percent(r.minimum)]))}
    ${note(t("差值为逐号相减的份额，1% 代表一个百分点。最远减最近的下界 112 项都为正，次近减最近仅 50 项为正。不能推断逐层单调。",
      "Differences are paired by locus. A 1% change means one percentage point. All 112 farthest-minus-closest minima are positive, compared with 50 for second-minus-closest. This does not establish monotonicity."))}`;
}

function five(lib,conflicts,p,data,version,panel,panels){
  const records=data.coverage.filter(r=>r.version===version);
  const targets=[...new Set(records.map(focus))],target=pick(p.target,targets,"i10-n02923/tbm001601");
  const selected=records.filter(r=>focus(r)===target),first=selected[0];
  const match=r=>r.version===version&&r.panel===panel&&focus(r)===target;
  const window=pick(p.window,["full","closest","farthest"]);
  const source=pick(p.source,["Z","K"]);
  const subset=r=>match(r)&&r.source===source;
  const row=data.five.find(r=>subset(r)&&r.window===window);
  const intro=`${heading("G82",t("每题都通过，同一组五叶也通过吗？","Can the same five leaves pass all three tests together?"))}
    <p>${t("全外侧下，Z24 的两项分别通过纳入、左排除和右排除。要求三票来自同一组五叶时，联合票在全体和偶半过线，奇半未过。四种处理均如此。",
      "Two Z24 cases pass inclusion and both exclusion tests separately across the full exterior. On the same five leaves the combined vote clears the full and even partitions but falls short in the odd partition under all four treatments.")}</p>
    ${bar(tabs("version",t("旧版","Release"),["2.1","1.1"].map(v=>[v,"Kew "+v]),version),
      choose("panel",t("处理","Treatment"),panels,panel),
      choose("target",t("节点与记录","Node and record"),targets.map(id=>[id,id.split("/")[0].slice(-5)+" · "+id.split("/")[1]+" · "+conflicts.materials[id.split("/")[1]].scientific_name]),target))}
    <p>${tree("g37work",first.node)}　${material(lib,first.record)}　${h(conflicts.materials[first.record].accession)}<br><code class="j-number">${h(first.block)}</code></p>`;
  const footer=`${rec(73,t("回看分题对照","Separate tests"),{panel,target,version})}
    ${row?rec(79,t("外侧样本量和层位置","Exterior sample counts and layers"),{panel,target,version}):""}
    ${rec(85,t("回到原图模拟暂缓","Simulate deferral in the original graph"),{panel:panel==="z24-loci"?"g40":panel})}
    ${sourceList([70,73,76,82],[data])}`;
  const coverage=table(["L","R","e","c",t("缺侧","Missing")],selected.map(r=>[r.L,r.R,r.e,r.C,r.missing||"—"]));
  if(!row)return intro+note(t("没有完整的共同内侧配对，不能联测。下表列候选叶号，缺侧列为两版未能匹配的角色。","No complete inner pairing. The table shows candidate leaf IDs and the roles that could not be matched across releases."))+coverage+footer;
  const direct=["B","C"].includes(row.I)&&row.left==="C"&&row.right==="C";
  const status=v=>v||t("未过线","No call");
  const votes=data.triples.filter(r=>subset(r)&&r.window===window);
  const bounds=data.withdrawals.filter(r=>subset(r)&&r.window===window);
  const desc=k=>({all:t("全体","All"),0:t("偶半","Even"),1:t("奇半","Odd")})[k];
  return intro+`
    ${bar(tabs("source",t("判读来源","Source"),[["Z",label(panel)],["K","Kew "+version]],source),
      tabs("window",t("外侧取样","Exterior"),[["full",t("全域","Full")],["closest",windowName("closest")],["farthest",windowName("farthest")]],window))}
    <dl class="j-metrics">${metric(t("共同编号","Shared loci"),fmt(row.n))}${metric(t("内侧配对次数","Inner pair observations"),fmt(row.pairs))}
    ${metric(t("五叶观测次数","Five-leaf observations"),fmt(row.quintets))}${metric(t("联合过线","Joint call"),status(row.joint))}</dl>
    <h3>${direct?t("分题通过，联合未过线","Separate tests pass, the joint test does not"):t("三题未分别同时达到纳入与双 C","The separate tests do not jointly support inclusion and two C calls")}</h3>
    ${table([t("分题","Test"),t("方向","Call"),"A","B","C"],["I","left","right"].map((k,i)=>[
      [t("I · 纳入","I · Inclusion"),t("左 O","Left O"),t("右 O","Right O")][i],status(row[k]),...["A","B","C"].map(v=>percent(row[k+"_"+v]))]))}
    <p>${t("上表是各方向的撤一下界。I 的 B、C 分别把待测叶与左侧、右侧配对。左 O 和右 O 各用一侧内叶，C 都指待测叶与外侧配对。联合检验要求同一编号和五叶上依次出现 BCC 或 CCC，两种组合单独计算。",
      "The table gives minima after one removal. In I, B and C pair the focal leaf with the left and right leaf respectively. Both O tests use one inner leaf and C pairs the focal leaf with the exterior. BCC and CCC must occur on the same five leaves at one locus and are tested separately.")}</p>
    ${table([t("联合票","Triple"),t("范围","Partition"),t("号数","Loci"),t("下界","Minimum"),t("撤去编号","Removed locus"),t("原位置","Ordinal")],
      bounds.map(r=>[r.triple,desc(r.half),r.n,percent(r.minimum),r.drop_locus,r.drop_position]))}
    ${rules()}
    <h3>${t("固定内侧配对，换外侧会怎样？","What changes when only the exterior leaf changes?")}</h3>
    <p>${t("下表使用全外侧，按逐号内侧配对计次。所有 d、部分 d 或没有 d 能使左右 O 同为 C。","This table uses the full exterior. Inner pair observations are counted by whether both O votes give C for every, some or no exterior leaves.")}</p>
    ${table(["I",t("配对次数","Pairs"),t("所有 d","Every d"),t("部分 d","Some d"),t("没有 d","No d")],
      data.switches.filter(subset).map(r=>[r.I,fmt(r.pairs),fmt(r.all_CC),fmt(r.some_CC),fmt(r.no_CC)]))}
    <details><summary>${t("查看当前范围实见三票与候选内侧配对","Observed triples and candidate inner pairs")}</summary>
    ${table([t("三票","Triple"),t("五叶次数","Observations"),t("可能的二叶侧","Possible leaf pairs")],
      votes.map(r=>[r.triple,fmt(r.count),data.topologies.filter(x=>x.triple===r.triple).map(x=>x.cherries||"—").join(" / ")]))}
    ${coverage}</details>
    ${note(t("每对内叶先对外侧取平均，每号再对内侧配对等权。不同处理、内侧配对和编号会复用材料。观测次数不能当成独立样本数，新增联合检验不撤销原判读。",
      "Exterior observations are averaged for each inner pair, then pairs are weighted equally within loci. Treatments, pairs and loci reuse material. Observation counts are not independent sample sizes. The joint test leaves earlier calls unchanged."))}
    ${footer}`;
}

function graph85(lib,p,data){
  const panel=pick(p.panel,["g40","z24-retained","z24-contracted","z24-raw","onekp-uncontracted","chen-contracted"]);
  const provider=panel.startsWith("z24-")?panel:"z24-loci";
  const windows=[["native",t("原取样","Native")],["loci",t("限共同编号","Matched loci")],["paired",t("同号同叶","Matched leaves")]];
  const tests=[["inner",t("仅原 I","Original I")],["marginal",t("三题分开","Separate tests")],["joined",t("同五叶联合","Same five leaves")]];
  const actions=[["in",t("只缓纳入","Defer inclusion")],["out",t("只缓排除","Defer exclusion")],["both",t("两侧都缓","Defer both")]];
  const chooseKey=(key,options,fallback)=>pick(p[key],options.map(v=>v[0]),fallback);
  const window=chooseKey("window",windows),test=chooseKey("test",tests,"joined"),defer=chooseKey("defer",actions);
  const same=v=>v.panel===panel&&v.window===window&&v.test===test;
  const scenarios=data.graph.filter(same),row=scenarios.find(v=>v.defer===defer);
  const edges=data.edges.filter(v=>same(v)&&v.defer===defer);
  const decisions=data.rules.filter(same);
  const state=k=>({retained:t("保持","Retain"),not_retained:t("模拟暂缓","Simulate deferral"),
    unavailable:t("未测 · 保持","Untested · retain")})[k];
  const trigger=decisions.flatMap(v=>v.original.split(",").map(record=>{
    const a=data.native.find(x=>x.panel===provider&&x.window===window&&x.node===v.node&&x.block===v.block&&x.record===record);
    const joint=a.original_I+"CC";
    return [tree("g37work",v.node,v.node.slice(-5))+" · "+material(lib,a.record),a.original_I,
      +a.available?fmt(a.n):"—",percent(a["I_"+a.original_I]),percent(a.left_C),percent(a.right_C),
      joint+" "+percent(a["joint_"+joint]),state(v.state)];
  }));
  const endpoint=(r,prefix)=>tree("g37work",r[prefix+"node"])+" · "+h(r[prefix+"block"])+" · "+(r[prefix+"action"]==="in"?t("纳入","In"):t("排除","Out"));
  return `${heading("G85",t("联合未过，暂缓哪一侧？","Which demand would you defer?"))}
    <p>${t("原面板有 19 对冲突。要求同一组五叶联合过线时，只暂缓纳入会剩 0 对，只暂缓排除仍剩 16 对。其他节点的要求也沿树传播。联合证据不足，不能据此决定哪一侧正确。",
      "The original panel has 19 conflicts. Under the joint test, deferring only inclusion leaves none, but deferring only exclusion leaves 16. Demands propagate from other nodes too. A failed joint test cannot decide which side is right.")}</p>
    ${bar(choose("panel",t("工作层处理","Working panel"),["g40","z24-retained","z24-contracted","z24-raw","onekp-uncontracted","chen-contracted"],panel),
      tabs("window",t("取样","Sampling"),windows,window),tabs("test",t("复核要求","Criterion"),tests,test))}
    ${table([t("模拟选择","Scenario"),t("原冲突","Initial pairs"),t("原直接冲突","Direct pairs"),t("未测保留","Untested, kept"),t("触发暂缓","Affected blocks"),t("余直接冲突","Direct left"),t("余冲突","Pairs left")],
      actions.map(([k,name])=>{const r=scenarios.find(v=>v.defer===k);return [name,r.original,r.direct,r.unavailable,r.changed,r.direct_left,r.remaining];}))}
    ${note(t("只检查原图上同节点、同块、同记录触发的双向要求。限共同编号仍用本面可见叶，同号同叶再限到 Kew 2.1 可配对材料。00496 在旧版缺侧，两种限制下都保留原要求。",
      "Only original opposing demands at the same node, block and record are tested. Matched loci retain native leaves. Matched leaves additionally restrict them to Kew 2.1 pairs. Both restrictions leave 00496 unchanged because a required arm is missing."))}
    <h3>${t("哪些直接冲突触发暂缓","Which direct conflicts trigger deferral")}</h3>
    <p>${label(provider)} · ${t("表中为各方向撤一下界。第一种检验只要求保持原 I，第二种还要求左右 O 各自判 C，第三种要求同一组五叶联合过线。","Minima after one removal. The first test checks the original I direction alone. The second also requires both O calls to give C. The third requires all three votes on the same five leaves.")}</p>
    ${table([t("节点与记录","Node and record"),t("原 I","Original I"),t("编号","Loci"),"I",t("左 O · C","Left O · C"),t("右 O · C","Right O · C"),t("联合","Joint"),t("处理","Action")],trigger)}
    ${rules()}
    ${bar(tabs("defer",t("查看余边","Inspect remaining pairs"),actions,defer))}
    <h3>${t("剩余冲突","Remaining conflicts")} · ${row.remaining}</h3>
    ${edges.length?table([t("一端","First endpoint"),t("另一端","Other endpoint")],edges.map(r=>[endpoint(r,""),endpoint(r,"other_")])):
      note(t("本次模拟没有余边。删边不构成新的支持证据。","No conflicts remain in this simulation. Removing edges provides no new evidence."))}
    ${note(t("六个面板复用材料。非 Z24 的替代处理沿用原 Z24 取样。所有暂缓仅为敏感性检验，原工作层不变。",
      "The six panels reuse material. Non-Z24 replacements retain original Z24 sampling. These simulations leave the original working layer unchanged."))}
    ${rec(82,t("核查旧版同五叶","Check matched quintets"),{panel:provider,target:decisions[0].node+"/"+decisions[0].original.split(",")[0]})}
    ${sourceList([43,44,67,82,85],[data])}`;
}
