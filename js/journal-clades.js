/** G72 and G75. Reconstructed only from frozen source tables. */
import {t,h,s,count,file,fold} from "./lib.js";
import {bar,tabs,choose,levels,level,pick,invalid,heading,tree,tip,material,note,metric,fmt,range,table,label,rec,sourceList,href,ref} from "./journal.js";

export const clear=k=>k==="layer"?["node","clade"]:k==="node"?["clade"]:k==="case"?["locus","half"]:[];
const own=(obj,key)=>Object.hasOwn(obj,key);
const match=(mask,i)=>!!(BigInt("0x"+mask)&(1n<<BigInt(i)));
const sources=v=>["Z24","OneKP","Chen"].filter((_,i)=>v&(1<<i)).join(" · ")||t("未匹配","No match");
const verdict=k=>({same:t("保持原成员","Original membership retained"),lost:t("成员不再唯一","Membership is no longer unique"),changed:t("变成另一唯一集合","A different unique set")})[k];

export function inspectClade(data,layer,node,clade) {
  if(!own(data.groups,layer))invalid(layer);
  if(!own(data.groups[layer],node))invalid(node);
  if(clade!=="control"&&!own(data.clades,clade))invalid(clade);
  const branch=clade==="control"?null:data.clades[clade];
  const j=branch?branch[layer]:0, item=data.groups[layer][node];
  const endpoint=item.bounds.find(r=>match(r.mask,j));
  if(!endpoint)throw Error("Missing G72 endpoint");
  const status=match(item.loss,j)?"lost":match(item.change,j)?"changed":"same";
  return {item,branch,j,cohort:data.cohorts[layer][j],endpoint,status,proof:data.proof[layer]?.[node]?.[clade]};
}

const searchCache=new WeakMap();
function lookup(data,lib) {
  if(searchCache.has(data)) return searchCache.get(data);
  const entries=Object.entries(data.clades).map(([clade,v])=>{
    const words=v.tips.flatMap(id=>{
      const r=lib.records.get(id);
      return [id,r.unit,r.name,r.sample,r.accession,lib.vernacular(r.name).zh];
    });
    return {clade,query:fold([clade,...words].join(" ")),name:tip(lib,v.tips[0]),count:v.tips.length};
  });
  searchCache.set(data,entries);
  return entries;
}

export async function bind(lib,p,body,change) {
  const form=body.querySelector("#clade-find");
  if(!form)return;
  const data=await file("clades");
  const field=form.querySelector("input"),hits=form.querySelector("#clade-hits");
  const show=()=>{
    const term=fold(field.value);
    if(!term){hits.replaceChildren();return 0;}
    const matches=lookup(data,lib).filter(r=>r.query.includes(term));
    const total=matches.length;
    const msg=total?t("命中 "+count(total)+" 个小支","Found "+count(total)+" clades"):t("没有匹配的小支。","No matching clade.");
    hits.innerHTML=`<p>${msg}${total>12?t("，显示前 12 个。",". Showing the first 12."):""}</p>`+
      matches.slice(0,12).map(r=>`<button type="button" class="j-index-link" data-param="clade" value="${h(r.clade)}">
        <span>${h(r.clade)} · ${h(r.name)} · ${r.count} ${t("个末端","tips")}</span>${s("arrow",15)}</button>`).join("");
    return total;
  };
  field.oninput=show;
  form.onsubmit=e=>{e.preventDefault();if(show()===1)change(hits.querySelector("button"));};
}

function profile(section,lib) {
  if(!section)return "";
  const summary=t("核对原先决定成员的要求","Trace the demands that fixed these members");
  const rows=section.votes.map(r=>[
    material(lib,r.record),
    `${h(r.cause)} · ${r.question==="I"?t("纳入","Include"):t("排除","Exclude")}`,
    label(r.panel),
    `${fmt(r.n)} · ${[r.vote,r.half0,r.half1].map(label).join(" / ")}`,
    `${fmt(r.after_n)} · ${[r.after,r.after0,r.after1].map(label).join(" / ")}`,
    r.case?rec(75,t("比较编号","Match loci"),{case:r.case}):t("整侧为空","An empty arm")
  ]);
  return `<h3>${summary}</h3>
    <p>${t("列出每份原证据的可测编号数和全体、偶半、奇半的判读。行可能共用材料或影响多个成员块。","Rows give the measured count and the full, even and odd calls. One source record may affect more than one block.")}</p>
    ${table([t("供票材料","Witness"),t("要求来自","Demand"),t("来源","Panel"),t("撤去前","Before"),t("撤去后","After"),t("追查","Inspect")],rows)}
    <details><summary>${t("可变单位与参照余量","Variable units and remaining references")}</summary>
    ${table([t("原登记块","Block"),t("原要求","Original"),t("可变单位","Units"),t("各侧剩余","Remaining"),t("供票记录","Record")],
      section.votes.map(r=>[h(r.block),r.was==="in"?t("纳入","Include"):t("排除","Exclude"),h(r.units).replaceAll(",",", "),h(r.remaining).replaceAll(","," / "),h(r.record)]))}
    ${note(t("纳入问题各侧依次为左、右、姊妹支，排除问题依次为目标、姊妹支、父支以外。余量按本研究的登记匹配计，单个编号还可能缺测。","Inclusion counts are left, right and sister references. Exclusion counts are the target, its sister and the exterior of their parent. Locus-level sampling can be sparser."))}</details>`;
}

function overview(d,layer) {
  const r=d.summary[layer];
  return `<h3>${t("把所有小支分别撤一次","Withdrawing every small clade in turn")}</h3>
    <p>${t("先看分别通过 G49、G54 和 G69 三项检验的组，再核对每种小支大小下有多少组一直保留原成员。每行分母独立，不能相加。","Start with the groups that passed G49, G54 and G69 separately. The last column counts those retaining their members under every intervention in a row. Rows overlap.")}</p>
    ${table([t("小支条件","Clade condition"),t("小支数","Clades"),t("整层全硬可行","Fully feasible"),t("始终保持 / 前三项通过","Retained / prior survivors")],[
      ["all",t("所有 2–8 个末端","All 2–8 tips")],["2",t("2 个末端","2 tips")],["3-4",t("3–4 个末端","3–4 tips")],
      ["5-8",t("5–8 个末端","5–8 tips")],["none",t("无匹配","No match")],["one",t("匹配一个单位","One matched unit")],
      ["many_separate",t("多个单位，分在不同研究","Multiple units, separate panels")],["many_same",t("有研究匹配多份","Multiple matches in a panel")]
    ].map(([k,title])=>[title,fmt(r[k].clades),fmt(r[k].feasible),`${fmt(r[k].retained)} / ${fmt(r[k].prior)}`]))}
    ${note(t("成员统计含无解时暂缓冲突两端的结果。小支大小按 G10 全部末端算，多个小支可能撤去同一批参照。","Membership counts include deferral of both ends of any conflict. Clade size counts all G10 tips. Distinct clades can remove exactly the same reference set."))}`;
}

async function group(lib,p) {
  const d=await file("clades");
  const l=pick(p.layer,["strict","working"],"strict");
  const groups=d.groups[l], strict=l==="strict";
  const n=pick(p.node,Object.keys(groups),strict?"i10-n36866":"i10-n04450");
  const clade=p.clade||groups[n].first||"control";
  const {item,branch,cohort,endpoint:v,status,proof}=inspectClade(d,l,n,clade);
  const choices=Object.keys(groups).sort((a,b)=>+groups[b].prior-+groups[a].prior||a.localeCompare(b));
  const failed=BigInt("0x"+item.loss)|BigInt("0x"+item.change);
  const badSet=new Set(Object.keys(d.cohorts[l]).filter(i=>failed&(1n<<BigInt(i))).map(Number));
  const exceptions=Object.keys(d.clades).filter(c=>badSet.has(d.clades[c][l]));
  const list=[...new Set(["control",clade,...exceptions])].map(c=>[c,c==="control"?t("不撤对照","Control"):c+
    " · "+d.clades[c].tips.length+t(" 个末端"," tips")+(badSet.has(d.clades[c][l])?t(" · 变动"," · affected"):"")]);
  const full=cohort.hard_feasible==="1",base=item.bounds.find(r=>match(r.mask,0));
  const announce=full?t("全部要求可行","All demands feasible"):t("无全硬解，暂缓冲突两端","Infeasible with all demands. Both ends deferred");
  const view=strict?"g40wholestrict":"g40wholework";
  return `<article class="j-paper">
    ${heading("G72",t("同一小支的参照一起撤去，成员还唯一吗？","Does membership survive a whole clade withdrawal?"),tree(view,n,t("查看原条件树","Original conditional tree")))}
    <p>${t("保留实际取样和各研究的树，只撤去同一 G10 小支内所有匹配单位的参照资格。可检验 14,871 个小支与两层中 561 个新增唯一组。","Keep the samples and study trees. Withdraw the reference roles of all matches in one G10 clade. Compare 14,871 clades against 561 newly unique groups across two layers.")}</p>
    ${bar(tabs("layer",t("层","Layer"),levels(),l),choose("node",t("待查组","Target"),
      choices.map(k=>[k,k+(groups[k].prior==="1"?t(" · 前三项通过"," · prior survivor"):"")]),n))}
    <section class="j-query">
      ${bar(choose("clade",t("对照及变动小支","Control and affected clades"),list,clade))}
      <form id="clade-find" role="search">
        <label for="clade-term">${t("查任意小支，也可查原组一直保持的情形","Search all clades, including unchanged outcomes")}</label>
        <div class="j-find"><input id="clade-term" type="search" autocomplete="off" placeholder="${t("小支号、取样号、学名或中名","Clade, record, scientific or Chinese name")}">
        <button type="submit" class="btn">${t("查找","Find")}</button></div><div id="clade-hits" aria-live="polite"></div>
      </form>
      <div class="j-answer" id="clade-answer">
        <div class="j-kicker">${level(l)}　/　${h(n)}　/　${branch?h(clade):t("不撤","Control")}</div>
        <h3>${verdict(status)}</h3>
        <dl class="j-metrics">
          ${metric(t("原单位数","Original units"),fmt(base.min_units))}
          ${metric(t("当前单位数界","Unit bounds"),range(v.min_units,v.max_units))}
          ${metric(t("可行成员集合","Member sets"),fmt(v.ways))}
          ${metric(t("冲突对","Conflict pairs"),fmt(cohort.conflicts))}
        </dl>
        <p>${announce}${full?"":` · ${fmt(cohort.deferred)} ${t("个端点暂缓","endpoints deferred")}`}</p>
        ${branch?`<p>${tree("candidate",clade,t("定位所选小支","Locate this clade"))} · ${branch.tips.length} ${t("个末端，匹配单位","tips · matched units")} ${branch.panels.filter(Boolean).length}</p>`:""}
        ${branch?table([t("G10 取样","G10 tip"),t("撤去的参照作用","Withdrawn roles")],branch.tips.map((id,i)=>[material(lib,id),sources(branch.panels[i])])):""}
        <details><summary>${t("成员标识与复算","Member identifiers and replay")}</summary>
          <p>${t("原组","Original")} <code>${h(item.original)}</code><br>${t("下界","Lower")} <code>${h(v.low)}</code><br>${t("上界","Upper")} <code>${h(v.high)}</code></p>
          ${branch?`<pre>python3 -SB -m tibo.clade_query group ${l} ${h(n)} ${h(clade)}</pre>`:""}
        </details>
      </div>
      ${note(t("单位数给出可达上下界，不保证每个中间数都能达到。可行集合只计所选组的不同完整成员。","The unit bounds are attainable. Intermediate sizes need not be. Sets count distinct memberships of the selected group."))}
    </section>
    ${profile(proof,lib)}
    <p>${t("这个组在全部检验中变动的小支数","Clades affecting this target across all tests")} <b>${fmt(exceptions.length)}</b> / 14,871　${rec(69,t("对照每项研究至多撤一份","Compare one per panel"),{layer:l,node:n})}</p>
    ${overview(d,l)}
    <p>${rec(75,t("检查可测编号完全相同的案例","See a case with identical marker coverage"),{case:"m10"})}</p>
    ${sourceList([40,49,54,69,72,75],[d])}
  </article>`;
}

const phase=key=>({original:t("原可测范围","Original coverage"),paired:t("原票限共同编号","Old votes, shared loci"),after:t("撤去后的共同编号","New votes, shared loci")})[key];
const halfLabel=key=>({all:t("全体","All"),0:t("偶半","Even"),1:t("奇半","Odd")})[key];
const asPercent=x=>(100*x).toFixed(2)+"%";
const operation=k=>k==="break"?t("使原方向失效","Lose the original call"):t("恢复原方向","Recover the call");
const markerTotal=v=>v.reduce((a,b)=>a+b,0);
const targetShare=(v,i)=>markerTotal(v)?asPercent(v[i]/markerTotal(v)):t("缺测","Missing");

function floors(row,half) {
  const current=row.grades.filter(v=>half===v.half);
  const lo=Math.max(0,Math.floor((Math.min(.5,...current.map(v=>+v.floor_approx))-.016)*20)/20);
  const hi=Math.min(1,Math.ceil((Math.max(.5,...current.map(v=>+v.floor_approx))+.016)*20)/20);
  const pct=v=>100*(v-lo)/(hi-lo);
  return `<section class="g75-chart" aria-label="${t("最差均值","Worst-case means")}">
    <div class="g75-scale" aria-hidden="true"><span>${Math.round(100*lo)}%</span><strong style="left:${pct(.5)}%">50%</strong><span>${Math.round(100*hi)}%</span></div>
    ${current.map(v=>`<div class="g75-row${v.passes==="1"?"":" failed"}">
      <div class="g75-caption">${phase(v.scope)} <span>n = ${fmt(v.n)}</span></div>
      <div class="g75-rail" aria-hidden="true"><i style="left:${pct(.5)}%"></i><b style="left:${Math.min(pct(.5),pct(+v.floor_approx))}%;width:${Math.abs(pct(.5)-pct(+v.floor_approx))}%"></b><em style="left:${pct(+v.floor_approx)}%"></em></div>
      <div class="g75-call"><strong>${asPercent(+v.floor_approx)}</strong> ${label(v.vote)}</div>
    </div>`).join("")}
  </section>`;
}

function markerView(c,id,locus) {
  const row=c.markers.find(a=>a[0]===locus);
  if(!row)invalid(locus);
  const j=c.markers.indexOf(row), at="ABC".indexOf(c.direction);
  const before=row.slice(1,5),after=row.slice(5);
  const show=(title,v)=>[title,...v.map(fmt),fmt(markerTotal(v)),targetShare(v,at)];
  const columns=[t("撤去前","Before"),t("撤去后","After")],labels=["A","B","C",t("未解","Unresolved"),t("总数","Total"),h(c.direction)+t(" 占比"," share")];
  const oldValues=show(columns[0],before),newValues=show(columns[1],after);
  const scope=t("编号","Locus");
  const options=c.markers.map(([number,...x],i)=>[number,number+" · "+halfLabel(i%2)+
    (markerTotal(x)===0?t(" · 缺测"," · missing"):markerTotal(x.slice(4))===0?t(" · 撤后缺测"," · missing after"):"")]);
  return `<h3>${t("逐号核对四叶","Quartet counts at each locus")}</h3>
    ${bar(choose("locus",scope,options,locus),`<span class="j-kicker">${t("原序位置","Original position")} ${j} · ${halfLabel(j%2)}</span>`)}
    <div class="g75-wide">${table([scope+" "+h(locus),...labels],[oldValues,newValues])}</div>
    <div class="g75-narrow">${table([scope+" "+h(locus),...columns],labels.map((k,i)=>[k,oldValues[i+1],newValues[i+1]]))}</div>
    ${note(t("未解四叶仍计入分母。总数为零表示本号缺少完整比较，不能当作原方向得到零票。位置从 0 起，沿用原顺序的奇偶。","Unresolved quartets stay in the denominator. A zero total means no complete comparison, distinct from zero votes for the original direction. Parity uses the original zero-based order."))}
    <details><summary>${t("复算这道题","Replay this comparison")}</summary><pre>python3 -SB -m tibo.clade_query matched ${h(id)} --locus ${h(locus)}</pre></details>`;
}

function largestChanges(c,half){
  const i="ABC".indexOf(c.direction);
  const rows=[];
  c.markers.forEach(([id,...v],j)=>{
    if(half!=="all"&&String(j%2)!==half)return;
    const n=markerTotal(v.slice(0,4)),m=markerTotal(v.slice(4));
    if(!n||!m)return;
    rows.push({id,delta:v[i]/n-v[i+4]/m});
  });
  return rows.filter(v=>v.delta>0).sort((a,b)=>b.delta-a.delta).slice(0,5);
}

async function paired(lib,p) {
  const d=await file("matched");
  const id=pick(p.case,Object.keys(d.cases),"m10"),c=d.cases[id];
  const half=pick(p.half,["all","0","1"],c.grades.find(r=>r.scope==="after"&&r.half!=="all"&&r.passes==="0")?.half||"all");
  const selected=c.grades.find(r=>r.scope==="after"&&r.half===half);
  const drops=largestChanges(c,half);
  const locus=p.locus||drops[0]?.id||selected.worst_omission;
  const showMarker=k=>`<button class="g-locus" type="button" data-param="locus" value="${h(k)}" aria-pressed="${k===locus}">${h(k)}</button>`;
  const link=c.links[0],same=c.paired_pass==="1";
  return `<article class="j-paper">
    ${heading("G75",t("可测范围缩小，还是同一编号的票变了？","Fewer loci or a different vote at the same loci?"),
      rec(72,t("定位成员变化","Locate membership change"),{layer:link.layer,node:link.node,clade:link.clade}))}
    <p>${t("11 道仍可测的反例里，10 道在原票限于共同编号时仍通过。选一道看撤去参照后哪一半未过门槛。","Ten of eleven measurable counterexamples still pass when the original votes are restricted to shared loci. Choose a comparison to see which half loses the call.")}</p>
    ${bar(choose("case",t("供票记录","Witness record"),Object.entries(d.cases).map(([k,r])=>[k,k+" · "+r.node+" · "+r.record+" · "+tip(lib,r.record)]),id))}
    <div class="j-feature">
      <div class="j-kicker">${h(c.node)}　/　${c.question==="I"?t("纳入","Include"):t("排除","Exclude")}　/　Z24 · ${h(c.direction)}</div>
      <h3>${same?t("只缩小编号范围仍通过，原方向在重新计票后失效。","The original call holds on shared loci and fails after recounting."):t("仅缩小编号范围，原方向已不能通过。","Restricting the original votes to shared loci already changes the call.")}</h3>
      <div class="j-sample">${material(lib,c.record)} · ${t("撤去的研究内参照号","Withdrawn panel tips")} ${h(c.withdrawn).replaceAll(","," / ")}</div>
      <dl class="j-metrics">
        ${metric(t("原可测编号","Original loci"),fmt(c.n))}
        ${metric(t("共同可测","Shared loci"),fmt(c.paired))}
        ${metric(t("原方向比例下降","Lower share"),fmt(c.smaller))}
        ${metric(t("原方向比例上升","Higher share"),fmt(c.larger))}
      </dl>
    </div>
    <h3>${t("任撤一号后的最低均值","Lowest mean after omitting any one locus")}</h3>
    ${bar(tabs("half",t("比较范围","Comparison"),["all","0","1"].map(k=>[k,halfLabel(k)]),half))}
    ${floors(c,half)}
    ${note(t("原方向在全体和原序两半都要严格超过 50%。每号等权。图中数值按显示精度取舍，结论用精确分数。","The original direction must exceed 50% in the full sample and each half. Loci have equal weight. Values are rounded for display. Decisions use exact fractions."))}
    ${table([t("编号条件","Coverage"),...["all","0","1"].map(halfLabel)],
      ["original","paired","after"].map(k=>[phase(k),...c.grades.filter(v=>v.scope===k).map(v=>
        `<b class="g75-mobile-half">${halfLabel(v.half)}</b><span class="${v.passes==="1"?"":"g-fail"}">${asPercent(+v.floor_approx)}<i class="g75-separator"> · </i><b class="g75-grade">${label(v.vote)}</b></span><br><small>${t("去掉","Omit")} ${showMarker(v.worst_omission)}</small>`)]),t("三个范围的最低均值","Lowest means in three windows"),"g75-summary")}
    ${drops.length?`<p>${t("所选范围内原方向占比降幅最大的编号","Largest decreases within the selected window")}　${drops.map(v=>showMarker(v.id)).join(" ")}</p>`:""}
    ${markerView(c,id,locus)}
    <h3>${t("在同一批编号上最少切换几行","Fewest row switches on the shared loci")}</h3>
    <p>${t("每次只切换一个编号的完整四叶行。分别从原值开始找失效的例子，和从新值开始找恢复的例子。空值表示所有选法都不能达到该目标。","Each switch replaces a whole locus row. Start from the original values to test failure, or the new values to test recovery. A dash means the requested outcome was unattainable.")}</p>
    ${table([t("目标","Goal"),halfLabel(0),halfLabel(1),t("两半合判","Joint test")],
      ["break","restore"].map(k=>[operation(k),...c.minimum.filter(v=>v.operation===k).map(v=>fmt(v.count)),fmt(c[k+"_n"])]))}
    <details><summary>${t("查看最少切换的一组编号","Inspect one minimum set of switched loci")}</summary>
      ${["break","restore"].map(k=>`<h4>${operation(k)}</h4><div class="g-switches">${c[k+"_loci"]?c[k+"_loci"].split(",").map(showMarker).join(""):c[k+"_n"]==="0"?t("无需切换","No switch needed"):"—"}</div>`).join("")}
    </details>
    ${note(t("切换是数值对照。这些行未必能由现实中的一次撤样独立改变，最少行数不能当作错误基因的数量。","Switches test numerical sensitivity. These changes may not be separately attainable by withdrawing a sample. Their number does not count erroneous genes."))}
    <p>${t("该证据对应的小支","Clades linked to this evidence")}　${c.links.map(r=>href(ref(72,{layer:r.layer,node:r.node,clade:r.clade}),r.clade,"j-more")).join("　")}</p>
    ${sourceList([72,75],[d])}
  </article>`;
}

export async function content(lib,p) {
  return p.study==="75"?paired(lib,p):group(lib,p);
}
