import {file,t,h,s,count,fold,unique} from "./lib.js";
import {heading,bar,tabs,table,note,read,tree,level,levels,choose,pick,material,fmt,range,rec,sourceList,ref,href,invalid} from "./journal.js";

export const clear=k=>k==="layer"||k==="node"?[...(k==="layer"?["node"]:[]),"anchor","mask","z24","onekp","chen"]:[];

const referenceList=new WeakMap();
function references(data,lib){
  let idx=referenceList.get(data);
  if(idx) return idx;
  const ids=new Map(), text=[];
  data.anchors.forEach(([unit,id],i)=>{
    ids.set(id,i+1);ids.set(unit,i+1);
    const v=lib.records.get(id);
    text.push({id,unit,caption:id+" · "+v.name,q:fold([unit,id,v.sample,v.name,v.accession,lib.vernacular(v.name).zh].join(" "))});
  });
  idx={ids,text,masks:new Map()}; referenceList.set(data,idx);
  return idx;
}
export function diagnose(data,layer,node,mask,position,idx) {
  const rows=data.cohorts[layer][mask];
  const key=layer+"/"+mask;
  let lookup=idx.masks.get(key);
  if(!lookup){
    lookup=new Uint16Array(data.anchors.length+1);
    for(const [k,r] of Object.entries(rows)) for(const i of r.anchors) lookup[i]=Number(k);
    idx.masks.set(key,lookup);
  }
  const cohort=lookup[position];
  const row=rows[cohort], c=data.groups[layer][node].conditions[mask];
  const bit=1n<<BigInt(cohort);
  const state=(BigInt("0x"+c.loss_mask)&bit)?"lost":(BigInt("0x"+c.change_mask)&bit)?"changed":"same";
  return {cohort,row,state};
}
function query(lib,data,p,layer,node,item,masks) {
  const idx=references(data,lib);
  const mask=pick(p.mask,masks.map(r=>r[0]),item.states?"6":"7");
  const anchor=p.anchor||item.states?.[0].kew||"control";
  const index=anchor==="control"?0:idx.ids.get(anchor);
  if(index==null) invalid(anchor);
  const record=idx.text[index-1], key=record?.id||"control";
  const {cohort,row,state}=diagnose(data,layer,node,mask,index,idx);
  const hard=+row.conflicts===0;
  const label=state==="lost"?t("成员不再唯一","Membership is no longer unique"):
    state==="changed"?t("成员变为另一组","Different unique membership"):t("原成员仍然唯一","Original membership remains unique");
  const presets=unique([key,"control",...data.interventions.map(v=>data.groups[v.layer][v.node].states[0].kew),"tbm015165"]);
  const title=t("按参照复查","Check a reference");
  return `<section class="j-query"><h3>${title}</h3>
    ${bar(choose("mask",t("研究组合","Studies"),masks,mask),
      choose("anchor",t("撤去的参照","Withdrawn reference"),presets.map(v=>[v,v==="control"?t("不撤参照","No withdrawal"):idx.text[idx.ids.get(v)-1].caption]),key))}
    <form id="reference-find" role="search">
      <label for="reference-input">${t("从 20,475 份锚点中查找","Search 20,475 anchors")}</label>
      <div class="j-find"><input id="reference-input" type="search" autocomplete="off" placeholder="${t("输入记录号、单位号、学名或登记号","Record, unit, name or accession")}">
       <button type="submit" class="btn">${t("查找","Find")}</button></div>
      <div id="reference-hits" role="status"></div>
    </form>
    <div class="j-answer"><div class="j-kicker">${level(layer)}　/　${h(node)}　/　${t("情景类","Cohort")} ${cohort}</div>
    <h4>${hard?label:t("整层无解","No joint solution")}</h4>
    <p>${record?material(lib,key):t("未撤参照","Control")} · ${fmt(row.requests)} ${t("条要求","demands")} · ${fmt(row.conflicts)} ${t("对冲突","conflicts")}</p>
    ${!hard?note(t("暂缓 ","After deferring ")+fmt(row.deferred)+t(" 个冲突端点后的诊断为"," conflicting endpoints the diagnostic gives ")+label+t("。全硬条件下没有成员解。",". No membership satisfies all hard constraints.")):
      note(t("这一设置满足全部要求。第 0 类同时含零撤对照和未改变要求的实际撤项。","This condition meets every demand. Cohort 0 includes both the control and real withdrawals that leave the demands unchanged."))}
    <details><summary>${t("按同一条件离线复查","Reproduce this condition offline")}</summary>
    <pre>python3 -B -m tibo.study_explain joint ${layer} ${mask} ${h(key)} ${h(node)}</pre></details></div></section>`;
}
export async function bind(lib,p,body,change){
  if(p.study==="69") return (await import("./journal-roles.js")).bind(lib,p,body);
  const form=body.querySelector("#reference-find");
  if(!form)return;
  const idx=references(await file("membership"),lib);
  const field=form.querySelector("input"), list=form.querySelector("#reference-hits");
  const show=()=>{
    const val=fold(field.value).trim();
    if(!val){list.replaceChildren(); return [];}
    const matches=idx.text.filter(v=>v.q.includes(val));
    const found=matches.slice(0,8);
    list.innerHTML=`<p>${matches.length>8?t("仅列出前 8 份。请继续输入以缩小范围。","Showing the first 8 matches. Type more to narrow the search."):
      matches.length?t("选择要撤去的参照。","Choose a reference to withdraw."):t("没有匹配的锚点。","No matching anchors.")}</p>`+
      found.map(v=>`<button type="button" class="j-index-link" data-param="anchor" value="${h(v.id)}">${h(v.caption)}　${s("arrow",14)}</button>`).join("");
    return found;
  };
  field.oninput=show;
  form.onsubmit=ev=>{ev.preventDefault();if(show().length===1)change(list.querySelector("button"));};
}

function witness(lib,item,layer) {
  const {states,effects,votes}=item;
  const [base,study,anchor,joint]=states;
  const titles=[t("原条件","Original"),t("撤 Z24","Without Z24"),t("撤参照","Without reference"),t("两者同撤","Withdraw both")];
  const statesHtml=states.map((r,i)=>`<div class="j-state ${i===3?"j-open":""}">
    <div>${titles[i]}</div><strong>${fmt(r.ways)}<small>${t(" 种成员集"," sets")}</small></strong>
    <span>${range(r.min_units,r.max_units)} ${t("单位","units")}</span>
    <span>${+r.conflicts?t("暂缓 "+r.deferred+" 个端点",r.deferred+" endpoints deferred"):t("全部要求可行","All constraints feasible")}</span></div>`).join("");
  const strict=layer==="strict";
  return `<div class="j-feature">
      <div class="j-kicker">G66　/　${level(layer)}　/　${h(joint.node)}</div>
      <h3>${t("单独撤去都能保留，合在一起呢？","Two tests pass separately. What if we combine them?")}</h3>
      <p>${t("保留所有末端，只改变 Z24 能否提出成员要求，以及这份取样能否作为参照。","Keep every tip. Vary whether Z24 may impose membership constraints and whether this sample may serve as a reference.")}</p>
      <div class="j-sample">${t("参照","Reference")}　${material(lib,joint.kew)}</div>
      <div class="j-states">${statesHtml}</div>
      <p class="j-finding">${t("同时撤去后，","With both withdrawn, ")}${fmt(joint.ways)}${t(" 种成员集都能放入整层。"," member sets fit the entire layer. ")}
      ${strict?t("原来必须纳入的一个单位变为可选。","One required unit becomes optional."):
        t("原来必须排除的联动块变为可选。","Previously excluded blocks become optional.")}</p>
      <details><summary>${t("逐条看发生变化的要求","Inspect the affected constraints")} · ${effects.length} ${t("个联动块","blocks")}</summary>
      <p>${t("I 题的 B 或 C 给出纳入要求，O 题的 B 或 C 给出排除要求。判定须全体和两半均通过。下表单独展示撤参照后的票，联合撤去时 Z24 不再提出要求。","An I vote of B or C requires inclusion. For O, it requires exclusion. A result must pass on the full set and both halves. Below, votes reflect reference removal alone. With both removed, Z24 no longer contributes.")}</p>
      ${table([t("来源","Source"),t("材料","Record"),t("题","Test"),t("原编号数","Loci before"),t("方向","Vote"),t("撤后编号数","Loci after"),t("方向","Vote")],
       votes.map(r=>[r.panel.split("-")[0],material(lib,r.record),r.question,fmt(r.n),r.vote,fmt(r.after_n),+r.after_n?r.after:t("缺臂无票","Missing arm")]))}
      <p>${t("可选块","Optional blocks")}　${effects.map(v=>h(v.block)).join(" · ")}</p>
      <p>${t("完整集合的两个边界","Member-set bounds")}　<code>${joint.low}</code> / <code>${joint.high}</code></p>
      ${note(t("来源间可能复用取样。可测编号数为零仅表示缺少可比较的四叶。","Studies can reuse samples. Zero usable loci means no comparable quartets."))}
      </details></div>`;
}

export async function content(lib,p) {
  if(p.study==="69") return (await import("./journal-roles.js")).content(lib,p);
  const data=await file("membership");
  const layer=pick(p.layer,["strict","working"],"strict");
  const groups=data.groups[layer];
  const working=layer==="working";
  const examples=data.interventions.filter(r=>r.layer===layer);
  const isGeneral=p.study==="40" && p.node && !Object.hasOwn(groups,p.node);
  if (isGeneral) {
    const tree40=await lib.tree(working?"g40wholework":"g40wholestrict");
    const n=tree40.get(p.node);
    if (!n || n.leaf || !n.parent) {
      const screen=await file("screen");
      if (!Object.hasOwn(screen.nodes,p.node)) return pick(p.node,[]);
      return `<article class="j-paper">${heading("G40",p.node)}
        <p>${t("这条分支没有出现在所选条件树中。其成员可能有多解、无解，或原分支未通过筛选。","This clade is absent in the selected conditional tree. Membership may be ambiguous, infeasible or outside the retained set.")}</p>
        ${rec(37,t("查看锚点判读","Inspect anchor decisions"),{node:p.node})} ${read(40)}</article>`;
    }
    return `<article class="j-paper">${heading("G40",tree40.label(n,true))}
      <p><code>${h(p.node)}</code>　${level(layer)} · ${fmt(n.size)} ${t("登记单位","registered units")}</p>
      <p>${t("在这棵条件树里，该分支的完整成员已在 G28 约束下唯一，不属于 G66 的新增唯一组样本。","This group already had unique membership under G28. It falls outside G66’s newly unique groups.")}</p>
      ${tree(tree40.key,n.id,t("回到树上","Back to tree"))}　${rec(37,t("查看锚点判读","Inspect anchor decisions"),{node:n.code})}
      ${sourceList([28,37,40])}</article>`;
  }
  const node=pick(p.node,Object.keys(groups),examples[0].node), item=groups[node];
  const summary=data.summary.find(r=>r.layer===layer && r.mask==="all");
  const n=count(+summary.base);
  const options=Object.keys(groups).sort((a,b)=>Number(!!groups[b].states)-Number(!!groups[a].states)).map(k=>
    [k,k+" · "+groups[k].units+t(" 单位"," units")+(groups[k].states?t(" · 交互"," · interaction"):"")]);
  const view=working?"g40wholework":"g40wholestrict";
  const masks=[["7",t("三项全开","All three")],["6",t("撤 Z24","Omit Z24")],["5",t("撤 OneKP","Omit OneKP")],["3",t("撤 Chen","Omit Chen")],
    ["1",t("仅 Z24","Z24 only")],["2",t("仅 OneKP","OneKP only")],["4",t("仅 Chen","Chen only")],["0",t("全部撤去","None")]];
  const yes=t("保留","Same"), no=t("未保留","Lost");
  return `<article class="j-paper">
    ${heading("G40 · G66",t("哪些分支还能确定完整成员？","Which clades still have a unique membership?"),tree(view,node,t("在条件树定位","Locate in tree")))}
    ${bar(tabs("layer",t("层","Layer"),levels(),layer), choose("node",t("新增唯一组","Newly unique group"),options,node))}
    ${item.states?witness(lib,item,layer):`<div class="j-feature"><h3>${h(node)}　${fmt(item.units)} ${t("个登记单位","registered units")}</h3>
      <p>${t("G28 有","Under G28 there were")} ${fmt(item.original_ways)} ${t("种允许的成员集。应用 G40 条件后，唯一组有","admissible sets. G40 leaves one group with")} ${fmt(item.records)} ${t("条原记录。","original records.")}</p>
      ${table(["G46 · "+t("任撤一项研究","Study"),"G49 · "+t("换处理再撤号","Treatment × marker"),"G54 · "+t("任撤一份参照","Reference"),"G66 · "+t("研究与参照同撤","Both")],[["g46","g49","g54","joint"].map(k=>+item[k]?yes:no)])}</div>`}
    <div class="j-columns"><section><h3>${t("从单项检查到联合检查","From separate to joint checks")}</h3>
    <p>${t("本层原有 "+n+" 个新增唯一组。每种检验都要求完整成员与原组相同。","Start with "+n+" newly unique groups. Each check requires the original complete membership.")}</p>
    <dl class="j-bars">${[[t("任撤一项研究","Any study withdrawn"),summary.studies],[t("任撤一份参照","Any reference withdrawn"),summary.reference],
      [t("两类分别通过","Pass both separately"),summary.separate],[t("两类同时通过","Pass jointly"),summary.joint]].map(([k,v])=>
        `<div><dt>${k}</dt><dd><meter value="${v}" min="0" max="${n}" aria-label="${k}"></meter><b>${v}</b></dd></div>`).join("")}</dl>
    </section><section><h3>${t("三处交互反例","Three counterexamples")}</h3>
      ${data.interventions.map(r=>`<a class="j-index-link" href="${h(ref(66,{layer:r.layer,node:r.node}))}" ${node===r.node&&layer===r.layer?'aria-current="true"':""}><span>${level(r.layer)} · ${h(r.node)}</span> ${s("arrow",16)}</a>`).join("")}
      ${note(t("这里的零只描述新增组在所有检验中的交集。原本已唯一的组没有纳入。","Zero describes the intersection for newly unique groups. Previously unique groups are excluded."))}</section></div>
    <p>${rec(69,t("三项研究分别撤参照","Vary one reference per study"),{layer,node})}　${rec(69,t("看双撤反例","Two-reference cases"))}</p>
    <p>${rec(72,t("同一小支的参照一起撤去","Withdraw all matches in one clade"),{layer,node})}　${rec(75,t("固定可测编号再比较","Compare on shared loci"))}</p>
    ${query(lib,data,p,layer,node,item,masks)}
    <h3>${t("逐项撤去参照","Reference withdrawals")} · ${h(node)}</h3>
    <p>${t("每行保留固定的研究组合，再逐一撤去 20,475 个锚点的参照作用。无解时暂缓冲突两端，另列有多少次能满足全部要求。","For each study selection, withdraw each of 20,475 anchors as a reference. Infeasible cases defer both conflicting endpoints. The last column counts cases feasible with all constraints.")}</p>
    ${table([t("研究组合","Selection"),t("撤参照前","Before"),t("失去唯一性","No longer unique"),t("另一唯一组","Other unique set"),t("全部要求可行","Fully feasible")],
    masks.map(([m,k])=>{const c=item.conditions[m];return [k,+c.zero_same?yes:no,fmt(c.lost),fmt(c.changed),fmt(data.conditions[layer][m].hard_feasible)];}))}
    <p>${t("失去唯一性和改为另一组都相对 G40 原组统计。各次撤去共享大量材料。","Loss and replacement are measured against G40. The trials share much of their material.")}</p>
    <p>${tree(working?"g37work":"g37strict",node,t("查看 G37 锚点","View G37 anchors"))}　${rec(61,t("追查工作层冲突","Trace working-layer conflicts"))}</p>
    ${item.states?rec(77,t("比较撤去前后的海生历史","Compare marine histories under these withdrawals"),{node}):""}
    ${sourceList([40,46,49,54,66],[data])}
  </article>`;
}
