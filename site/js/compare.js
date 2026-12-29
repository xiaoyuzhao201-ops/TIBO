import {t, tx, h, $, s, count, pct, stateText, dec, eventLink, treeLink, iconButton, unique} from "./lib.js";
import {viewName, mrca, ancestors, contextNode, mainViews, allViews, isView} from "./models.js";
import {layerKeys} from "./layers.js";
import {eventRows,related} from "./facts.js";

export function matchMembers(from,node,to,allowUnits=false) {
  if (!node) return {members:[],matched:0,withUnits:false};
  const uniqueTips = new Set();
  let matched = 0, withUnits = false;
  // A unit can split or merge across registrations. Do not complete an
  // unmatched record with an association from another edition.
  const needRecords = (from.layer || to.layer) && (from.joint || to.joint);
  const records = new Set();
  const byTaxon = new Map(to.leaves.filter(n=>n.taxon).map(n=>[n.taxon.id,n]));
  for (let i=node.first;i<=node.last;i++) {
    const tip=from.leaves[i];
    if (needRecords) for (const r of tip.records) records.add(r.id);
    const direct = unique(tip.records.map(r=>to.byRecord.get(r.id)));
    if (!direct.length && tip.taxon && byTaxon.has(tip.taxon.id)) direct.push(byTaxon.get(tip.taxon.id));
    if (!direct.length && allowUnits && from.registry===to.registry) {
      const alt = tip.records.flatMap(r=>from.registry.units.get(r.unit)).map(r=>to.byRecord.get(r.id)).filter(Boolean);
      if (alt.length) {withUnits=true;direct.push(...alt);}
    }
    if (direct.length) {matched++; direct.forEach(n=>uniqueTips.add(n));}
  }
  const members = [...uniqueTips];
  const exactRecords=!needRecords || (records.size>0 && members.every(t=>t.records.every(r=>records.has(r.id))) &&
    members.reduce((n,t)=>n+t.records.length,0)===records.size);
  return {members,matched,withUnits,exactRecords,common:mrca(members)};
}

const entry = (app,n,ancestor) => {
  const {tree,lib} = app;
  const {direct,inherited}=related(lib,n);
  const label = n.leaf?n.name:tree.label(n,true);
  const path=ancestors(n).slice(ancestor.depth+1);
  const evidence=path.flatMap(n=>n.events);
  const states=lib.papers.states.filter(r=>r.subject===n.id || (n.taxon && r.subject===n.taxon.id));
  return `<div class="compare-one">
    <button class="title-link" data-act="locate" data-id="${h(n.id)}">${h(label)} ${s("arrow",15)}</button>
    <div class="small">${h(n.id)} · ${count(n.size)} ${t("个末端","tips")}</div>
    <p>${t("到共同祖先","To MRCA")} · ${path.length} ${t("条保留边","retained edges")}</p>
    ${n.times ? `<p>${t("分支时长合计","Path duration")} · ${dec(app.plot.age(ancestor)-app.plot.age(n))} Ma</p>`:""}
    ${states.length?`<p>${states.map(r=>h(r.trait)+" · "+h(stateText(r.value))).join("<br>")}</p>`:""}
    <details class="plain-details"><summary>${t("查看路径","Inspect path")} ${s("down",16)}</summary>
      <ol class="path-list">${[ancestor,...path].map(v=>`<li><button data-act="locate" data-id="${v.id}">
      ${h(v.leaf?v.name:(v.code||v.id))} · ${count(v.size)}</button></li>`).join("")}</ol>
    </details>
    ${eventRows(lib,evidence)}
  </div>`;
};

export function compareDialog(app) {
  const {tree,lib}=app;
  const items=app.comparing.map(k=>tree.get(k)).filter(Boolean);
  const common=mrca(items);
  const candidates=items.flatMap(n=>ancestors(n).flatMap(p=>p.events));
  const shared=ancestors(common).flatMap(n=>n.events);
  const independent=lib.papers.relations.filter(r=>r.predicate==="independent" && candidates.includes(r.from) &&
    candidates.includes(r.to) && items.some(n=>ancestors(n).some(v=>v.events.includes(r.from)) &&
      !ancestors(n).some(v=>v.events.includes(r.to))) &&
      items.some(n=>ancestors(n).some(v=>v.events.includes(r.to)) && !ancestors(n).some(v=>v.events.includes(r.from))));
  return `<div class="compare-view">
    <div class="dialog-head"><h2>${t("类群比较","Compare groups")}</h2>${iconButton("dismiss","close",t("关闭","Close"))}</div>
    <div class="compare-choices">
    ${items.map(n=>`<button class="chosen-item" data-act="compare-drop" data-id="${h(n.id)}">
      ${h(n.leaf?n.name:tree.label(n))} ${s("close",14)}</button>`).join("")}
    <button class="btn" data-act="find-next">${s("plus",15)} ${t("再选取样或分支","Add selection")}</button>
    </div>
    ${items.length<2?`<p>${t("请在同一棵树上选择两个或更多末端或分支。","Select at least two tips or clades on this tree.")}</p>`:
    `<div class="mrca"><div class="eyebrow">${viewName(tree.key)} · ${t("最近共同祖先","Most recent common ancestor")}</div>
      <h3>${h(tree.label(common,true))}</h3>
      <p><code>${h(common.id)}</code>　${count(common.size)} ${t("个后代末端","descendant tips")}
      ${common.times ? " · "+h(common.times[app.model].model)+" · "+dec(app.plot.age(common))+" Ma" : ""}
      ${common.q1!= null ? " · q₁ "+pct(common.q1) : ""}</p>
      <button class="btn primary" data-act="locate-mrca" data-id="${h(common.id)}">
        ${s("target",16)}${t("在树上定位","Locate on tree")}</button></div>
    ${tree.network.length?`<p>${t("共同祖先与路径采用主继承骨架。γ 次要边只在图上标出。","MRCA and paths use the primary backbone. Minor inheritance is visualized separately.")}</p>`:""}
    <div class="compare-grid">${items.map(n=>entry(app,n,common)).join("")}</div>
    <h4>${t("共同路径上的事件假说","Hypotheses on the shared path")}</h4>
    ${shared.length?eventRows(lib,shared):`<p>${t("当前树的共同路径上没有直接定位的事件。","No events placed directly on the shared path of this tree.")}</p>`}
    ${independent.length ? `<h4>${t("文献提出的独立起源","Proposed independent origins")}</h4>
      ${independent.map(r=>`<p><a href="${eventLink(r.from)}">${h(tx(lib.events.get(r.from).title))}</a>
        / <a href="${eventLink(r.to)}">${h(tx(lib.events.get(r.to).title))}</a> · ${h(tx(r.note))}</p>`).join("")}`:""}
    <p class="muted">${t("保留边数随折叠规则变化。共同路径上的事件仍需证据确认是否传给各后代。未定位的同名事件不参与比较。",
      "Edge counts depend on contractions. An ancestral hypothesis does not establish retention by descendants. Name-only links are excluded.")}</p>
    <h4>${tree.study?t("按分类单元编号对照其他树","Compare by taxon ID on other trees"):t("按登记材料对照其他树","Compare by registration on other trees")}</h4>
    <div id="versions"><button class="btn" data-act="versions">${s("layers",17)} ${t("检查取样范围与共同祖先","Check coverage and common ancestors")}</button></div>`}
    <div class="dialog-bottom"><button class="text-btn" data-act="compare-clear">${t("清空比较","Clear selections")}</button>
    <button class="btn" data-act="copy">${s("link",15)} ${t("复制比较链接","Copy comparison link")}</button></div></div>`;
}

export async function versions(app) {
  const {tree,lib}=app;
  const target=$("#versions");
  const items=app.comparing.map(id=>tree.get(id));
  const common=mrca(items);
  const choices=tree.study?["ma07","ma10","ch18","pa14","h0","h1","h2","pa70"]:
    [...layerKeys,"g25work","g25strict","g24work","g24strict","working","challenged","published","g11loci","kew4","nuclear","joint","stable","dates"];
  target.innerHTML = `<div class="review-rows"></div><p class="muted">${t(
    "投影整个共同祖先范围。同版可按登记单位对应，跨版只用原记录。涉及新全登记树时另核原记录集合。TEL 案例只按原分类单元编号对应。",
    "Project the full MRCA. Unit matching stays within a registry. Across editions use original records only. New all-unit comparisons also check record sets. TEL trees use their taxon IDs.")}</p>`;
  const wrap=$(".review-rows",target);
  for (const key of choices) {
    if (key===tree.key) continue;
    if (app.signal.aborted || !target.isConnected) return;
    if (tree.layer || layerKeys.includes(key)) await new Promise(resolve=>setTimeout(resolve,0));
    if (app.signal.aborted || !target.isConnected) return;
    const dest=await lib.tree(key);
    const match=matchMembers(tree,common,dest,true);
    const n=match.common, extra=n?n.size-match.members.length:null;
    const coverage=count(match.matched)+"/"+count(common.size);
    const children=items.map(item=>matchMembers(tree,item,dest,true));
    const intact=children.every((m,i)=>m.common && m.exactRecords && m.matched===items[i].size &&
      m.common.size===m.members.length && m.members.length===items[i].size);
    const marks=children.map(m=>m.common?.id);
    const transferable=intact && unique(marks).length===items.length;
    const kind=tree.study ? t("分类单元","Taxa") : t("来源末端","Source tips");
    const message=n?kind+" "+coverage+" · "+(extra?("+"+count(extra)+t(" 个额外末端"," extra tips")):
      match.matched===common.size && match.exactRecords?t("共同范围完整","Full MRCA scope"):t("部分对应","Partial match"))+
      (match.exactRecords?"":t(" · 原记录集合不同"," · Different record sets"))+
      (transferable?"":t(" · 所选组未完整重现"," · Selected groups not recovered")):
      tree.study ? t("无同编号单元","No matching taxon IDs") : t("无共同材料","No shared records");
    const payload = transferable ? {compare:marks.join(","),dialog:1}: {};
    wrap.insertAdjacentHTML("beforeend",`<div>
      <span>${h(viewName(key))}<small>${h(message)}</small></span>
      ${n?`<a href="${treeLink(key,n.id,payload)}" class="more">${h(n.code || n.id)} ${s("arrow",14)}</a>`:""}
      </div>`);
  }
}
