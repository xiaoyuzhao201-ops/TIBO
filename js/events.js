/** The event catalogue follows recorded edges only. Same-name matches are never placements. */
import {$,$$,h,t,tx,s,count,fold,unique,copyLink,claimLabel,eventLink,treeLink,link,
  replaceRoute,unavailable,filterNotice,iconButton,textLink,repo} from "./lib.js";
import {viewName} from "./models.js";
import {sourceNotes} from "./facts.js";

const kinds=()=>({
  marine:t("进入海洋","Marine transition"), wgd:t("基因组加倍","Genome duplication"),
  wgt:t("基因组三倍化","Genome triplication"), substitution:t("单点替换","Substitution"),
  inversion:t("倒位","Inversion"),nested_inversions:t("嵌套倒位","Nested inversions"),
  contraction:t("基因家族缩减","Gene family contraction"), morphology:t("形态变化","Morphology"),
  absence:t("未检出","Non-detection"),function:t("功能解释","Functional account")
});
const levelNames=()=>[t("序列差分","Sequence"),t("基因与基因组","Gene / genome"),
  t("分子功能","Molecular function"),t("发育与形态","Development & form"),t("生态与生活史","Ecology & life history")];
const relationship=(r,id)=>({
  includes:r.from===id?t("包含","Includes"):t("属于","Part of"),
  independent:t("独立起源","Independent"),context:t("背景关联","Context"),
  unordered:t("先后不明","Order unknown"),possible_match:t("可能对应","Possible match"),
  precedes:r.from===id?t("先于","Before"):t("晚于","After")
}[r.predicate] || r.predicate);
const titleOfLevel=r=>`L${r.level} · ${levelNames()[r.level]}`;
const scopeBadge=e=>`<span class="knowledge k-${e.knowledge}">${e.knowledge} · ${claimLabel(e.knowledge)}</span>`;
const field=(key,val)=>`<div><dt>${key}</dt><dd>${val}</dd></div>`;
const openSources=(lib,ids,label=t("查看出处","Sources"))=>`<details class="source-group"><summary>${label} · ${unique(ids).length} ${s("down",14)}</summary>
  ${sourceNotes(lib,ids)}</details>`;

function scope(lib,e) {
  const data=lib.papers, lin=lib.lineages.get(e.lineage);
  const placements=data.placements.filter(row=>row.event===e.id);
  const rows=e.taxa.map(id=>lib.taxa.get(id)).filter(Boolean);
  let body="";
  if (lin) {
    const source=lin.genealogy==="gen.kp.figure"?"figure":"li23";
    const ids=data.scope[lin.anchor];
    const known=source==="figure"?ids.filter(id=>lib.sampleMap.has(id)).length:null;
    body=`<a class="tree-placement" href="${treeLink(source,lin.anchor,{tab:"events"})}">
      ${s("tree",19)} <span><strong>${h(viewName(source))} · ${h(lin.anchor)}</strong>
      <small>${h(tx(lin.scope))}</small></span>${s("arrow",17)}</a>
      ${known===0?`<p class="notice">${t("原图中的外部对照支。此范围没有被子植物取样。","Comparison lineage outside the sampled angiosperms.")}</p>`:""}
      <details class="plain-details"><summary>${t("原图后代记录","Descendants in source")} · ${count(ids.length)} ${s("down",15)}</summary>
        <div class="member-list">${ids.map(id=>`<a href="${treeLink(source,source==="figure"?data.figure.find(r=>r[2]===id)?.[1]:id)}">
        <i>${h(data.figureSamples[id] || data.liSamples[id]?.[0])}</i><code>${id}</code></a>`).join("")}</div>
      </details>
      ${openSources(lib,lin.evidence,t("原图定位依据","Source topology evidence"))}`;
  }
  if (placements.length) body+=placements.map(row=>`<div class="placement">
    ${row.nodes.map(id=>`<a class="tree-placement" href="${treeLink(row.tree,id,{tab:"events"})}">
      ${s("tree",19)}<span><strong>${h(viewName(row.tree))} · ${id}</strong>
      <small>${h(tx(row.note))}</small></span>${s("arrow",17)}</a>`).join("")}</div>`).join("");
  if (rows.length) body+=`<div class="taxon-tags">${rows.map(r=>{
    const label=h(r.latin);
    return lib.names.has(r.latin) ? `<a href="${link("tree",{find:r.latin})}">${label} ${s("search",13)}</a>` :
      `<span>${label}</span>`;
  }).join("")}</div>
    <p class="method-note">${t("学名链接用于查找同名记录。只有上面标出来源树的条目包含树上定位。","Name links search for related labels. Only explicit source-tree placements locate events.")}</p>`;
  if (!lin && !placements.length) body+=`<p class="method-note">${t("当前未在展示树上定位。","No placement on a displayed tree.")}</p>`;
  return body;
}

function connected(lib,e) {
  const rows=lib.papers.relations.filter(r=>r.from===e.id || r.to===e.id);
  if (!rows.length) return `<p class="method-note">${t("未登记与其他事件的顺序、组成或因果关系。",
      "No ordering, composition or causal relation has been registered for this event.")}</p>`;
  return `<div class="relation-list">${rows.map(r=>{
    const other=lib.events.get(r.from===e.id?r.to:r.from);
    return `<div class="relation"><a href="${eventLink(other.id)}"><span>${relationship(r,e.id)}</span>
      <strong>${h(tx(other.title))}</strong><small>L${other.level}　${other.id}</small>${s("right",16)}</a>
      <p>${h(tx(r.note))}</p>${openSources(lib,r.evidence,t("关系依据","Relation evidence"))}</div>`;
  }).join("")}</div>`;
}

function detailRecords(lib,e) {
  const data=lib.papers;
  const changes=(e.changes || []).map(id=>data.changes.find(r=>r.id===id)).filter(Boolean);
  const structures=data.structures.filter(r=>r.events?.includes(e.id));
  const observations=(e.observations || []).map(id=>data.observations.find(r=>r.id===id)).filter(Boolean);
  const ref=key=> {
    const r=data.references.find(v=>v.id===key);
    return r?`<div class="ref-line"><code>${h(r.id)}</code> · ${h(r.accession || r.assembly || "")}<br>
      ${h(r.version)}${r.region?" · "+h(r.region):""} · ${h(r.alphabet)} · ${r.length==null?t("长度未知","Length unknown"):count(r.length)+" bp"}
      ${r.reason?"<br>"+h(tx(r.reason)):""}</div>`:h(key);
  };
  const literal=v=>v?.type==="literal"?v.value:t("未定","Unknown");
  return `${changes.map(d=>`<div class="delta">
      <p><strong>${h(literal(d.before))}　→　${h(literal(d.after))}</strong>
      <code>[${d.start}, ${d.end})　${h(d.orientation)}</code></p>
      <p>${h(d.external)} · ${h(d.system)} · ${h(d.meaning)}</p>
      ${ref(d.reference)}${openSources(lib,d.evidence,t("差分依据","Change evidence"))}</div>`).join("")}
    ${structures.map(r=>`<div class="delta">
      <h4>${h(r.id)} · ${h(r.kind)} · ${r.size?.precision==="approximate"?"≈ ":""}${r.size?.value!=null?count(r.size.value):"—"} ${h(r.size?.unit)}</h4>
      ${r.stateBefore?.type==="literal" && r.stateAfter?.type==="literal" ? `<p>${t("原报推断","Reported inference")} · <strong>${h(literal(r.stateBefore))} → ${h(literal(r.stateAfter))}</strong></p>`:""}
      <p>${h(tx(r.context))} ${h(tx(r.uncertainty))}</p>
      ${r.reportedPoint?`<p>${t("原文位置","Reported position")} · ${r.reportedPoint.position} (${h(r.reportedPoint.origin)})</p>`:""}
      ${r.references.map(ref).join("")}${openSources(lib,r.evidence,t("结构依据","Structural evidence"))}</div>`).join("")}
    ${!changes.length && !structures.some(a=>a.stateBefore?.type==="literal" && a.stateAfter?.type==="literal") ? `<p class="method-note">${t("没有可直接展开的逐位点前后态。","No explicit site-level before/after pair is available.")}</p>`:""}
    ${observations.length? `<details class="plain-details observations"><summary>${t("观测记录","Observations")} · ${observations.length}${s("down",15)}</summary>
      ${observations.map(r=>`<div class="observation">
        <h4><i>${h(lib.taxa.get(r.taxon)?.latin)}</i> · <code>${h(r.id)}</code></h4>
        <p>${h(r.trait)} · ${h(r.value)}　${h(r.material)}</p>
        <p class="method-note">${h(tx(r.note))}</p>
        ${openSources(lib,r.evidence,t("观测依据","Observation evidence"))}</div>`).join("")}</details>`:""}`;
}

class Events {
  init(lib,p,signal) {
    this.lib=lib;
    if (p.id && !lib.events.has(p.id)) return unavailable("events",p.id);
    this.active=lib.events.get(p.id) || lib.events.get("e01");
    this.entries=lib.papers.events.map(e=>{
      const src=lib.lineages.get(e.lineage);
      const terms=[e.id,e.kind,e.reportedAs,e.lineage,src?.anchor,e.title.zh,e.title.en,e.claim.zh,e.claim.en,...e.evidence];
      for (const id of e.taxa) {
        const item=lib.taxa.get(id);
        terms.push(item.latin,item.label.zh,...item.aliases);
      }
      if (src) for (const id of lib.papers.scope[src.anchor]) terms.push(id,lib.papers.figureSamples[id],lib.papers.liSamples[id]?.[0]);
      return {e,terms:fold(terms.join(" "))};
    });
    this.build();
    const grade=$("#event-type"), level=$("#event-level"), search=$("#event-search");
    if (p.level && [...level.options].some(o=>o.value===p.level)) level.value=p.level;
    if (p.grade && [...grade.options].some(o=>o.value===p.grade)) grade.value=p.grade;
    search.value=p.q || "";
    const filter=()=>this.update();
    level.addEventListener("change",filter,{signal});
    grade.addEventListener("change",filter,{signal});
    search.addEventListener("input",filter,{signal});
    $("#main").addEventListener("click",evt=>{
      const el=evt.target.closest("[data-entry]");
      if (el) {
        this.active=lib.events.get(el.dataset.entry);
        this.update();
        if (innerWidth<800 || $("#event-body").getBoundingClientRect().top<0) $("#event-body").scrollIntoView({block:"start"});
      }
      if (evt.target.closest("[data-act=copy]")) copyLink();
      if (evt.target.closest("[data-act=reset]")) {
        level.value="";grade.value="";search.value="";this.update();
      }
    },{signal});
    this.update(true,!!p.id);
    if (p.id && innerWidth<800) $("#event-body").scrollIntoView({block:"start"});
  }

  build() {
    $("#main").innerHTML=`<section class="shell series events">
    <div class="intro-row"><div class="head-left"><h1>${t("演化事件","Evolutionary events")}</h1>
      <p class="scope">${t("285 条 TEL 记录 · 20 条事件关系 · 研究假说与已定位差分分别标注。",
        "285 TEL records · 20 event relations · Hypotheses and mapped changes are identified separately.")}</p>
      </div>${textLink(repo+"/tree/main/docs/tel",t("阅读 TEL 规范","Read TEL"),"btn")}</div>
    <div class="reading">
      <aside class="index-column">
        <label class="mini-input">${s("search",18)}<input id="event-search" type="search" autocomplete="off" aria-label="${t("搜索事件","Search events")}" placeholder="${t("事件、物种或编号","Event, taxon or ID")}"></label>
        <div class="index-controls">
          <select id="event-level" aria-label="${t("事件层级","Event level")}"><option value="">${t("全部层级","All levels")}</option>
          ${levelNames().map((v,i)=>`<option value="${i}">L${i} · ${v}</option>`).join("")}</select>
          <select id="event-type" aria-label="${t("证据状态","Evidence status")}"><option value="">${t("全部状态","All statuses")}</option>
            <option value="A">A · 19</option><option value="B">B · 265</option><option value="C">C · 1</option></select>
        </div>
        <div class="index-count"></div><div class="index-list" id="event-index"></div>
      </aside>
      <article id="event-body"></article>
    </div></section>`;
  }
  update(enter=false,lock=false) {
    const level=$("#event-level").value, grade=$("#event-type").value, term=$("#event-search").value, q=fold(term);
    const list=this.entries.filter(({e,terms})=>(!level || e.level===+level) && (!grade || e.knowledge===grade) &&
        (!q || terms.includes(q))).map(r=>r.e);
    if (lock && !list.includes(this.active)) {
      $("#event-level").value=$("#event-type").value=$("#event-search").value="";
      this.update(true);
      filterNotice($("#event-body"));
      return;
    }
    if (!list.includes(this.active) && list.length) this.active=list[0];
    const e=this.active, area=$("#event-index"),before=area.scrollTop;
    $(".index-count").innerHTML=`<span>${list.length} ${t("条事件","events")}</span>
      <button class="text-btn" data-act="reset">${t("重置","Reset")}</button>`;
    area.innerHTML=list.map(r=>`<button data-entry="${r.id}" class="index-item" aria-pressed="${e===r}">
      <span><code>${h(r.id)}</code><small>L${r.level} · ${r.knowledge}</small></span>
      <b>${h(tx(r.title))}</b></button>`).join("");
    area.scrollTop=before;
    const active=$("[aria-pressed=true]",area);
    if (active && (enter || active.offsetTop-before<0 || active.offsetTop-before>area.clientHeight-active.clientHeight))
      area.scrollTop=active.offsetTop-26;
    const body=$("#event-body"),lib=this.lib;
    if (!list.length) {
      replaceRoute("events",{grade,level,q:term});
      document.title=t("无匹配事件","No matching events")+" · TIBO";
      body.innerHTML=`<p class="empty-note">${t("未找到记录。请更换关键词或重置筛选条件。","No match. Change terms or reset the filters.")}</p>`;
      return;
    }
    replaceRoute("events",{id:e.id,grade,level,q:term});
    document.title=tx(e.title)+" · TEL · TIBO";
    const extra=lib.papers.placements.filter(r=>r.event===e.id).flatMap(r=>r.evidence);
    const ev=unique([...e.evidence,...extra,...(e.times||[]).flatMap(t=>t.evidence || [])]);
    body.innerHTML=`<div class="paper-head">
        <div class="index-meta"><span>TEL　/　${h(e.id)}</span>${scopeBadge(e)}${iconButton("copy","link",t("复制事件链接","Copy event link"))}</div>
        <h2>${h(tx(e.title))}</h2>
        <div class="small">${titleOfLevel(e)}　/　${kinds()[e.kind]}${e.reportedAs?" · "+h(e.reportedAs):""}</div>
        <p class="claim">${h(tx(e.claim))}</p>
        ${["e01","e02","e03"].includes(e.id)?`<a class="more" href="${link("research",{study:65})}">${t("比较海生转变的并列解释","Compare tied histories of marine transitions")} ${s("arrow",16)}</a>`:""}
        <div class="gap-note"><b>${t("证据边界","Limits")}</b><span>${h(tx(e.gap))}</span></div>
        ${e.times?e.times.map(tm=>`<p>${h(tm.model)} · <b>${tm.estimate} Ma</b>
          ${tm.interval?" · "+tm.interval+"　"+tm.younger+"–"+tm.older+" Ma":""}</p>`).join(""):""}
      </div>
      <div class="paper-section"><h3>${t("取样与位置","Scope and placement")}</h3>${scope(lib,e)}</div>
      <div class="paper-section"><h3>${t("相关事件","Related events")}</h3>
        ${connected(lib,e)}</div>
      <div class="paper-section"><h3>${t("遗传变化与观测","Genetic changes and observations")}</h3>
        ${detailRecords(lib,e)}</div>
      <div class="paper-section"><h3>${t("事件证据","Event sources")} · ${ev.length}</h3>
        ${sourceNotes(lib,ev)}
        <p class="method-note">${t("A、B、C 描述遗传解释的完整度。记录中的 AI 核对状态不表示同行评议。",
          "A, B and C describe completeness of genetic interpretation. AI checks do not imply peer review.")}</p></div>`;
  }
}
export function render(lib,p,signal) {new Events().init(lib,p,signal);}
