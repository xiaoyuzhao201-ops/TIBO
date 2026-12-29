import {t,tx,lang,h,$,s,count,pct,dec,textLink,iconButton,stateText,studyName,
  reviewLink,caseLink,treeLink,eventLink,link,commons,repo,unique} from "./lib.js";
import {viewName,ancestors} from "./models.js";

import {disputeText,researchLink,memberLink} from "./layers.js";

const fact = (name,value) => `<div class="fact"><dt>${name}</dt><dd>${value}</dd></div>`;
const code = x => `<code>${h(x)}</code>`;
const note = txt => `<p class="aside-note">${txt}</p>`;
const rank = (tree,k) => `<button class="rank-link" data-act="rank" data-id="${h(k)}">${h(tree.rankName(k))}</button>`;
const check = yes => yes ? s("check",15) : "—";

export function sourceNotes(lib, ids=[]) {
  const uniqueIds = unique(ids);
  if (!uniqueIds.length) return "";
  return uniqueIds.map(key=>{
    const e=lib.evidence.get(key), src = lib.sources.get(e?.source);
    if (!src) return `<p>${h(key)}</p>`;
    return `<details class="evidence-item"><summary><span>${h(e.source)} · ${h(e.where)}</span>${s("down",15)}</summary>
      <p>${h(tx(e.note))}</p>
      <div class="small">${h(e.basis)} · ${h(e.stance)} · ${h(e.review)} · ${h(e.id)}</div>
      <p class="source-ref">${textLink(src.url,src.title)}<br>${h(src.authors)} · ${src.year}</p>
      <div class="small">${h(src.license)}</div>
      </details>`;
  }).join("");
}

export function eventRows(lib, ids) {
  return unique(ids).map(id=>{
    const e=lib.events.get(id);
    return `<a class="event-line" href="${eventLink(id)}"><span>
      <small>TEL · L${e.level} · ${h(e.id)}</small>${h(tx(e.title))}
      ${id==="e05" ? `<small>${t("仅覆盖作者点名的 5 种。Ma 扩展图的 3 个补绘末端 s05、s07、s08 不在此项证据范围内。","Only the five named species are in scope. Added tips s05, s07 and s08 in Ma’s expanded tree fall outside the claim.")}</small>` : ""}
      </span>${s("right",16)}</a>`;
  }).join("");
}
export function related(lib,n) {
  const records = unique([n.sample,...n.records.map(r=>r.sample)]);
  const labels = unique([n.name,...n.records.map(r=>r.name)]);
  const direct = unique(n.events);
  const scope = unique(records.flatMap(x=>lib.recordEvents.get(x)||[])).filter(id=>!direct.includes(id));
  const inherited = unique(ancestors(n).slice(0,-1).flatMap(a=>a.events));
  const name = unique(labels.flatMap(x=>lib.eventTags.get(x)||[]))
    .filter(id=>!direct.includes(id) && !scope.includes(id) && !inherited.includes(id));
  return {direct,scope,name,inherited,all:unique([...direct,...scope,...name,...inherited])};
}

function events(app,n,context) {
  const {tree,lib} = app;
  const rows = [];
  const include = (title,ids,comment) => {
    if (!ids.length) return;
    rows.push(`<h4>${title}</h4>${comment?note(comment):""}${eventRows(lib,ids)}`);
  };
  include(t("直接定位","Direct placements"),context.direct);
  include(t("祖先路径上的假说","Hypotheses on the path"),context.inherited,
    t("位于当前研究的祖先边，未检验其后是否保留。","On ancestral branches of this study. Persistence is untested."));
  include(t("原研究涵盖此取样","Sample in source scope"),context.scope.filter(id=>!context.inherited.includes(id)),
    t("按原研究材料号对应。位置只在来源树上解释。","Linked by source sample ID. Positions belong to the source tree."));
  include(t("同名文献记录","Same-name records"),context.name,
    t("仅按学名关联，不能据此在本树定位事件。","A matching name alone cannot place these events here."));
  if (!n.leaf && n.eventCount>n.events.length) {
    const below = tree.nodes.filter(k=>k!==n && k.first>=n.first && k.last<=n.last && k.events.length);
    include(t("后代分支","Descendant placements"),below.flatMap(k=>k.events));
  }
  if (tree.key==="li23") {
    const conflict=lib.papers.conflicts[n.id];
    if (conflict) rows.push(`<h4>${t("标记冲突","Inconsistent annotation")}</h4>`+
      note(h(tx(lib.evidence.get(conflict).note)))+sourceNotes(lib,[conflict]));
    rows.push(note(t("Li 等的图 2 有 8 个倒位标记。5 个与正文相符，另 3 个的 V、VI 型标注冲突，暂不列为事件。",
      "Of eight inversion markers in Li et al. Fig. 2, five agree with the text. Three conflicting V/VI assignments remain outside the event list.")));
  }
  if (!rows.length) rows.push(note(t("这条边暂无已定位事件。未记录不代表从未发生。","No event placed on this edge. An empty record cannot establish absence.")));
  return rows.join("") + `<a class="more" href="${link("events")}">${t("查询全部事件","Browse all events")} ${s("arrow",16)}</a>`;
}

function metrics(tree,n) {
  const entries=[];
  if ((tree.anchor || tree.g11) && n.parent) {
    entries.push([t("逐位点平均 q₁","Mean per locus q₁"),n.q1],
      [t("撤一最低值","Minimum after deletion"),n.min]);
    if (tree.anchor) entries.push([t("整枝一致 gCF","Whole-branch gCF"),n.gcf],
      [t("四叶合并比例","Pooled quartets"),n.pooled]);
  }
  const bars=entries.map(([k,n])=>`<div class="metric"><span>${k}</span><b>${pct(n,2)}</b>
    <div class="track"><i style="width:${Math.max(0,n*100)}%"></i></div></div>`).join("");
  if (!bars) return "";
  return `<div class="metric-block">${bars}</div>${note(t(
    "各指标分母不同，不能合并成一个概率。撤一值为依次去掉一个有效位点后的最低均值。",
    "These measures use different denominators. The deletion minimum removes each usable locus in turn."))}`;
}

function samplePanel(app,n,naming=false) {
  const {tree,lib} = app;
  const r = n.records[0], k=tree.key;
  const tags = n.taxon?.family ? [lib.taxa.get(n.taxon.family)?.latin] : [];
  const selected = r && !tree.joint;
  const unitView=tree.layer?.wholeKey || "joint";
  const item = n.records.map(rec=> {
    const warning = rec.flag || rec.refConflict;
    const issueText = rec.flag && rec.refConflict ? t("材料及标签待核","Material & label review") :
      rec.flag ? t("材料待核","Material review") : t("标签有分歧","Label disagreement");
    const acc = rec.accession;
    const url = /^GC[FA]_\d+\.\d+$/.test(acc)? "https://www.ncbi.nlm.nih.gov/datasets/genome/"+acc+"/" :
      /^[ESD]R[RS]\d+$/.test(acc) ? "https://www.ebi.ac.uk/ena/browser/view/"+acc : "";
    return `<dl class="sample-data">
      ${fact(t("取样","Sample"),`<a href="${treeLink(rec.study,rec.id)}">${h(studyName(rec.study))} · ${code(rec.sample)} ${s("arrow",12)}</a>`)}
      ${tree.layer?fact(t("原记录","Original record"),code(rec.id)):""}
      ${acc?fact(t("登记号","Accession"),url?textLink(url,acc):code(acc)):""}
      ${n.records.length>1?fact(t("原标签","Label"),h(rec.name)):""}
      ${warning?fact(t("备注","Review"),`<span class="warn">${issueText}</span>`):""}
      </dl>`;
  }).join("");
  let more="";
  if (selected) {
    more=`<div class="related-links">
      <a href="${treeLink(unitView,r.unit)}">${t("查看取样单位","View sampling unit")} ${s("right",15)}</a>
      ${lib.names.get(r.name).length > 1 ? `<button data-act="same" data-id="${h(r.name)}">${t("同名记录","Same label")} · ${lib.names.get(r.name).length} ${s("search",15)}</button>`:""}
    </div>`;
  }
  const label = lib.vernacular(n.name);
  const [verified,source,url] = lib.chinese.get(n.name) || [];
  let attribution="";
  if (verified) attribution = textLink(url,source);
  else if (label.trusted) attribution = t("TEL 名称记录","TEL name record");
  else if (label.zh && label.wd) attribution = textLink("https://www.wikidata.org/wiki/"+label.wd,"Wikidata");
  const names = unique(n.records.map(rec=>rec.accepted));
  const alt=label.aliases.filter(q=>q!==label.zh);
  if (!naming) return item + (n.taxon ? `<dl>${fact(t("标签","Taxon"),h(n.taxon.latin))}${fact(t("来源图","Source tree"),tree.study.short)}
    ${tags.length?fact(t("科名","Family"),h(tags.join(" / "))):""}</dl>`:"") +
    (!r && n.sample ? `<dl>${fact(t("图中编号","Figure ID"),code(n.sample))}${k==="li23"?fact(t("登记号","Accession"),code(lib.papers.liSamples[n.sample][1])):""}</dl>`:"");
  return more + `<div class="synonyms">
      <h4>${t("名称、异名与出处","Names and sources")}</h4>
      ${attribution?note(t("中名取自 ","Chinese label from ")+attribution):""}
      ${alt.length?note(h(alt.join(" · "))):""}
      ${names.length?'<div class="name-list">WCVP v16</div>':""}
      ${!names.length && r?note(t("未取得唯一的 WCVP 对应。","No unique WCVP match.")):""}
      ${sourceNotes(lib,n.taxon?.evidence || lib.catalog.labels[n.name]?.[2])}</div>`;
}

function branchPanel(app,n) {
  const {tree,lib}=app;
  const info = n.data;
  const metadata = [];
  if (tree.layer && n.parent) {
    if (n.target) metadata.push(fact(t("锚点目标","Anchor target"),code(n.target)));
    const status=n.status==="one"?t("唯一","Unique"):n.status==="none"?t("无解","Infeasible"):t("多解","Multiple");
    metadata.push(fact(t("G28 完整成员","G28 full membership"),status));
    if (tree.layer.study===40) metadata.push(fact(t("G40 条件成员","G40 conditional membership"),t("唯一","Unique")));
    if (n.shown!=null) metadata.push(fact(t("历史树显示","Shown historically"),n.shown?t("是","Yes"):t("否","No")));
  }
  if (n.code) metadata.push(fact(t("原枝号","Source node"),code(n.code)));
  if (n.loci!=null) metadata.push(fact(t("四侧可测位点","Usable loci"),count(n.loci)+" / 353"));
  if (n.views!=null) metadata.push(fact(t("全材料视图","Full-panel views"),n.views+" / 16"));
  if (tree.g11 && n.parent) metadata.push(fact(t("半集留出","Held-out halves"),"2 / 2"));
  if (n.parent && tree.anchor) {
    metadata.push(fact(t("稳健的起点","Robust starts"),n.starts+" / 3"));
    metadata.push(fact(t("撤一仍必选","Required after deletion"),n.forced+" / 353"));
  }
  let top = "";
  if (tree.layer) {
    if (n.dispute) top=`<a class="challenge-link" href="${h(researchLink(tree,n.code))}">
      ${disputeText(n.dispute)} · G${tree.layer.study} ${s("arrow",16)}</a>`;
    if (tree.layer.study===40) {
      top+=note(tree.layer.strict?t("严格层按全部分半要求求解。","Strict layer with all split-half constraints."):
        t("工作层有 19 对要求冲突。此树暂缓了 22 个冲突端点。","19 conflicting pairs. The working tree defers 22 endpoints."));
      if (n.status==="many") top+=`<a class="more" href="${link("research",{study:66,node:n.code,layer:tree.layer.level})}">${t("撤去研究或参照","Withdraw a study or reference")} ${s("arrow",14)}</a>`;
    } else if (tree.layer.study===37 && n.parent && !n.dispute) {
      top+=`<a class="more" href="${h(researchLink(tree,n.code))}">${t("查看跨版判读","Track across releases")} ${s("arrow",14)}</a>`;
    }
    const dest=memberLink(tree,n);
    if (dest) top+=`<a class="more" href="${h(dest)}">${tree.joint?t("查看锚点组","View anchors"):t("查看全登记组","View all units")} ${s("arrow",14)}</a>`;
    if (!n.parent && tree.key==="g27work") top+=note(t("保留的锚点组与 G25 工作层相同，取样配对和证据已更新。","Same anchor clades as G25 working, with updated pairing and evidence."));
  } else if (tree.latest && n.review) {
    top=`<a class="challenge-link" href="${reviewLink(n.code)}">
    ${t("比较近邻与全范围","Exterior comparison")} · ${n.review.contexts} ${t("项","tests")} ${s("arrow",16)}</a>`;
  } else if (n.case || n.conflicts) {
    top = n.case ? `<a class="challenge-link" href="${caseLink(n.code)}">
      ${t("与发表树有分歧","Published conflict")} · ${n.case.comparisons} ${t("项比较","tests")} ${s("arrow",16)}</a>` :
      note(t("原登记下有发表树分歧。","Published conflict under the earlier registration.")+h(n.conflicts));
  }
  if (info?.disputed) top+=note(t("文献之间有竞争解释。","Alternative interpretations exist."));
  const examples = [tree.leaves[n.first],tree.leaves[n.last]];
  return top + `<dl>${metadata.join("")}</dl>` + metrics(tree,n) +
    `<h4>${t("后代取样举例","Example tips")}</h4><div class="sample-list">
    ${examples.map(v=>`<button data-act="locate" data-id="${h(v.id)}"><i>${h(v.name)}</i>${s("right",14)}</button>`).join("")}</div>` +
    (n.families ? note(t("参考科名 · ","Family labels · ")+n.families.map(k=>rank(tree,k)).join(" · ")):"") +
    note(t("标签只描述所含取样。折叠表示当前资料未拆分这些分支。","Labels describe sampled members. A polytomy can mark unresolved relationships."));
}

function factsPanel(app,n) {
  const {lib,tree} = app;
  const parts=[];
  const focus = n.leaf && n.parent ? n.parent : n;
  if (tree.layer) {
    if (focus.code && focus.parent) parts.push(`<a class="more" href="${h(researchLink(tree,focus.code))}">G${tree.layer.study} · ${h(focus.code)} ${s("arrow",14)}</a>`);
    if (tree.layer.study===40) parts.push(note(t("G40 在 22,005 个登记单位中只画当前条件下完整成员唯一的组。原登记仍可查。","G40 displays groups with unique membership among all 22,005 registered units under the specified constraints.")));
    else if (tree.joint) parts.push(note(t("G27 登记含 22,005 个单位、30,770 条原记录。内枝只显示在相应 G28 层和 18 棵历史树约束下完整成员唯一的锚点组。发表树分歧指向锚点。","The G27 registry has 22,005 units and 30,770 original records. Clades require unique full membership under the corresponding G28 layer and 18 historical trees. Published conflicts refer to anchors.")));
    else parts.push(note(t("以下指标来自 G10 原枝和 G27 登记的原四侧复核。后续筛选结果另见相应研究。","The following metrics refer to the G10 edge and original four-side review under G27 registration. See the respective study for subsequent screens.")));
  }
  if (tree.anchor && focus.parent) {
    if (focus!==n) parts.push(`<h4>${t("最近保留的上级分支","Nearest retained parent")}</h4>
      <button class="more" data-act="locate" data-id="${focus.id}">${h(focus.code)} · ${count(focus.size)} ${t("份取样","tips")} ${s("arrow",15)}</button>`);
    parts.push(metrics(tree,focus));
    parts.push(`<h4>${t("原四侧的位点复核","Original four-side tests")}</h4><dl>`);
    const voteLabels={
      absent:t("缺少原分支","Absent edge"),changed_sister:t("姊妹侧改变","Sister changed"),
      unseen:t("无可测位点","Unobserved"),undecided:t("未决","Open"),
      ab:t("同向","Agrees"),ac:t("反向 AC","Opposes AC"),bc:t("反向 BC","Opposes BC")
    };
    lib.anchor.tests.forEach((k,i)=>{
      const value=lib.anchor.votes[Number(focus.outside[i])];
      parts.push(fact(code(k),h(voteLabels[value])));
    });
    parts.push("</dl>");
    if (focus.review) parts.push(`<a class="more" href="${reviewLink(focus.code)}">G25 · ${t("第四区与分歧","Exterior comparisons")} ${s("arrow",14)}</a>`);
    if (focus.case) parts.push(`<a class="more" href="${caseLink(focus.code)}">G23 · ${t("查看直接比较","See direct challenges")} ${s("arrow",14)}</a>`);
  }
  if (tree.joint && !tree.layer) {
    parts.push(note(t("按严格登记映射 4 项研究的材料。稳定性用两套登记各 8 种位置处理的成员交集检验。",
      "Four nuclear panels are linked by registration. Stability uses two registries and eight placements per registry.")));
  }
  if (tree.g11) parts.push(note(t("G11 单独重建两半位点，并在对侧检查全部并列解的相邻四侧。","G11 refits both halves, testing all optimal neighbourhoods on held-out loci.")),
    textLink(repo+"/tree/main/study/g11",t("G11 研究记录","G11 study")));
  for (const edge of tree.network) {
    parts.push(`<h4>${t("次要继承边","Minor inheritance edge")} · γ = ${edge.gamma}</h4>
      <p><code>${edge.donor} → ${edge.recipient}</code></p>
      ${note(h(edge.model)+" · "+h(tx(edge.note)))}`);
  }
  parts.push(`<h4>${t("分化时间","Divergence time")}</h4>`);
  if (!n.times || n.leaf) parts.push(note(n.leaf?t("单份取样没有独立的分化年龄。","A single tip has no divergence estimate.") :
    t("未在该分支上估计。其他树的年龄保留在原树上。","No estimate for this branch. Ages stay with their source tree.")));
  if (n.times && !n.leaf) parts.push(n.times.map(q=>`<p>${h(q.model)} · <b>${dec(q.estimate)} Ma</b>${q.interval?
    `<br>${q.interval} · ${dec(q.younger)}–${dec(q.older)} Ma`:""}</p>`).join(""));
  const states=lib.papers.states.filter(r=>r.subject===n.id || r.subject===n.taxon?.id);
  if (states.length) parts.push(`<h4>${t("记录与重建","States")}</h4>`+states.map(q=> {
    const model=lib.papers.reconstructions.find(r=>r.id===q.reconstruction);
    return `<p>${h(q.trait)} · ${h(stateText(q.value))}</p>` + note(h(tx(q.note))) + (model?note(h(tx(model.assumptions))):"");
  }).join(""));
  if (n.metrics?.some(([,v])=>v!=null)) parts.push(`<h4>${t("原树指标","Source metrics")}</h4><dl>${n.metrics.map(([key,v])=>fact(h(key),dec(v,5))).join("")}</dl>`);
  const local=lib.papers.metrics.filter(m=>m.target===n.id);
  if (local.length) parts.push(`<dl>${local.map(m=>fact(h(m.measure),dec(m.value,5))).join("")}</dl>`);
  parts.push(sourceNotes(lib,[...(tree.study?.evidence || []),...n.times?.flatMap(o=>o.evidence || [])||[],
    ...tree.network.flatMap(o=>o.evidence),...local.flatMap(o=>o.evidence),...states.flatMap(o=>o.evidence)]));
  parts.push(`<a class="more" href="${link("about")}">${t("方法和来源","Methods and sources")} ${s("arrow",14)}</a>`);
  return parts.join("");
}

export function panel(app) {
  const {tree,lib,selected:n} = app, box=$("#details");
  const context=related(lib,n), plate=n.leaf && n.name==="Zostera marina";
  const local=n.leaf ? tree.tipLabel(n) : "";
  const english=n.leaf ? lib.vernacular(n.name).en : "";
  const display=n.leaf ? (lang==="zh" && local && local!==n.name ? local : n.name) : tree.label(n,true);
  const latin=n.leaf && (n.taxon?.rank==="species" || !n.taxon);
  const sub=n.leaf ? display===n.name ? (lang==="en" ? english || local : "") : n.name : count(n.size)+t(" 个取样末端"," sampled tips");
  const tags=unique([...(n.orders||[]),...(n.families||[])]);
  const side=app.tab;
  $("#current-node").textContent=display+" · "+(sub && sub!==display ? sub+" · ":"")+n.id+" · "+count(n.size)+t(" 个末端"," tips");
  const tabs=[["summary",n.leaf?t("取样","Sample"):t("分支","Clade")],["facts",t("证据","Evidence")],["events",t("事件","Events")+" "+(context.all.length+n.eventCount-n.events.length)]];
  if (n.leaf) tabs.splice(1,0,["names",t("名称","Names")]);
  const selected=app.comparing.includes(n.id);
  box.innerHTML=`<div class="spec-head">
    <div class="spec-meta"><span>${s(n.leaf?"leaf":"tree",16)}${h(n.id)}</span>
      <button class="text-btn return-tree" data-act="return-tree">${s("up",15)}${t("回到树图","Back to tree")}</button>
      ${iconButton("copy","link",t("复制当前链接","Copy URL"))}</div>
    <h2 class="${latin && display===n.name ? "sci":!n.leaf && display.length>24 ? "long-branch":""}">${h(display)}</h2>
    ${sub && sub!==display ? `<div class="subtitle ${latin && sub===n.name?"sci":""}">${h(sub)}${n.leaf?"":`<span class="branch-total"> · ${count(n.children.length)}${t(" 个直接子支"," direct children")}</span>`}</div>`:""}
    ${n.leaf && tags.length?`<div class="taxon-path">${tags.map(k=>rank(tree,k)).join(s("right",13))}</div>`:""}
    </div>
    ${plate && side==="summary"?`<div class="plate">
      <button data-act="plate" class="illustration" title="${t("放大图版","Enlarge plate")}"><img src="assets/lindman-491.jpg" alt="${t("大叶藻植物学图版","Botanical plate of Zostera marina")}"></button>
      <span class="plate-id">Lindman<br>Pl. 491</span>
      ${iconButton("plate","expand",t("查看图版","View plate"))}</div>`:""}
    <div class="spec-tabs">${tabs.map(([id,label])=>`<button data-act="panel" data-id="${id}" aria-pressed="${id===side}">${label}</button>`).join("")}</div>
    <div class="spec-body">${side==="events"?events(app,n,context):side==="facts"?factsPanel(app,n):n.leaf?samplePanel(app,n,side==="names"):branchPanel(app,n)}</div>
    <div class="spec-actions">
      <button class="btn primary" data-act="compare-add">${s(selected?"check":"plus",17)}${selected?t("已加入比较","In comparison"):t("加入比较","Add to comparison")}</button>
      ${n.leaf?iconButton("parent","up",t("查看上级分支","Parent branch")):`<button class="btn" data-act="focus">${s("target",17)}${t("聚焦","Focus")}</button>`}
    </div>`;
  const list=$(".name-list",box);
  if (list) (async ()=>{
    try {
      const db=await lib.loadNames();
      const keys=unique(n.records.map(r=>r.accepted));
      list.innerHTML=keys.map(k=>`<h4>WCVP v16 · ${h(k)}</h4>
        ${(db[k]||[]).map(([uid,name,author,ipni])=>`<p>
        <small>${uid===k?t("接受名","Accepted"):t("异名","Synonym")} · ${h(uid)}</small><br>
        <i>${h(name)}</i> ${h(author)} ${ipni?textLink("https://www.ipni.org/n/"+encodeURIComponent(ipni),"IPNI"):""}</p>`).join("")}`).join("");
    } catch {list.textContent=t("名称表暂无法读取。","Names unavailable.");}
  })();
  box.scrollTop=0;
}

export function plateDialog() {
  return `<div class="plate-view">
    ${iconButton("dismiss","close",t("关闭","Close"))}
    <img src="assets/lindman-491.jpg" alt="Zostera marina · Lindman 491">
    <p>${textLink(commons,"C. A. M. Lindman · Bilder ur Nordens Flora · 491")}<br>
      ${t("数字编辑 Kilom691 · 公有领域 · 示意图，与取样标本无直接关联。",
        "Digital edit by Kilom691 · Public domain · Illustration, unlinked to the sampled specimen.")}</p></div>`;
}
