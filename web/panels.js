function timeHTML(n){
 if(!n.times || n.taxon)return "";
 return '<div class="timeList">'+n.times.map(a=>tag(esc(a.model),'<strong>'+fixed(a.estimate,2)+' Ma</strong>'+
   (a.older!=null?'<small>'+ ({HPD95:"95% HPD",CI90:"90% CI",CI95:"95% CI"}[a.interval]||t("原文范围","Reported range"))+' '+fixed(a.younger,2)+"–"+fixed(a.older,2)+' Ma</small>':""))).join("")+
   (n.times.length===2?note(t("两种校准情景，各为一项估计。","Separate calibration scenarios, not interval bounds.")):"")+'</div>';
}
function metricHTML(k){
 const arr=metrics(k);
 if(!arr.length)return empty(t("此处没有录入逐支支持度。未知与零分开记录。","No branch-specific support recorded. Missing differs from zero."));
 return (k==="pa14.n001"?note(t("以下是原树中指向泽泻目、相对目外的入边支持。","The values below support the original incoming edge relative to the outgroup.")):"")+'<div class="scores">'+arr.map(m=>{
   const value=m.value, isPct=["BS","sCF","gCF"].includes(m.measure);
   const w=value===null?0:Math.abs(value)*(isPct?1:100);
   return '<div class="score"><div><b>'+esc(m.measure)+'</b> <small>'+esc(m.method)+'</small><strong title="'+esc(value)+'">'+(value===null?t("未知","Unknown"):String(+value.toFixed(4))+(isPct?"%":""))+'</strong></div><div class="rail"><span style="width:'+w+'%;background:'+(value<0?"#a36139":"#518073")+'"></span></div><p>'+tr(m.definition)+'</p></div>';
 }).join("")+'</div>'+note(t("指标按各自方法解释。没有计算综合置信度。","Read metrics separately. No composite score is calculated."));
}
function nodeHTML(n){
 const a=n.taxon&&get(n.taxon),items=tipIds(n.id), art=a?.id==="s04",habi=obs(a?.id,"habitat");
 const observations=D.observations.filter(o=>o.taxon===a?.id && o.trait!=="habitat");
 const target=a?.id||n.id;
 let heading=a?(withZh(target)?name(target):sci(target)):tr(n.label);
 const sub=a?(withZh(target)?sci(target):rank(target)):trailText(n);
 const className=art?"hasPlate":"";
 const add=a?btn("add",target,ico(S.compare.includes(target)?"check":"plus",14)+(S.compare.includes(target)?t("已加入比较","Added"):t("加入比较","Add to comparison")),"outline small"):
    btn("toggleNode",n.id,S.collapsed.has(n.id)?ico("plus",14)+t("展开此支","Expand"):ico("minus",14)+t("折叠此支","Collapse"),"outline small");
 let detail='<div class="specimen '+className+'"><div class="specText"><div class="eyebrow">'+(a?rank(target)+"  /  "+esc(target.toUpperCase()):t("祖先节点","Internal node"))+
   '</div><h2>'+heading+'</h2><div class="latinTitle">'+sub+'</div>'+
   (a?.family?btn("locate",a.family,name(a.family)+ico("next",12),"familyLink"):"")+
   (habi?'<div class="habi">'+ico("water",15)+tr(habi.note)+'</div>':"")+
   add+'</div>'+(art?btn("plate","",plate()+'<small>Lindman · 491</small>',"artButton",a11y(t("放大植物图版","View plate"))):"")+'</div>';
 if(n.extra)detail+=note(t("作者补绘的转录组支。没有将主干支持度移到这里。","Illustrative transcriptome tip. No backbone support transferred."));
 if(n.disputed)detail+=note(t("此处有竞争拓扑。","Alternative groupings are recorded.")+" "+btn("versions","",t("查看差异","See differences"),"textlink"));
 if(a?.id==="o60")detail+=btn("tree","pa14",t("展开至泽泻目 14 科","Explore the 14 families")+ico("arrow"),"jumplink");
 if(a?.rank==="family"){
    const reps=D.taxa.filter(x=>x.family===a.id);
    if(reps.length)detail+=head(t("已收录代表种","Sampled species"))+reps.map(x=>btn("locate",x.id,sci(x.id)+ico("arrow"),"jumplink")).join("");
 }
 if(n.times&&!a)detail+=head(t("分化年代","Divergence time"))+timeHTML(n);
 if(a?.aliases.length){
   detail+='<details class="names"><summary>'+t("异名与检索词","Synonyms and search terms")+' · '+a.aliases.length+'</summary><p>'+a.aliases.map(esc).join(" · ")+'</p></details>';
 }
 if(n.parent){
   const p=get(n.parent);
   detail+='<div class="ancestor"><small>'+t("上一级共同祖先","Parent in this study")+'</small>'+btn("node",n.parent,trailText(p)+ico("arrow",15),"jumplink")+'</div>';
 }
 if(!a){
    detail+=head(t("分出的谱系","Child lineages"),'<small>'+items.length+t(" 个末端"," tips")+'</small>')+
         kids(n.id).map(x=>btn("node",x.id,trailText(x)+ico("next",14),"jumplink")).join("");
 }
 const events=activeEvents().filter(e=>a?e.taxa.includes(a.id):placements(n.id).some(p=>p.event===e.id));
 if(events.length)detail+=head(a?t("相关事件与现象","Events and traits"):t("本支定位","Branch placements"),'<small>'+ix(events.length)+'</small>')+events.map(eventBtn).join("");
 if(!events.length&&S.tid.startsWith("ma"))detail+=empty(t("所选范围内暂无对应事件。","No matching event in this scope."));
 if(observations.length){
   detail+=head(t("文献记录","Reported states"))+observations.map(o=>tag(o.trait.toUpperCase(),tr(o.note))).join("");
 }
 if(!a){
   detail+=head(t("祖先状态","Ancestral state"))+empty(t("原始资料未在此处提供完整祖态。","A complete ancestral state is unavailable."))+
    (S.tid.startsWith("ma")?btn("page","lab",t("查看生活型模型","Explore habitat models")+ico("arrow"),"jumplink"):"");
 }
 detail+=head(t("分支支持","Branch support"),btn("tab","evidence",t("依据","Evidence")+ico("arrow",13),"textlink"))+metricHTML(n.id);
 return detail;
}
function branchHTML(n){
 if(!n.parent)return note(t("展示根没有图内入边。请选择后代分支。","The display root has no incoming edge. Select a descendant."))+
   kids(n.id).map(x=>btn("branch",x.id,trailText(x)+ico("next"),"jumplink")).join("");
 const p=get(n.parent),locs=placements(n.id),a=age(p),b=age(n);
 const markers=locs.map(x=>eventBtn(get(x.event))+'<p class="marginal">'+tr(x.note)+'</p>').join("");
 return '<div class="eyebrow">'+t("分支记录","Branch record")+' / '+esc(n.id)+'</div><div class="branchEnds">'+[p,n].map((x,i)=>
   '<div><small>'+(i?t("终点","End"):t("起点","Start"))+(age(x)?" · "+fixed(age(x).estimate,2)+" Ma":"")+'</small>'+
       btn("node",x.id,trailText(x)+ico("arrow",14),"jumplink")+'<small>'+(x.taxon&&obs(x.taxon,"habitat")?tr(obs(x.taxon,"habitat").note):t("生活型未定","Habitat unresolved"))+'</small></div>').join("")+'</div>'+
   (a&&b?tag(t("模型枝长","Duration"),fixed(a.estimate-b.estimate,2)+" Ma"):"")+
   head(t("本支事件","Events on this branch"))+(markers||empty(t("本支未定位事件。不能据此断言没有变化。","No events placed here. Change cannot be ruled out.")))+
   note(t("仅列出该研究中的定位，无时间证据的事件不排序。","Placements are study-specific. Undated events are unordered."))+
   head(t("分支支持","Branch support"))+metricHTML(n.id)+head(t("待解决","Open question"))+
   empty(t("历史状态与具体差分尚未核实。","Historical states and specific sequence changes remain unresolved."));
}
function inspect(reset=true){
 const aside=$("#inspector");if(!aside)return;
 const n=node(),a=n.taxon&&get(n.taxon);
 const stored=aside.querySelector(".scrollPane")?.scrollTop||0;
 const tabs=[["node",t("节点详情","Node")],["branch",t("分支","Branch")],["evidence",t("证据","Evidence")]];
 const keys=[...tree().evidence,...(a?.evidence||[]),...metrics(n.id).flatMap(m=>m.evidence),...placements(n.id).flatMap(m=>m.evidence),
      ...D.observations.filter(o=>o.taxon===n.taxon).flatMap(o=>o.evidence)];
 let content=S.tab==="evidence"?'<div class="eyebrow">'+esc(tree().short)+'</div><h2 class="smallTitle">'+sName(n)+'</h2>'+evidenceHTML(keys):S.tab==="branch"?branchHTML(n):nodeHTML(n);
 if(S.slice!==null&&S.axis==="time"){
   const valid=nodesOf(S.tid).filter(x=>x.parent&&age(x).estimate<=S.slice && age(get(x.parent)).estimate>S.slice);
   content='<div class="eyebrow">'+t("时间切片","Time slice")+' · '+esc(age(root(S.tid)).model)+'</div><h2>'+fixed(S.slice)+' Ma</h2><h3 id="sliceResult">'+(valid.length||1)+t(" 条取样谱系"," sampled lineages")+'</h3>'+note(t("只统计该模型中穿过切片、通向所选现生样本的枝。未采样和已灭绝谱系、当时性状均未知。","Only lineages leading to sampled tips are counted. Unsampled and extinct lineages and their traits are unknown."))+
   (valid.length?valid:[root(S.tid)]).map(x=>btn("branch",x.id,trailText(x)+ico("arrow",14),"jumplink")).join("");
 }
 for(const r of D.reticulations.filter(r=>r.tree===S.tid)){
   content=btn("network",r.id,ico("layers")+t("次要继承路径","Minor inheritance")+" · γ = "+r.gamma+ico("next"),"networkLink jumplink")+content;
 }
 aside.innerHTML='<div class="tabs">'+tabs.map(([k,v])=>btn("tab",k,v,S.tab===k&&S.slice===null?"active":"")).join("")+
    btn("toTree","","↑ "+t("回到树图","Tree"),"toTree textlink")+iconBtn("share","","link",t("查看本页定位链接","View current link"))+'</div><div class="scrollPane">'+content+'</div>';
 if(!reset)aside.querySelector(".scrollPane").scrollTop=stored;
}
function panel(html,wide=false){
 const modal=$("#modal");
 modal.className=wide?"wide":"";
 modal.innerHTML=iconBtn("close","","close",t("关闭","Close"),"dismiss")+html;
 if(!modal.open)modal.showModal();
 modal.scrollTop=0;
}
function sectionTitle(kicker,title){return '<div class="eyebrow">'+kicker+'</div><h2 id="modalTitle">'+title+'</h2>'}
function eventDetail(k){
 const e=get(k);
 let relations=D.relations.filter(r=>r.from===k||r.to===k);
 let locs=D.placements.filter(p=>p.event===k);
 let text='<div class="eventDetail">'+sectionTitle(level(e)+"  "+levelText(e.level)+"  /  "+knowledge(e),tr(e.title))+
   '<p class="lead">'+tr(e.claim)+'</p>'+note('<strong>'+t("证据止于此","Evidence limit")+'</strong> '+tr(e.gap))+
   timeHTML(e)+head(t("涉及样本","Scope"))+'<div class="chips">'+e.taxa.map(a=>btn("locate",a,sci(a),"chip")).join("")+'</div>';
 if(locs.length)text+=head(t("树上定位","Placements"))+locs.map(p=>btn("branchGo",p.nodes[0],
   tr(get(p.tree).title)+' · '+(p.mode==="lineage"?t("代表谱系","Lineage"):t("祖先支","Branch"))+ico("arrow"),"jumplink")+
   '<p class="marginal">'+tr(p.note)+'</p>').join("");
 if(e.observations)text+=head(t("关联观察记录","Observations"))+e.observations.map(get).map(o=>tag(sci(o.taxon),tr(o.note))).join("");
 if(relations.length){
   text+=head(t("继续追踪","Follow the evidence"));
   for(const r of relations){
      const inverse=r.to===k,other=get(inverse?r.from:r.to);
      const type=inverse?({precedes:"prior",includes:"part"}[r.predicate]||r.predicate):r.predicate;
      text+='<div class="rel"><small>'+relName(type)+'</small>'+eventBtn(other)+'<p>'+tr(r.note)+' '+uniq(r.evidence.map(x=>get(x).source)).map(sourceBtn).join(" ")+'</p></div>';
   }
 }
 text+=head(t("原始依据","Source evidence"))+evidenceHTML(e.evidence)+empty(t("未收录已核验的 L0 差分。","No verified L0 difference is recorded."))+'</div>';
 return text;
}
function sourceDetail(key){
 const p=get(key),lines=D.evidence.filter(e=>e.source===key),events=D.events.filter(e=>e.evidence.some(a=>get(a).source===key));
 return sectionTitle(esc(shortSource(key))+" · "+p.year,esc(p.title))+
 '<p>'+esc(p.authors)+'</p>'+href(p,t("打开原始来源","Open source"))+
 '<div class="sourceMeta">'+tag(t("版本","Version"),esc(p.version))+tag(t("方法","Method"),tr(p.method))+tag(t("范围","Scope"),tr(p.scope))+tag(t("许可","Rights"),esc(p.license))+
 tag(t("提取与审核","Review"),(lines.some(e=>e.extraction==="programmatic")?t("程序提取","Programmatic"):t("逐条摘录","Curated"))+t(" · AI 核查，待人工复核"," · AI-checked, pending human review"))+
 (p.dependsOn?tag(t("关联上游","Upstream"),p.dependsOn.map(sourceBtn).join(" ")):"")+'</div>'+
 (events.length?head(t("引用此来源","Linked claims"))+events.map(eventBtn).join(""):"")+
 (lines.length?head(t("证据定位","Where to look"))+evidenceHTML(lines.map(e=>e.id)):"");
}
function comparePanel(){
 let ids=S.compare, all=tips(S.tid);
 const add=select("addTaxon",t("继续选择","Add another"),opt("",t("选择类群…","Select taxon…"),"")+all.filter(n=>!ids.includes(n.taxon)).map(n=>opt(n.taxon,esc(get(n.taxon).latin),"")).join(""));
 let html=sectionTitle(tr(tree().title),t("类群比较","Compare taxa"))+
  '<div class="chips">'+ids.map(a=>btn("remove",a,sci(a)+ico("close",13),"chip",a11y(t("移除 ","Remove ")+get(a).latin))).join("")+(all.length>ids.length?add:"")+
    btn("clear","",t("清空","Clear"),"textlink")+'</div>';
 if(ids.length<2)return panel(html+empty(t("请选择同一研究树中的两个或更多末端。","Choose two or more tips in this tree.")),true);
 let ns=ids.map(a=>tip(S.tid,a).id), ancestor=mrca(ns);
 let carried=ids.map((a,i)=>D.placements.filter(p=>p.tree===S.tid&&p.mode==="stem"&&get(p.event).taxa.includes(a)&&p.nodes.some(n=>path(ns[i]).includes(n))).map(p=>p.event));
 let shared=carried[0].filter(k=>carried.every(xs=>xs.includes(k)));
 const origins=a=>D.events.filter(e=>e.kind==="marine"&&e.taxa.includes(a)&&D.placements.some(p=>p.event===e.id&&p.tree===S.tid));
 html+=head(t("最近共同祖先","Most recent common ancestor"))+btn("node",ancestor,trailText(get(ancestor))+ico("arrow"),"jumplink")+timeHTML(get(ancestor))+
   head(t("共有的候选遗传事件","Shared candidate genomic events"))+
   (shared.map(get).map(eventBtn).join("")||empty(t("没有满足当前树、样本范围和祖先支定位的共有记录。","No shared record with an explicit branch placement and matching scope.")));
 const allObs=uniq(D.observations.filter(o=>ids.includes(o.taxon)).map(o=>o.trait));
 html+='<div class="tableWrap"><table><thead><tr><th>'+t("比较项","Trait")+'</th>'+ids.map(a=>'<th>'+sci(a)+'</th>').join("")+'</tr></thead><tbody>';
 const row=(k,fn)=>'<tr><th>'+k+'</th>'+ids.map((a,i)=>'<td>'+(fn(a,i)||"—")+'</td>').join("")+'</tr>';
 html+=row(t("祖先后分支数","Edges after MRCA"),(a,i)=>String(path(ns[i]).length-path(ancestor).length))+
  row(t("其余支上事件","Other branch events"),(a,i)=>carried[i].filter(k=>!shared.includes(k)).map(get).map(eventBtn).join(""))+
  row(t("入海解释","Marine origin"),a=>origins(a).map(eventBtn).join(""));
 for(let trait of allObs)html+=row(trait==="habitat"?t("现生环境","Habitat"):esc(trait.toUpperCase()),a=>obs(a,trait)?tr(obs(a,trait).note):"");
 html+='</tbody></table></div>';
 const independent=D.relations.filter(r=>r.predicate==="independent"&&[r.from,r.to].every(k=>
   get(k).kind==="marine"&&D.placements.some(p=>p.event===k&&p.tree===S.tid))&&
   ids.some(a=>get(r.from).taxa.includes(a)&&ids.some(b=>a!==b&&get(r.to).taxa.includes(b))));
 if(independent.length)html+=note(t("作者将所选海草分到不同起源支。同为海生不等于共同起源。","Selected marine taxa represent different origins in this interpretation.")+" "+sourceBtn("ma"));
 html+=note(t("横线表示未收录。只比较本树有定位的发生，不从末态推演缺失历史。祖先性状仍未确定。","Dashes mean unrecorded. Only placed events in this tree count as shared. Ancestral traits remain unresolved."));
 panel(html,true);
}
