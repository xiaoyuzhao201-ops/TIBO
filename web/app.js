const pages=["tree","events","lab","sources"];
const mastmark='<svg class="logo" viewBox="0 0 44 50" fill="none" stroke="currentColor" stroke-width="1.45" aria-hidden="true"><path d="M21 47Q26 23 18 6M22 36Q19 28 8 24M23 27Q25 18 34 13M22 20Q19 15 12 13M23 41Q29 33 34 31"/><g fill="currentColor" stroke="none"><path d="M20 13Q10 9 17 0Q25 6 20 13M20 18Q8 20 4 9Q15 9 20 18M22 32Q6 36 2 20Q16 20 22 32M23 25Q22 8 41 6Q37 23 23 25M23 40Q24 25 42 24Q38 39 23 40"/></g><path stroke="#fafaf4" stroke-width=".85" d="M23 25L36 12M21 32L7 23M23 40L37 28"/></svg>';
function mast(){
 let nav=t(["系统树","演化事件","取样实验","证据文库"],["Trees","Events","Experiment","Sources"]);
 $("#mast").innerHTML='<div class="mastInner">'+btn("page","tree",mastmark+'<b>TIBO</b><span>Tree of Innovations<br>and Biological Origins</span>',"brand")+
    '<nav>'+pages.map((k,i)=>btn("page",k,nav[i],k===S.page?"active":"",k===S.page?'aria-current="page"':"")).join("")+'</nav><div class="utility">'+
    btn("about","",t("关于项目","About"),"about")+
    btn("lang","",ico("globe",16)+t("EN","中文"),"lang")+'</div></div>';
 $("#foot").innerHTML='<span>TIBO <span> / </span> '+t("演化分类系统","Tree of Innovations and Biological Origins")+' · TEL '+esc(D.tel)+'</span>'+
    '<div>'+btn("download","data",ico("save",14)+t("下载数据","Export data"),"textlink")+btn("about","",t("方法与许可","Methods & credits"),"textlink")+'</div>';
 document.documentElement.lang=zh()?"zh-CN":"en";
 document.title="TIBO · "+(S.page==="tree"?tr(tree().title):nav[pages.indexOf(S.page)]);
}
function searchBox(){
 return '<div class="search">'+ico("search",18)+'<input id="search" autocomplete="off" spellcheck="false" placeholder="'+t("检索类群、学名或异名","Taxon, name or synonym")+'" '+a11y(t("检索整个馆藏","Search the collection"))+'><kbd>/</kbd><div id="suggest"></div></div>';
}
function search(s){
 const wrap=$("#suggest");if(!wrap)return;
 const query=s.toLowerCase().trim();if(!query){wrap.innerHTML="";return}
 const score=a=>Math.min(...[a.latin,a.id,a.label.zh,...a.aliases].map(m=>{
    const v=m.toLowerCase();return v===query?0:v.startsWith(query)?1:v.includes(query)?2:3;
 }));
 const results=D.taxa.map(a=>[a,score(a)]).filter(([a,sc])=>sc<3).sort((a,b)=>a[1]-b[1]).slice(0,16);
 wrap.innerHTML=results.map(([a])=>btn("locate",a.id,'<span>'+sci(a.id)+(withZh(a.id)?" · "+name(a.id):"")+'</span><small>'+rank(a.id)+'</small>')).join("")||empty(t("未收录该名称。","No matching taxon."));
}
function eventsPage(){
 const buttons=[["all",t("全部","All")],[4,levelText(4)],[3,levelText(3)],[2,levelText(2)],[1,levelText(1)]];
 return titleBlock(t("演化事件","Events and traits"),"Index",t("海草专题  /  证据分层","Seagrasses  /  Evidence levels"))+
 '<div class="indexTabs">'+buttons.map(([k,v])=>btn("category",k,v,String(k)===S.category?"active":"")).join("")+'</div>'+
 '<div class="indexList">'+D.events.filter(e=>S.category==="all"||String(e.level)===S.category).map(e=>
   btn("event",e.id,level(e)+'<span class="indexTitle">'+tr(e.title)+'</span><span class="summary">'+tr(e.claim)+'</span><small>'+knowledge(e)+'</small>'+ico("next",16),"indexRow")).join("")+'</div>'+
 note(t("知识状态 B 表示待分解的假说，C 表示待解释现象。当前没有 A 类序列事件。","B marks partial genetic evidence. C marks phenomena awaiting explanation. No class A event is claimed."));
}
function sourcesPage(){
 return titleBlock(t("证据文库","Evidence library"),"References",t("来源、取样与许可","Sources, sampling and rights"))+
  '<div class="indexList sources">'+D.sources.map((p,i)=>btn("source",p.id,
  '<span class="idx">'+ix(i+1)+'</span><span class="sourceTitle">'+esc(p.title)+'<small>'+esc(p.authors)+'</small></span><span class="summary">'+tr(p.scope)+'</span><b>'+p.year+'</b>'+ico("next"),"indexRow")).join("")+'</div>'+
  note(t("论文、数据集与图版分开列出。条目数不代表独立研究数。","Papers, datasets and plates are listed separately. Entries are not independent replicates."));
}
function about(){
 panel(sectionTitle("TIBO · "+esc(D.release),t("演化分类系统","Tree of Innovations and Biological Origins"))+
 '<p class="lead">'+t("把研究者提出的演化历史与支持它的证据放在一起。首个案例关注被子植物多次进入海洋的历史。","An atlas of evolutionary hypotheses and their evidence. This first study follows the repeated transition of flowering plants to the sea.")+'</p>'+
 head(t("如何读这份图谱","Reading the atlas"))+
 '<p>'+t("分类名录采用 APG V 核对泽泻目。各树保留原有取样、分析和命名。跨树切换不会把另一项研究的事件自动移植过来。","The Alismatales families were checked against APG V. Every study retains its sampling, analysis and names. Events are not transferred automatically.")+'</p>'+
 '<p>'+t("叶端是样本，分叉处是可能的共同祖先。选择末端、圆点或横向分支查看详情。可折叠内部节点，用滚动条或拖拽平移，使用加减号缩放。","Tips are samples. Branching points are inferred ancestors. Select a tip, circle or edge. Collapse an internal node or pan by dragging. Use plus and minus to zoom.")+'</p>'+
 '<p>'+t("可在年代树拖动切片。两套 treePL 校准情景与 BEAST 的最高后验密度区间分开解释。","Move the time slider on a dated tree. The two treePL calibration scenarios differ from a BEAST highest posterior density interval.")+'</p>'+
 head(t("证据边界","Evidence limits"))+
 '<p>'+t("所有条目经过机器辅助核查，尚待人工复核。关联背景不推出因果。没有已核验的逐位点历史差分，也没有给事件赋予综合评分。","AI-assisted curation awaits human review. Context does not imply cause. No verified site-level history or composite score is supplied.")+'</p>'+
 head(t("图版与数据署名","Credits"))+
 '<p>'+href(get("lindman"),"C. A. M. Lindman · Bilder ur Nordens Flora, 491")+' · Kilom691 · Public domain</p>'+
 ["zenodo","figshare","ma","chen","lee","apg"].map(k=>'<p>'+href(get(k),esc(get(k).authors+" ("+get(k).year+")"))+' · '+esc(get(k).license)+'</p>').join("")+
 '<p>'+t("PAFTOL 与 Chen 的原树经裁剪、提取标注并重新绘制。各来源许可分别适用。","PAFTOL and Chen trees were pruned, annotated and redrawn. Source-specific terms apply.")+'</p>'+
 btn("page","sources",t("查看完整出处","All sources")+ico("arrow"),"jumplink")+'<p class="locator">SHA-256 · '+checksum+'</p>');
}
function modalScreen(){
 if(S.event)panel((S.eFocus?btn("eventBack","",ico("back")+t("返回上条","Previous event"),"textlink modalBack"):"")+eventDetail(S.event));
 else if(S.source)panel((S.eFocus?btn("eventBack","",ico("back")+t("返回事件","Back to event"),"textlink modalBack"):"")+sourceDetail(S.source));
}
function share(){
 const url=location.href;
 panel(sectionTitle("TIBO",t("当前位置","Current view"))+'<p>'+t("本地链接需在同一份图谱文件上打开。","Local links require the same copy of the atlas.")+'</p><input id="shareLink" readonly value="'+esc(url)+'">');
 $("#shareLink").select();
}
function download(as){
 const url=URL.createObjectURL(new Blob([JSON.stringify(as==="experiments"?experiments:D,null,2)],{type:"application/json"}));
 const link=document.createElement("a");link.href=url;link.download=as==="experiments"?"TIBO-sensitivity.json":"TIBO-"+D.release+".tel.json";link.click();
 setTimeout(()=>URL.revokeObjectURL(url),1500);
}
function updateHash(){
 const params=new URLSearchParams({view:S.page,lang:S.lang});
 if(S.page==="tree"){
  params.set("node",S.node);if(S.tab!=="node")params.set("tab",S.tab);
  if(S.axis==="time"){params.set("model",S.model);if(S.slice!==null)params.set("ma",S.slice)}
 }
 if(S.event)params.set("event",S.event);
 if(S.source)params.set("source",S.source);
 const hash="#"+params;
 if(location.hash!==hash)history.replaceState(null,"",hash);
}
function route(){
 const q=new URLSearchParams(location.hash.slice(1)), k=q.get("node");
 S.lang=q.get("lang")==="en"?"en":"zh";
 S.page=pages.includes(q.get("view"))?q.get("view"):"tree";
 if(D.nodes.some(n=>n.id===k)){S.tid=get(k).tree;S.node=k}
 S.tab=["branch","evidence"].includes(q.get("tab"))?q.get("tab"):"node";
 S.axis=q.has("model")&&root(S.tid).times?"time":"tree";
 S.model=S.axis==="time"&&root(S.tid).times[1]&&q.get("model")==="1"?1:0;
 S.slice=S.axis==="time"&&q.has("ma")&&+q.get("ma")>=0&&+q.get("ma")<=age(root(S.tid)).estimate?+q.get("ma"):null;
 S.event=D.events.find(e=>e.id===q.get("event"))?.id||null;
 S.source=D.sources.find(p=>p.id===q.get("source"))?.id||null;
}
function closePanel(){
 S.event=null;S.source=null;S.eFocus=null;
 if($("#modal").open)$("#modal").close();
 updateHash();
}
function showPage(){
 mast();
 $("#page").innerHTML=({tree:treePage,events:eventsPage,sources:sourcesPage,lab:labPage})[S.page]();
 if(S.page==="tree"){inspect();drawTree();panTree();if(S.node!==root(S.tid).id||S.tid!=="pa70")revealNode()}
 updateHash();
}
function chooseTree(tid,id=null,tab="node"){
 closePanel();
 const preferred=tip(tid,node()?.taxon)?.id;
 Object.assign(S,{page:"tree",tid,node:id||preferred||root(tid).id,zoom:1,tab,filter:"all",collapsed:new Set(),slice:null,model:0,
   axis:tid==="ch18"?"time":"tree",compare:S.compare.filter(k=>tip(tid,k))});
 showPage();window.scrollTo(0,0);
}
function focusNode(k,tab="node",fromSearch=false){
 const n=get(k);if(!n)return;
 if(S.page!=="tree"||S.tid!==n.tree){chooseTree(n.tree,k,tab);return}
 if($("#modal").open)closePanel();
 S.node=k;S.tab=tab;S.slice=null;
 path(k).forEach(a=>S.collapsed.delete(a));
 if($("#ago")){$("#ago").textContent="—";$("#slice").value=0}
 if($("#search")){$("#search").value="";search("")}
 inspect();drawTree();updateHash();revealNode();
 if(innerWidth<=900&&!fromSearch)$("#inspector").scrollIntoView({block:"start",behavior:"smooth"});
}
function locate(k){
 let n=tip(S.tid,k)||D.nodes.find(n=>n.taxon===k);
 if(n)focusNode(n.id,"node",true);
}
function toggleNode(k){
 if(!kids(k).length)return;
 if(S.collapsed.has(k))S.collapsed.delete(k);else S.collapsed.add(k);
 if(path(S.node).includes(k))S.node=k;
 S.slice=null;if($("#ago")){$("#ago").textContent="—";$("#slice").value=0}inspect();drawTree();updateHash();
}
function refreshCompare(){
 if(!$("#page .actions"))return;
 const count=S.compare.length;
 $("#page .actions .primary").innerHTML=ico("compare",18)+t("类群比较","Compare")+(count?" ("+count+")":"");
 inspect(false);drawTree();
}
function action(a,k){
 switch(a){
 case "lang":S.lang=zh()?"en":"zh";showPage();break;
 case "page":closePanel();S.page=k;showPage();window.scrollTo(0,0);break;
 case "tree":chooseTree(k);break;
 case "toTree":$("#canvas").scrollIntoView({block:"start",behavior:"smooth"});break;
 case "guide":case "about":about();break;
 case "compare":
   if(S.compare.length===0)S.compare=S.tid.startsWith("ma")?["s04","s03"]:[...(node().taxon?[node().taxon]:[]),...tips(S.tid).map(n=>n.taxon).filter(x=>x!==node().taxon)].slice(0,2);
   refreshCompare();comparePanel();break;
 case "add":S.compare=S.compare.includes(k)?S.compare.filter(v=>v!==k):[...S.compare,k];refreshCompare();
   if(S.compare.length>=2)comparePanel();else notice(S.compare.length?t("已选 1 项，可继续选择其他末端","One selected. Choose another tip."):t("已移除","Removed"));break;
 case "clear":case "remove":S.compare=a==="clear"?[]:S.compare.filter(v=>v!==k);refreshCompare();comparePanel();break;
 case "versions":versionPanel();break;
 case "network":{
   const r=get(k);
   panel(sectionTitle(esc(r.model),name(r.donor)+" → "+name(r.recipient))+
     '<p class="lead">γ = '+r.gamma+' · '+tr(r.note)+'</p>'+note(t("虚线只说明模型中的方向。图上弧线的端点位置不代表时间。切换到树间比较时，只使用主干拓扑。","The dashed arc shows the inferred direction. Its attachment coordinates are not dates. Comparisons use the backbone only."))+
     evidenceHTML(r.evidence));
   break;
 }
 case "locate":locate(k);break;
 case "node":focusNode(k);break;
 case "branchGo":case "branch":focusNode(k,"branch");break;
 case "toggleNode":toggleNode(k);break;
 case "tab":focusNode(S.node,k,true);break;
 case "zoom":if(k==="reset"){S.zoom=1;S.collapsed.clear();drawTree();revealNode()}else zoomTo(S.zoom*(k==="in"?1.2:1/1.2));break;
 case "axis":S.axis=k;S.slice=null;showPage();break;
 case "sliceOff":S.slice=null;showPage();break;
 case "category":S.category=k;showPage();break;
 case "witness":S.caseIndex=+k;showPage();break;
 case "labSet":S.labExtra=k==="none"?[]:["s05","s07","s08"];if(k==="reset"){S.labCost="11";S.labRoot=0}S.caseIndex=0;showPage();break;
 case "event":case "source":
   S.eFocus=S.event||S.eFocus;
   S.event=a==="source"?null:k;
   S.source=a==="source"?k:null;
   modalScreen();updateHash();break;
 case "plate":panel('<div class="largeArt">'+plate()+href(get("lindman"),"C. A. M. Lindman · 491 · Public domain")+'</div>');break;
 case "download":download(k);break;
 case "share":share();break;
 case "close":closePanel();break;
 }
}
document.addEventListener("click",ev=>{
 const b=ev.target.closest("[data-act]");
 if(b){
    const a=b.dataset.act,k=b.dataset.key;
    if(a==="eventBack"){const prev=S.eFocus;S.eFocus=null;S.source=null;S.event=prev;modalScreen();updateHash();return}
    if(a==="node"&&ev.detail>=2&&kids(k).length){toggleNode(k);return}
    action(a,k);return;
 }
 if(ev.target===$("#modal")){
    const rect=ev.target.getBoundingClientRect();
    if(ev.clientX<rect.left||ev.clientX>rect.right||ev.clientY<rect.top||ev.clientY>rect.bottom)closePanel();
 }
 if(!ev.target.closest(".search"))search("");
});
document.addEventListener("input",e=>{
 const x=e.target;
 if(x.id==="search")search(x.value);
 if(x.id==="slice"){
   S.slice=Number(x.value);$("#ago").textContent=S.slice;inspect();drawTree();updateHash();
 }
});
document.addEventListener("change",e=>{
 const x=e.target,v=x.value;
 switch(x.id){
 case "treeSelect":chooseTree(v);break;
 case "eventFilter":S.filter=v;inspect();drawTree();break;
 case "model":S.model=+v;S.slice=null;showPage();break;
 case "addTaxon":if(v&&!S.compare.includes(v)){S.compare.push(v);refreshCompare();comparePanel()}break;
 case "versionChoice":versionPanel(v);break;
 case "labRoot":S.labRoot=v==="null"?null:+v;S.caseIndex=0;showPage();break;
 case "labCost":S.labCost=v;S.caseIndex=0;showPage();break;
 }
 if(x.classList.contains("labExtra")){S.labExtra=$$(".labExtra:checked").map(c=>c.value);S.caseIndex=0;showPage()}
});
document.addEventListener("keydown",e=>{
 const field=e.target.matches("input, select, textarea");
 if(e.key==="/"&&!field&&$("#search")&&!$("#modal").open){e.preventDefault();$("#search").focus()}
 if(e.key==="Escape"&&!$("#modal").open){search("");$("#search")?.blur()}
 if(e.target.id==="search"&&e.key==="Enter")$("#suggest button")?.click();
 if(e.key==="ArrowDown"&&e.target.id==="search"){e.preventDefault();$("#suggest button")?.focus()}
 if(e.target.closest("#suggest")&&["ArrowDown","ArrowUp"].includes(e.key)){
   e.preventDefault();(e.key==="ArrowUp"?e.target.previousElementSibling||$("#search"):e.target.nextElementSibling)?.focus();
 }
 if(e.target.matches("svg [data-act]")&&["Enter"," "].includes(e.key)){e.preventDefault();action(e.target.dataset.act,e.target.dataset.key)}
});
$("#modal").addEventListener("cancel",e=>{e.preventDefault();closePanel()});
let resizeTimer;
window.addEventListener("resize",()=>{clearTimeout(resizeTimer);resizeTimer=setTimeout(()=>{drawTree();revealNode()},60)});
window.addEventListener("hashchange",()=>{if($("#modal").open)$("#modal").close();S.compare=[];S.collapsed.clear();S.filter="all";route();showPage();modalScreen()});
route();showPage();modalScreen();
