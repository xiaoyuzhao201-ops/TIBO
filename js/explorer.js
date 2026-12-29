import {t,tx,h,s,$,$$,count,dec,clamp,iconButton,unique,bindClicks,replaceRoute,
  toast,copyLink,treeLink,download,link} from "./lib.js";
import {firstTip,firstRoot,viewName,scopeText,families,familyName,isView,ancestors,contains,mrca,
  contextNode} from "./models.js";
import {researchLink} from "./layers.js";
import {Plot,initiallyOpen,legend,chartButtons} from "./plot.js";
import {overview} from "./radial.js";
import {Search,searchBox} from "./search.js";
import {panel,plateDialog} from "./facts.js";
import {Branches} from "./branches.js";
import {matchMembers,compareDialog,versions} from "./compare.js";

function libSource(tree,id) {
  const code=tree.lib.anchors.get(id) || id;
  return code && tree.lib.anchors.has(tree.lib.orig.get(code)) ? code : "";
}

export class Explorer {
  constructor(lib,tree,p,signal) {
    Object.assign(this,{lib,tree,signal,view:tree.key,heldParams:p,modal:$("#modal")});
    const node=tree.get(p.id);
    const ancestor=tree.sameOrAncestor(p.id);
    this.collapsed=!node && ancestor ? p.id:null;
    this.invalid=p.id && !node && !ancestor;
    const home=["g37work","g25work","g24work","working"].includes(tree.key) && !p.id && !p.root;
    this.selected=node || ancestor || (home?tree.get(firstTip):null) || tree.get(p.root) || tree.root;
    const root=tree.get(p.root) || (home ? tree.get(firstRoot):null);
    this.root = root && !root.leaf && contains(root,this.selected) ? root : contextNode(this.selected);
    if (tree.root.size<=24) this.root=tree.root;
    this.comparing=unique((p.compare || "").split(",").map(id=>tree.get(id)?.id));
    this.tab=["facts","events","names"].includes(p.tab) && (p.tab!=="names" || this.selected.leaf) ? p.tab:"summary";
    this.model=p.model==="1" && tree.root.times?.length>1?1:0;
    this.cut=tree.dated ? clamp(Number.isFinite(+p.ma) ? +p.ma:70,0,Math.ceil(tree.root.times[this.model].estimate)) : null;
    this.open=initiallyOpen(this.root,this.selected,tree.root.size<=24?24:17);
    this.showEvents=true;
    this.support=p.q==="1";
    this.pinned=false;
    this.currentRank=null;
  }
  params() {
    return {view:this.view, id:this.selected.id,root:this.root.id, compare:this.comparing.join(","),
      tab:this.tab!=="summary"?this.tab:null,ma:this.cut,model:this.model || null,q:this.support?1:null,
      rank:this.currentRank};
  }
  save() {
    if (this.signal.aborted) return;
    replaceRoute("tree",this.params());
    const n=this.selected;
    document.title=(n.leaf ? n.name : this.tree.label(n))+" · TIBO";
  }
  showModal(html,cls="") {
    this.modal.className=cls;
    this.modal.innerHTML=html;
    if (!this.modal.open) this.modal.showModal();
    this.modal.scrollTop=0;
  }
  setup() {
    const {tree,view,heldParams:p}=this;
    const title=view==="figure" ? t("植物演化与加倍","Plant genome duplications") :
      tree.dated ? t("被子植物年代树","Angiosperm time tree") :
      tree.study? tx(tree.study.title): view==="li23"?t("泽泻目质体树","Alismatales plastids"):
      t("被子植物演化树","Angiosperm tree");
    $("#main").innerHTML=`<section class="shell explorer">
      <div class="intro-row">
        <div class="head-left"><div class="head-text">
          <h1>${h(title)}</h1><div class="view-wrap">
            <button data-act="views" class="view-trigger" aria-haspopup="true" aria-expanded="false" title="${h(viewName(view))}">${s("layers",17)}
            <span>${h(viewName(view))}</span> ${s("down",15)}</button>
            <div class="dropdown view-switch" hidden>${this.viewMenu()}</div></div>
        </div><p class="scope">${tree.study ? h(scopeText(tree)) : h(scopeText(tree))
          .replace(/[\d,]+/g,"<strong>$&</strong>").replace(" · ",'<span class="sep" aria-hidden="true"></span>')}</p></div>
        ${searchBox()}
      </div>
      <div class="workspace">
        <div id="canvas" class="canvas">
          ${this.toolbar()}
          <div id="notice" hidden></div>
          ${tree.dated?this.historyControl():""}
          <div class="plot-surface" tabindex="0" role="group" aria-label="${t("系统树。方向键移动，回车键展开或折叠。","Tree. Arrows move selection. Enter expands or collapses.")}">
            <div class="board"></div>
          </div>
          <div class="plot-tip" hidden></div>
          <div id="current-node" class="sr-only" role="status" aria-live="polite" aria-atomic="true"></div>
          <div class="plot-bottom"><div class="legend">${legend(tree)}</div>${chartButtons()}</div>
        </div>
        <aside id="details" aria-label="${t("当前选择","Current selection")}"></aside>
      </div>
      <div id="compare-bar" hidden></div>
      <div class="caption">
        <span>${s("info",15)} ${t("点分叉看直接子支，逐层选择可沿分支向下探索。再点分叉可折叠。","Select a fork to follow its children. Select the fork again to collapse it.")}</span>
        <button class="text-btn" data-act="help">${t("操作说明","Controls")} ${s("right",14)}</button>
      </div>
      ${["g37work","g37strict","g40wholework","g40wholestrict"].includes(view)?`<nav class="tree-research" aria-label="${t("研究入口","Research links")}">
        <span>${t("追问这棵树","Questions behind the tree")}</span>
        <a href="${link("research",{study:66})}">${t("47 个成员为什么变成 46 或 47 个？","Why can 47 members become 46 or 47?")} ${s("arrow",14)}</a>
        <a href="${link("research",{study:65})}">${t("海生习性出现过几次？","How many times did marine life evolve?")} ${s("arrow",14)}</a>
      </nav>`:""}
      </section>`;
    this.search=new Search(this);
    this.area=$("#canvas");
    this.plot=new Plot(this,this.area);
    this.branches=new Branches(this);
    this.listen();
    this.refresh(true);
    this.plot.traceSelection();
    if (p.rank && tree.byRank.has(p.rank)) this.locateRank(p.rank,true);
    if (this.collapsed) this.notice(t("该候选在此视图中已折叠，当前显示最近保留的上级。","Contracted here. Showing the closest retained ancestor."),
      `<a href="${treeLink("candidate",this.collapsed)}">${t("看原候选","View candidate")}</a>`);
    const source=libSource(tree,p.id);
    if (this.invalid && tree.layer?.whole && source) {
      this.notice(t("此层未显示该锚点组的完整成员。已回到全树。","No full group for this anchor is shown here. Showing the root."),
        `<a href="${h(researchLink(tree,source))}">${h(source)} · ${t("查看研究","Research")}</a>`);
    } else if (this.invalid) this.notice(t("此视图没有该编号，已显示全树。","ID unavailable in this view. Showing the root."));
    if (this.comparing.length>1 && p.dialog==="1") this.openCompare();
    if (p.find) this.searchFor(p.find);
  }
  toolbar() {
    const {tree}=this;
    return `<div class="plot-toolbar">
      <div id="crumbs" class="crumbs"></div>
      <div class="tool-set">
        ${!tree.dated && !tree.study && !tree.network.length?`<button class="text-btn overview-btn" data-act="overview" title="${t("环形总览","Tree overview")}" aria-haspopup="dialog">
          ${s("target",17)}<span>${t("环形总览","Overview")}</span></button>`:""}
        <button class="text-btn compare-btn" data-act="compare" title="${t("类群比较","Compare groups")}">
          ${s("compare",17)}<span>${t("比较","Compare")}</span><b hidden></b></button>
        <div class="tool-popup">
          ${iconButton("options","filter",t("显示与导出","Display & export"),'aria-expanded="false"')}
          <div class="dropdown options" hidden>
            ${tree.anchor || tree.g11?`<button data-act="support">${s("info",16)} ${t("显示 q₁ 值","Show q₁")}<span class="q-check"></span></button>`:""}
            ${tree.root.eventCount?`<button data-act="show-events">${s("events",16)} ${t("显示事件数","Show event counts")}<span class="ev-check">✓</span></button>`:""}
            <button data-act="open-all">${s("tree",16)} ${t("全部展开","Expand all")}</button>
            <button data-act="fold-all">${s("fold",16)} ${t("收至一级","Immediate children")}</button>
            <button data-act="newick">${s("download",16)} ${t("导出此子树","Export subtree")} · Newick</button>
            <button data-act="tips">${s("download",16)} ${t("导出末端","Export tips")} · TSV</button>
            <button data-act="help">${s("book",16)} ${t("操作说明","Controls")}</button>
          </div>
        </div>
        ${iconButton("fullscreen","full",t("展开画布","Expand canvas"))}
      </div>
    </div>`;
  }
  viewMenu() {
    return Object.entries(families).map(([group,views])=> `<div class="view-group">
      <h4>${h(familyName(group))}</h4>
      ${views.map(id=>`<button class="${id===this.view?"active":""}" data-act="switch" data-id="${id}">${h(viewName(id))}${id==="g27work"?t("（同 G25 拓扑）"," (G25 topology)"):""}${id===this.view?s("check",15):""}</button>`).join("")}</div>`).join("");
  }
  async switchView(key) {
    if (!isView(key) || key===this.view) return;
    const dest=await this.lib.tree(key);
    if (this.signal.aborted) return;
    let next=dest.get(this.selected.id);
    if (!next && dest.anchor && this.tree.layer?.whole) {
      const target=this.selected.target || this.selected.records.find(r=>r.study==="kew4")?.id;
      if (target) next=dest.get(target);
    }
    const extra={};
    if (!next && dest.anchor && this.tree.anchor) {
      location.hash = treeLink(key,this.selected.id);
      return;
    }
    if (!next && !this.tree.study && !dest.study) {
      const projected=matchMembers(this.tree,this.selected,dest);
      if (projected.exactRecords && projected.matched===this.selected.size && projected.common?.size===projected.members.length) next=projected.common;
    }
    if (next) {
      const present=dest.get(this.root.id);
      if (present && contains(present,next)) extra.root=present.id;
      // A projected tbc -> tbg or record -> unit is useful for location,
      // but it does not certify the same comparison membership.
      extra.compare=this.comparing.filter(id=>{
        const n=dest.get(id);
        return n && (!(dest.layer || this.tree.layer) || n.id===id);
      }).join(",");
    }
    if (!next && this.selected!==this.tree.root) toast(t("此视图没有对应的完整取样组，已切至全树。","No complete membership match. Opening the full tree."));
    location.hash=treeLink(key,next?.id || dest.root.id,extra);
  }
  historyControl() {
    const models=this.tree.root.times;
    return `<div class="timeline">
      <div>${s("history",17)}
        ${models.length>1?`<select id="model" aria-label="${t("时间模型","Time model")}">
          ${models.map((m,i)=>`<option value="${i}" ${i===this.model?"selected":""}>${h(m.model)}</option>`).join("")}
        </select>`:`<span>${models[0].model}</span>`}
        <output id="age" for="cut"></output></div>
      <input id="cut" aria-label="${t("距今百万年","Million years ago")}" type="range" dir="rtl" min="0" max="${Math.ceil(models[this.model].estimate)}" value="${this.cut}" step="0.5">
      <button data-act="slice" class="text-btn" id="slice"></button></div>`;
  }
  timeline() {
    if (!this.tree.dated) return;
    const age=n=>this.plot.age(n),ma=this.cut;
    this.sliced=this.tree.nodes.filter(n=>contains(this.root,n) && (
      n===this.root ? ma===age(n) : age(n.parent)>ma && age(n)<=ma));
    $("#age").textContent=ma+" Ma";
    $("#slice").innerHTML=count(this.sliced.length)+t(" 条谱系"," lineages")+s("right",15);
  }
  slice() {
    const {tree}=this;
    const list=this.sliced;
    const models=tree.root.times;
    const interval = models[0]?.interval;
    const hits = interval ? list.filter(n=>{
      const parent = n.parent?.times?.[0];
      return n.times[0].older>=this.cut || parent?.younger<=this.cut;
    }):[];
    this.showModal(`<div class="simple-dialog"><div class="dialog-head"><h2>${this.cut} Ma · ${count(list.length)} ${t("条谱系","lineages")}</h2>
      ${iconButton("dismiss","close",t("关闭","Close"))}</div>
      <p>${h(models[this.model].model)} · ${t("仅统计当前子树中穿过切面的边，按节点时间点估计。未重建当时的全部物种或性状。","Only edges intersecting this slice, using point ages in this subtree. Historical diversity and traits remain unknown.")}</p>
      ${interval?`<p>${hits.length} ${t("条的端点区间与切面相交，切面归属存在不确定性。","branches have endpoint intervals intersecting this slice.")}</p>`:""}
      <div class="sample-list">${list.slice(0,150).map(n=>`<button data-act="locate" data-id="${n.id}"><span>${h(tree.label(n))}</span> <small>${dec(this.plot.age(n))} Ma · ${count(n.size)}</small></button>`).join("")}</div>
      ${list.length>150?`<p>${t("仅展示前 150 个分支。可缩小取样范围后查询。","First 150 shown. Focus a subtree for more detail.")}</p>`:""}</div>`);
  }
listen() {
    const {signal}=this;
    const dispatch=(act,el,e)=>this.action(act,el,e).catch(err=>{console.error(err);toast(t("读取未完成，请重试。","Request failed. Try again."));});
    bindClicks($("#main"),dispatch,signal);
    bindClicks(this.modal,dispatch,signal);
    document.addEventListener("pointerdown",e=>{
      if (!e.target.closest(".view-wrap,.tool-popup")) this.hideMenus();
    },{signal});
    document.addEventListener("keydown",e=>{
      if (e.key==="Escape") {
        if (this.modal.open) return;
        if ($(".dropdown:not([hidden])")) this.hideMenus();
        else if (this.pinned) this.fullscreen();
      }
    },{signal});
    $("#cut")?.addEventListener("input",e=>{
      this.cut=+e.target.value;this.timeline();this.plot.paint();this.save();
    },{signal});
    $("#model")?.addEventListener("change",e=>{
      this.model=+e.target.value;
      const slider=$("#cut");
      slider.max=Math.ceil(this.tree.root.times[this.model].estimate);
      this.cut=+slider.value;
      this.refresh();this.save();
    },{signal});
    signal.addEventListener("abort",()=>document.body.classList.remove("pinned"),{once:true});
  }
  hideMenus() {
    $$(".dropdown").forEach(n=>n.hidden=true);
    $$('[data-act="views"],[data-act="options"]').forEach(b=>b.setAttribute("aria-expanded","false"));
  }
  notice(text,more="") {
    const n=$("#notice");
    n.hidden=false;
    n.innerHTML=`<span>${h(text)} ${more}</span>${iconButton("clear-notice","close",t("关闭","Close"))}`;
  }
  clearFilter() {
    $("#notice").hidden=true;
    this.currentRank=null;
    this.filter=null;
  }
  crumbs() {
    const {tree,root}=this;
    const path = ancestors(root);
    const named = path.slice(1,-1).filter(p=>p.exact?.length);
    const mid = named.at(-1) || (path.length>2 ? path.at(-2) : null);
    const marks = unique([tree.root,mid,root]);
    const button=(n,txt)=>`<button data-act="root" data-id="${h(n.id)}" title="${h(tree.label(n,true))}">${h(txt)}</button>`;
    $("#crumbs").innerHTML=`${iconButton("ancestry","tree",t("完整上溯路径","Full ancestry"))}
      ${marks.map(n=>button(n,tree.label(n,true))).join(s("right",15))}
      <span class="crumb-size">${count(root.size)}</span>`;
  }
  renderPanel() {
    panel(this);
    this.branches.render();
  }
  refresh(reveal=false) {
    this.crumbs();
    this.timeline();
    if ($(".q-check")) $(".q-check").textContent=this.support?"✓":"";
    if ($(".ev-check")) $(".ev-check").textContent=this.showEvents?"✓":"";
    this.renderPanel();
    this.compareBar();
    this.plot.layout();
    if (reveal) this.plot.reveal(true);
  }
  select(n, scroll=true) {
    if (!n) return;
    this.followed=null;
    this.selected=n;
    this.tab="summary";
    this.renderPanel();
    if (this.plot.resized()) this.plot.layout();
    else this.plot.paint();
    this.plot.reveal();
    this.plot.traceSelection();
    this.save();
    if (scroll && n.leaf && window.innerWidth<800 && !this.pinned)
      $("#details").scrollIntoView({block:"start",behavior:this.plot.motion.matches?"smooth":"instant"});
    if (this.pinned && n.leaf) toast(this.tree.label(n,true)+" · "+n.id);
  }
  // Follow one actual edge. Preserve zoom, comparison, filters and the user's
  // expanded branches. Only leaving the current root changes the export scope.
  follow(n) {
    if (!n || !(n.parent===this.selected || this.selected.parent===n)) return;
    if (n===this.root.parent) {
      this.root=n;
      this.crumbs();
      this.timeline();
    }
    if (n.parent===this.selected) this.open.add(this.selected);
    if (!n.leaf) this.open.add(n);
    this.followed=n;
    this.selected=n;
    this.tab="summary";
    this.renderPanel();
    this.plot.layout();
    this.plot.reveal(true);
    this.plot.traceSelection();
    this.save();
  }
  locate(n,root=null) {
    if (!n) return;
    this.followed=null;
    this.clearFilter();
    this.root=root && !root.leaf ? root:contextNode(n);
    if (this.tree.root.size<=24) this.root=this.tree.root;
    this.selected=n;
    this.tab="summary";
    this.open=initiallyOpen(this.root,n,this.tree.root.size<=24?24:17);
    this.plot.scale=1;
    this.refresh(true);
    this.plot.traceSelection();
    this.save();
    if (this.area.getBoundingClientRect().top < 0) this.area.scrollIntoView({block:"start"});
  }
  locateRecord(r) {
    const node=this.tree.byRecord.get(r.id);
    if (node) this.locate(node);
    else location.hash=treeLink(r.study==="kew4"?"g25work":r.study,r.id);
  }
  locateRank(name,initial=false) {
    const tips=this.tree.byRank.get(name);
    if (!tips) {
      if (!initial) location.hash=treeLink(this.tree.layer?.wholeKey || "joint",null,{rank:name});
      return;
    }
    const ancestor=mrca(tips);
    if (!initial || !this.tree.get(this.heldParams.id)) this.locate(ancestor);
    this.currentRank=name;
    this.filter={first:tips[0].first,last:tips.at(-1).last,set:new Set(tips.map(n=>n.id)),tips};
    const extra=ancestor.size-tips.length;
    const title=this.tree.rankName(name)+" · "+count(tips.length)+t(" 个匹配末端"," matching tips");
    const msg=extra?t("共同祖先还包括 "+count(extra)+" 个其他末端。","MRCA includes "+count(extra)+" other tips."):
      t("该标签覆盖所选分支的全部末端。","The label covers the selected clade.");
    this.notice(title+" · "+msg,`<button data-act="members">${t("列出匹配","List matches")} ${s("arrow",13)}</button>`);
    this.plot.paint();
    this.save();
  }
  searchFor(term="") {
    this.search.input.value=term;
    this.search.input.focus();
    this.search.update();
    this.search.input.scrollIntoView({block:"nearest"});
  }
  toggle(n) {
    if (!n || n.leaf) return;
    if (n===this.root) {
      if (n.parent) this.locate(n,n.parent);
      else this.open=initiallyOpen(n,n);
    } else if (this.open.has(n)) this.open.delete(n);
    else this.open.add(n);
    const previous=this.plot.entries;
    this.selected=n;
    this.tab="summary";
    this.refresh(true);
    this.plot.unfold(previous);
    this.save();
  }
compareBar() {
    const bar=$("#compare-bar"),n=this.comparing.length;
    $(".compare-btn b").hidden=!n;
    $(".compare-btn b").textContent=n;
    bar.hidden=n===0;
    if (!n) return;
    bar.innerHTML=`<div class="compare-choices">
      ${this.comparing.map(id=>{
        const node=this.tree.get(id);
        return `<button class="chosen-item" data-act="compare-drop" data-id="${id}">
          ${h(node.leaf?node.name:this.tree.label(node))}${s("close",13)}</button>`;
      }).join("")}
      <button data-act="find-next" class="text-btn">${s("plus",15)} ${t("继续选择","Add")}</button></div>
      <button data-act="compare" class="btn primary" ${n<2?"disabled":""}>${t("查看比较","Compare")} ${s("arrow",15)}</button>`;
  }
  openCompare() {this.showModal(compareDialog(this),"wide");}
  compareToggle(id) {
    if (this.comparing.includes(id)) this.comparing=this.comparing.filter(k=>k!==id);
    else this.comparing.push(id);
    this.compareBar();
    this.plot.paint();
    this.renderPanel();
    this.save();
    if (this.modal.open) this.openCompare();
    else if (this.comparing.length===1) toast(t("已选 1 项。再选一个取样或分支即可比较。","Select another tip or clade to compare."));
    else if (this.comparing.length>1) this.openCompare();
  }
  fullscreen() {
    this.pinned=!this.pinned;
    document.body.classList.toggle("pinned",this.pinned);
    this.branches.render();
    const button=$('[data-act="fullscreen"]');
    button.innerHTML=s(this.pinned?"close":"full");
    const label=this.pinned?t("退出大图","Exit full view"):t("展开画布","Expand canvas");
    button.title=label;
    button.setAttribute("aria-label",label);
    requestAnimationFrame(()=>{this.plot.layout();this.plot.reveal(true);});
  }
  listDialog(label,nodes) {
    this.showModal(`<div class="simple-dialog">
      <div class="dialog-head"><h2>${h(label)}</h2>${iconButton("dismiss","close",t("关闭","Close"))}</div>
      <div class="sample-list">${nodes.map(n=>`<button data-act="locate" data-id="${n.id}">
        <span>${h(n.leaf?n.name:this.tree.label(n))}</span><small>${h(n.code||n.id)} · ${count(n.size)}</small>
      </button>`).join("")}</div></div>`);
  }
  export(format) {
    const {root,tree}=this;
    if (format==="newick") {
      const build=n=>(n.leaf?"":"("+n.children.map(build).join(",")+")")+
        "'"+n.id.replaceAll("'","''")+"'";
      download(tree.key+"-"+root.id+".nwk","text/plain",build(root)+";\n");
    } else {
      const protect=value=>String(value || "").replace(/[\r\t\n]/g," ").replace(/^[=+@-]/g,v=>"'"+v);
      const lines=tree.leaves.slice(root.first,root.last+1).map(n=>[
        this.view,n.id,n.name,n.records.map(r=>r.id).join(","),n.records.map(r=>r.sample).join(",") || n.sample
      ].map(protect).join("\t"));
      download(this.view+"-"+root.id+".tsv","text/tab-separated-values",
        "view\ttip\tlabel\trecords\tsamples\n"+lines.join("\n")+"\n");
    }
  }
  async action(act,el,e) {
    const id=el.dataset.id, tree=this.tree;
    if (act==="views" || act==="options") {
      const menu=$(".dropdown",el.parentElement);
      const show=menu.hidden;
      this.hideMenus();
      if (show) {menu.hidden=false;el.setAttribute("aria-expanded","true");}
      return;
    }
    this.hideMenus();
    if (this.modal.open && !["compare-drop","copy","versions"].includes(act)) this.modal.close();
    switch(act) {
      case "dismiss": break;
      case "overview":overview(this);break;
      case "return-tree":
        this.plot.surface.focus({preventScroll:true});
        this.area.scrollIntoView({block:"start",behavior:this.plot.motion.matches?"smooth":"instant"});
        break;
      case "switch": return this.switchView(id);
      case "rank": this.locateRank(id); break;
      case "clear-notice": this.clearFilter();this.plot.paint();this.save();break;
      case "same": this.searchFor(id);break;
      case "root": {
        const n=tree.get(id);
        if (n===this.root && n.parent) this.locate(n,n.parent);
        else this.locate(n,n);
        break;
      }
      case "focus": this.locate(this.selected,this.selected);break;
      case "step-prev":case "step-next": this.branches.page(act==="step-prev"?-1:1);break;
      case "step-details":
        $("#details").scrollIntoView({block:"start",behavior:this.plot.motion.matches?"smooth":"instant"});
        break;
      case "parent":case "step-up":case "step-down": {
        const up=act!=="step-down";
        this.follow(up ? this.selected.parent : tree.get(id));
        if (act==="parent" && this.branches.narrow.matches) this.area.scrollIntoView({block:"start"});
        if (e.detail===0) {
          const focus=$(up?".child-row[data-returned]":".child-row");
          (focus || $('[data-act="step-up"]') || $('[data-act="parent"]') || this.plot.surface).focus({preventScroll:true});
        }
        break;
      }
      case "locate": this.locate(tree.get(id));break;
      case "locate-mrca": {
        const n=tree.get(id);
        this.locate(n,n);
        for (const key of this.comparing) {
          for (const parent of ancestors(tree.get(key)).slice(0,-1)) {
            if (contains(n,parent)) this.open.add(parent);
          }
        }
        this.refresh(true);break;
      }
      case "ancestry":this.listDialog(t("上溯路径","Ancestry"),ancestors(this.selected).reverse());break;
      case "members":this.listDialog(this.tree.rankName(this.currentRank),this.filter.tips);break;
      case "panel":this.tab=id;this.renderPanel();this.save();$('.spec-tabs [aria-pressed=true]').focus({preventScroll:true});break;
      case "compare-add":this.compareToggle(this.selected.id);break;
      case "compare-drop":this.compareToggle(id);break;
      case "compare-clear":this.comparing=[];this.refresh();this.save();break;
      case "compare":if (!this.comparing.length) this.compareToggle(this.selected.id);this.openCompare();break;
      case "versions":return versions(this);
      case "find-next":if (this.pinned) this.fullscreen();this.searchFor();break;
      case "plate":this.showModal(plateDialog(),"plate-dialog");break;
      case "copy":return copyLink(this.modal.open ? new URL(treeLink(this.view,this.selected.id,{...this.params(),dialog:1}),location).href : location.href);
      case "slice":this.slice();break;
      case "plus":this.plot.zoom(1.2);break;
      case "minus":this.plot.zoom(1/1.2);break;
      case "fit":this.plot.zoom(1/this.plot.scale);this.plot.reveal(true);break;
      case "reset":this.plot.scale=1;this.open=initiallyOpen(this.root,this.selected,this.root.size<=24?24:17);this.refresh(true);break;
      case "fullscreen":this.fullscreen();break;
      case "support":this.support=!this.support;this.refresh();this.save();break;
      case "show-events":this.showEvents=!this.showEvents;this.refresh();break;
      case "fold-all":this.open=new Set([this.root]);this.selected=this.root;this.refresh(true);this.save();break;
      case "open-all":this.open=new Set(this.tree.nodes.filter(n=>!n.leaf && contains(this.root,n)));this.refresh(true);break;
      case "newick":case "tips":this.export(act);break;
      case "help":this.showModal(`<div class="simple-dialog"><div class="dialog-head">
        <h2>${t("怎样读这棵树","Reading the tree")}</h2>${iconButton("dismiss","close",t("关闭","Close"))}</div>
        <h4>${t("浏览","Navigate")}</h4>
        <p>${t("点分叉后，在「直接子支」里逐层选择，树图会跟随。点 ↑ 返回上一级。子支多时，可按名称、编号或所含取样筛选。数字表示末端数，叶片表示单份取样。手机上点「详情」查看证据。","Select a fork and follow its direct children. The tree tracks your selection. Use ↑ to go back one level. Filter large forks by name, ID or a tip within a branch. Numbers count tips and a leaf marks one tip. On phones, tap Details for evidence.")}</p>
        <p>${t("再点已选的分叉可折叠，点三角形或收起的分支名可展开。点路径左侧的树形图标可查完整上溯路径。","Reselect a fork to collapse it. Select a triangle or folded label to expand. The tree icon lists ancestors.")}</p>
        <h4>${t("移动与选择","Move and select")}</h4>
        <p>${t("用滚轮、手指滑动或鼠标拖动浏览大树。按 Ctrl 或 ⌘ 加滚轮缩放。键盘聚焦画布后用方向键选择，按回车展开或折叠，按 0 还原比例。","Scroll or drag a large tree. Ctrl or ⌘ plus wheel zooms. With the canvas focused, arrow keys move, Enter toggles and 0 resets zoom.")}</p>
        <h4>${t("查询与比较","Search and compare")}</h4>
        <p>${t("检索学名、中文名、异名或编号。按科目名定位时，取所有匹配末端的最近共同祖先，可能同时含其他材料。依次加入两个或多个末端或分支即可比较。","Search names, synonyms or IDs. Family and order searches locate all matching tips at their MRCA, which can also include others. Add two or more tips or nodes to compare.")}</p>
        <p>${t("导出作用于当前聚焦的完整子树，包括暂时收起的分支。Newick 只保留拓扑与节点编号，TSV 对照末端名称。","Exports include the full focused subtree, even folded branches. Newick contains topology and IDs only. TSV maps tip labels.")}</p>
        <a href="${link("about")}">${t("了解研究方法","Read the methods")} ${s("arrow",15)}</a></div>`);break;
    }
  }
}
