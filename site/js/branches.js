import {t, h, s, count, fold, $, iconButton, clamp} from "./lib.js";

// A page is only a window over the direct children, never a synthetic clade.
const pageSize=3;
export class Branches {
  constructor(app) {
    this.app=app;
    this.host=document.createElement("section");
    this.host.className="branch-steps";
    this.host.setAttribute("aria-label",t("直接子支","Direct children"));
    this.narrow=matchMedia("(max-width:799px)");
    this.narrow.addEventListener("change",()=>this.render(),{signal:app.signal});
    this.positions=new WeakMap();
    this.labels=new WeakMap();
    this.host.addEventListener("input",e=>{
      this.position.query=e.target.value;
      this.position.page=0;
      this.rows();
    });
    this.host.addEventListener("keydown",e=>{
      if (e.isComposing || !e.target.matches("input")) return;
      if (e.key==="Enter") {
        e.preventDefault();
        $(".child-row",this.host)?.focus({preventScroll:true});
      } else if (e.key==="Escape") {
        e.stopPropagation();
        e.preventDefault();
        e.target.value=this.position.query="";
        this.position.page=0;
        this.rows();
      }
    });
  }

  // Keep exactly one set of choices. The sidebar is below the fold on phones
  // and inaccessible in full screen, so use the same content above the plot.
  render() {
    const {app,host}=this;
    const {selected:n,tree}=app;
    const inline=app.pinned || this.narrow.matches;
    const previous=this.node;
    this.node=n;
    host.remove();
    if ((n.leaf && !(inline && app.followed===n)) || (!inline && app.tab!=="summary")) return;
    const inherited=n.parent===previous && app.followed===n ? this.position?.query : "";
    this.position=((previous===n || previous?.parent===n) && this.positions.get(n)) || {query:"",page:0};
    if (inherited && n.children.some(child=>this.matches(child,fold(inherited)))) {
      this.position={query:inherited,page:0};
    }
    this.positions.set(n,this.position);
    const parent=n.parent ? iconButton("step-up","up",t("返回上一级","Parent branch")+" · "+tree.label(n.parent,true)) : "";
    const label=t("筛选子支或取样","Filter branches or tips");
    const many=!n.leaf && (n.children.length>pageSize || this.position.query);
    const title=inline ? tree.label(n,true) : t("直接子支","Direct children");
    host.innerHTML=`<div class="step-head">${parent}
      <strong title="${h(title)}">${h(title)}</strong>
      ${!n.leaf?`<span class="step-count">${count(n.children.length)}${inline?t(" 个子支"," children"):""}</span>`:""}
      ${inline && !app.pinned?`<button class="text-btn" data-act="step-details">${t("详情","Details")}${s("down",14)}</button>`:""}
    </div>
    ${many?`<div class="step-filter">
      <label>${s("search",15)}<input type="search" placeholder="${label}" aria-label="${label}" autocomplete="off" autocapitalize="off" spellcheck="false" value="${h(this.position.query)}"></label>
      ${iconButton("step-prev","left",t("上一组子支","Previous children"))}
      <output></output>${iconButton("step-next","right",t("下一组子支","Next children"))}
    </div>`:""}
    ${n.leaf?"":'<div class="step-list"></div>'}`;
    if (!n.leaf) this.rows(previous?.parent===n ? previous : null);
    if (inline) app.area.insertBefore(host,app.plot.surface);
    else $(".spec-body").prepend(host);
  }

  matches(n,query) {
    const {tree}=this.app;
    if (!this.labels.has(n)) {
      const values=[tree.label(n),tree.label(n,true),n.id,n.code];
      if (n.leaf) values.push(n.name,tree.tipLabel(n),n.sample,...n.records.flatMap(r=>[r.id,r.sample,r.accession]));
      this.labels.set(n,fold(values.join(" ")));
    }
    if (this.labels.get(n).includes(query)) return true;
    if (n.leaf) return false;
    for (let j=n.first;j<=n.last;j++) if (this.matches(tree.leaves[j],query)) return true;
    return false;
  }

  rows(returning=null) {
    const {host,node,position}=this, {tree}=this.app;
    const query=fold(position.query);
    let items=query ? node.children.filter(n=>this.matches(n,query)) : node.children;
    if (returning) {
      // The user can also walk back from a branch selected outside this list.
      if (!items.includes(returning)) {
        items=node.children;
        $("input",host).value=position.query="";
      }
      position.page=Math.floor(items.indexOf(returning)/pageSize);
    }
    const pages=Math.ceil(items.length/pageSize);
    position.page=clamp(position.page,0,Math.max(0,pages-1));
    const start=position.page*pageSize;
    const output=$("output",host);
    if (output) {
      const prev=$('[data-act="step-prev"]',host),next=$('[data-act="step-next"]',host);
      prev.hidden=next.hidden=pages<=1;
      prev.disabled=!position.page;
      next.disabled=position.page+1>=pages;
      output.textContent=pages>1 ? (position.page+1)+" / "+pages :
        count(items.length)+t(" 个匹配",items.length===1?" match":" matches");
    }
    const list=$(".step-list",host);
    list.innerHTML=items.slice(start,start+pageSize).map(n=>{
      const label=tree.label(n,true);
      const detail=n.leaf ? n.name : tree.leaves[n.first].name+" … "+tree.leaves[n.last].name;
      const hint=label===detail ? "" : detail;
      const title=[label,hint,n.id].filter(Boolean).join(" · ");
      return `<button class="child-row" data-act="step-down" data-id="${h(n.id)}" title="${h(title)}"${n===returning?' data-returned="true"':""}>
        <span>${h(label)}${hint?`<small>${h(hint)}</small>`:""}</span>
        ${n.leaf?s("leaf",15):`<b>${count(n.size)}</b>`}${s("right",14)}
      </button>`;
    }).join("") || `<p role="status">${t("未找到匹配的子支","No matching children")}</p>`;
  }

  page(by) {
    this.position.page+=by;
    this.rows();
  }
}
