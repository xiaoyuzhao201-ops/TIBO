import {t,tx,h,fold,s,lang,studyName,count,treeLink,eventLink,reviewLink,caseLink,$,addTo,unique,toast} from "./lib.js";
import {researchLink,disputeText} from "./layers.js";
import {firstTip,viewName,mrca,firstOrder} from "./models.js";

export function searchBox() {
  const aria = t("检索取样、名称、分支或事件","Search names, samples, clades or events");
  return `<div class="search-wrap">
    <div class="search-bar">${s("search",21)}
      <input type="search" id="lookup" role="combobox" aria-expanded="false" aria-autocomplete="list"
       aria-controls="suggestions" autocomplete="off" spellcheck="false" autocapitalize="off" aria-label="${aria}"
       placeholder="${t("搜索中文名、学名、异名或编号","Names, synonyms or IDs")}">
      <kbd>${navigator.platform.includes("Mac")?"⌘":"Ctrl"} K</kbd>
    </div>
    <div class="suggest-wrap" hidden><div id="suggestions" role="listbox"></div></div></div>`;
}

const quality = (x,q) => x === q ? 0 : x.startsWith(q) ? 1 : x.includes(q) ? 3 : 10;
const hint = x => `<small>${h(x)}</small>`;

export class Search {
  constructor(app) {
    this.app = app;
    this.lib = app.lib;
    this.input = $("#lookup");
    this.results = $("#suggestions");
    this.wrap = this.results.parentElement;
    const bind = (target,type,fn)=>target.addEventListener(type,fn,{signal:app.signal});
    bind(this.input,"input",()=>this.update());
    bind(this.input,"focus",()=>this.update());
    bind(this.input,"click",()=>{if (this.wrap.hidden) this.update();});
    bind(this.input, "keydown",e=>{
      if (e.isComposing) return;
      if (e.key === "Escape") {this.close();this.input.blur();e.preventDefault();return;}
      if (e.key === "Enter") {
        e.preventDefault();
        if (this.items[this.pos]) this.pick(this.pos);
        return;
      }
      if (!["ArrowUp","ArrowDown"].includes(e.key)) return;
      e.preventDefault();
      if (this.wrap.hidden) this.update();
      if (this.items.length) this.focus((this.pos+(e.key === "ArrowDown"?1:-1)+this.items.length)%this.items.length);
    });
    bind(this.results,"mousedown",e=>e.preventDefault());
    bind(this.results,"click",e=>{
      const option = e.target.closest("[data-result]");
      if (option) this.pick(Number(option.dataset.result));
    });
    bind(document,"pointerdown",e=>{if (!e.target.closest(".search-wrap")) this.close();});
    bind(document,"focusin",e=>{if (!e.target.closest(".search-wrap")) this.close();});
    bind(document,"keydown",e=>{
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase()==="k") {
        e.preventDefault();
        this.input.focus();
        this.input.select();
      }
    });
    this.items = [];
    this.pos = 0;
  }

  close() {
    this.wrap.hidden = true;
    this.input.setAttribute("aria-expanded","false");
    this.input.removeAttribute("aria-activedescendant");
  }

  focus(i, scroll=true) {
    if (this.pos>=0) this.results.querySelector("#sr-"+this.pos)?.setAttribute("aria-selected","false");
    this.pos = i;
    const el = this.results.querySelector("#sr-"+i);
    if (!el) return;
    el.setAttribute("aria-selected","true");
    this.input.setAttribute("aria-activedescendant",el.id);
    if (scroll) el.scrollIntoView({block:"nearest"});
  }

  pick(i) {
    const item = this.items[i];
    this.close();
    this.input.value = "";
    this.input.blur();
    if (!item) return;
    if (item.href) {location.hash = item.href;return;}
    if (item.rank) this.app.locateRank(item.rank);
    else if (item.node) this.app.locate(item.node);
    else if (item.rec) this.app.locateRecord(item.rec);
  }

  prepare() {
    const lib = this.lib;
    const registry=this.app.tree.registry;
    if (!registry.searchIndex) {
      registry.searchIndex = [...registry.records.values()].map(r=> {
        const labels = lib.vernacular(r.name).aliases;
        return {rec:r, name:fold(r.name), aliases:labels.map(fold),
          ids:[r.id,r.sample,r.unit,r.accession,r.accepted].filter(Boolean).map(fold)};
      });
    }
    if (lib.synonyms && !lib.nameIndex) {
      lib.nameIndex = [];
      for (const [id, group] of Object.entries(lib.synonyms)) {
        for (const [uid,name,author,ipni] of group)
          lib.nameIndex.push([id,uid,fold(name),fold(name+" "+author),ipni,name,author]);
      }
    }
  }

  find(q) {
    const {lib,app} = this;
    const tree = app.tree;
    this.prepare();
    const matches = [];
    const records = new Map();
    const put = (r,score,via) => {
      const prev = records.get(r.id);
      if (prev && prev.score <= score) return;
      records.set(r.id, {rec:r,score,via});
    };
    const key = q.trim().toLowerCase();
    const node = tree.get(key);
    if (node) matches.push({node,score:tree.layer?-6:-4,main:tree.label(node,true),info:node.id,kind:viewName(tree.key)});
    const suggested = lib.orig.get(key) || (lib.base.has(key) && key);
    if (!node && suggested && !tree.get(suggested)) matches.push({score:-3,main:key,
      kind:t("候选分支","Candidate"),info:viewName("candidate"),href:treeLink("candidate",suggested)});
    if (node?.dispute) matches.push({score:-5.5,main:disputeText(node.dispute),info:node.code,
      kind:"G"+tree.layer.study,href:researchLink(tree,node.code)});
    if (tree.registry.units.has(key)) matches.push({score:-3,main:unique(tree.registry.units.get(key).map(r=>r.name)).join(" / "),
      kind:t("取样单位","Unit"),info:key,href:treeLink(tree.layer?.wholeKey || "joint",key)});
    for (const rank of lib.ranks.values()) {
      const matched = Math.min(quality(fold(rank.name),q),quality(fold(rank.zh),q));
      if (matched>=10) continue;
      const inView = tree.byRank.get(rank.name);
      const size = inView?.length ?? rank.records.length;
      matches.push({score:matched-.2,rank:rank.name,main:rank.name,alt:rank.zh,
        kind:rank.level==="family"?t("科名","Family"):t("目名","Order"),
        info:count(size) + (inView ? t(" 个末端"," tips"):t(" 条来源记录"," records"))});
    }
    for (const row of tree.registry.searchIndex) {
      const {rec, name, aliases, ids} = row;
      let score = quality(name,q);
      let via = "";
      if (score>0) {
        for (const a of aliases) score=Math.min(score,quality(a,q));
        if (q.length>=3) for (const a of ids) {
          const candidate = quality(a,q);
          if (candidate<score) {via=a;score=candidate;}
        }
      }
      if (score<10) put(rec,score,via);
    }
    if (lib.nameIndex && q.length>1 && /^[a-z0-9×]/.test(q)) {
      for (const [tid,uid,name,full,ipni,latin,author] of lib.nameIndex) {
        const match = Math.min(quality(name,q),quality(full,q),ipni === q || uid === q ? 0 : 10);
        if (match>3) continue;
        for (const r of lib.accepted.get(tid)) {
          const via = (uid===tid?t("接受名","Accepted"):t("异名","Synonym"))+" · "+latin+" "+author;
          put(r,match+.45,via);
        }
      }
    }
    const sorted = [...records.values()].sort((a,b)=>{
      const x=a.rec, y=b.rec;
      return a.score-b.score || Number(tree.byRecord.has(y.id))-Number(tree.byRecord.has(x.id)) ||
        Number(y.study==="kew4")-Number(x.study==="kew4") || x.name.localeCompare(y.name) || x.id.localeCompare(y.id);
    });
    for (const item of sorted.slice(0,36)) {
      const r = item.rec, common = lib.vernacular(r.name);
      matches.push({...item, main:r.name, alt:t(common.zh,common.en),
        kind:studyName(r.study),info:item.via || r.sample+" · "+r.id});
    }
    for (const row of lib.events.values()) {
      const m = Math.min(quality(fold(row.id),q),quality(fold(row.title.zh),q),quality(fold(row.title.en),q));
      if (m<10) matches.push({main:tx(row.title),info:row.id,kind:"TEL",score:m+.6,href:eventLink(row.id)});
    }
    const recent=lib.reviews.get(lib.anchors.get(key) || key);
    if (recent && !tree.layer) matches.push({main:t("近邻检验","Nearest exterior")+" · "+recent.node,
      info:recent.contexts+t(" 项比较"," comparisons"),kind:"G25",score:-4.9,href:reviewLink(recent.node)});
    if (!tree.layer && lib.cases.has(key)) matches.push({main:t("直接比较","Direct comparisons")+" · "+key,
      info:verdict(lib.cases.get(key)),kind:"G23",score:-5,href:caseLink(key)});
    for (const n of tree.study ? tree.nodes : []) {
      if (n!==node && n.data.label && [n.data.label.zh,n.data.label.en,n.name,n.id].some(x=>fold(x)===q))
        matches.unshift({node:n,score:-3,main:tree.label(n),info:n.id,kind:viewName(tree.key)});
    }
    return {list:matches.sort((a,b)=>a.score-b.score).slice(0,36),many:sorted.length>36};
  }

  update() {
    const q = fold(this.input.value);
    if (!this.lib.synonyms && !this.wait) {
      this.wait = this.lib.loadNames().then(()=>{
        if (!this.wrap.hidden && !this.app.signal.aborted) this.update();
      }).catch(()=>{this.wait=null;toast(t("异名索引未载入，稍后可重试","Synonym index unavailable. Try again later."));});
    }
    const {list,many} = q?this.find(q):{list:[
      {main:"Zostera marina",alt:t("大叶藻","eelgrass"),kind:"Kew 4.0",info:firstTip,rec:this.lib.records.get(firstTip)},
      {main:"Alismatales",alt:t("泽泻目",""),kind:t("目名","Order"),info:t("按参考标签定位","Locate reference labels"),rank:"Alismatales"},
      {main:"Arabidopsis thaliana",alt:t("拟南芥","thale cress"),kind:"Kew 4.0",
        info:t("取样记录","Sample"),rec:this.lib.names.get("Arabidopsis thaliana")?.find(r=>r.study==="kew4")},
      {main:t("铃兰属分歧","Convallaria conflict"),kind:"G23",info:"i10-n01605",href:caseLink("i10-n01605")}
    ].filter(item=>item.rec || item.rank || item.href)};
    this.items = list;
    this.results.innerHTML = `<div class="sr-heading">${!q?t("试试这些检索","Try a search"):
      many?t("仅列前 36 项，可继续输入","First 36 matches. Type to narrow down."):
      t("检索结果","Matches")}${q && !this.lib.synonyms?t(" · 正在载入异名"," · Loading synonyms"):""}</div>`+
      (list.map((r,i)=>`<div id="sr-${i}" role="option" aria-selected="false" data-result="${i}" class="result">
        <span><strong>${h(r.main)}</strong> ${h(r.alt)}${hint(r.info)}</span><em>${h(r.kind)}</em>
      </div>`).join("") || `<p class="empty-note">${t("未找到匹配记录。试试学名、科名或取样号。","No match. Try a scientific name, family or sample ID.")}</p>`);
    this.results.scrollTop = 0;
    this.wrap.hidden = false;
    this.input.setAttribute("aria-expanded","true");
    this.focus(0,false);
  }
}
function verdict(c) {
  return count(c.comparisons) + t(" 项分支比较"," comparisons");
}
