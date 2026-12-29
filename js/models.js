import {t, tx, unique, fold, file, keyed, addTo, count, lang, studyName} from "./lib.js";

import {layerFamilies,layerFamily,layerName,layerSpec,layerAnchors,layerWhole,LayerIndex} from "./layers.js";

export const firstTip = "tbm014968";
export const firstRoot = "tbc969295fc8d3a1400f181";
export const firstOrder = "tbc9d3184c08f1ec0cb2caf";
export const recentViews = ["g25work","g25strict","g24work","g24strict"];
export const mainViews = [...layerAnchors,...recentViews,"working","replicated","challenged","local","published","genetic","both","candidate"];
const legacyUnits = ["joint","stable","tested"];
export const allViews = [...layerWhole,...legacyUnits];
export const g11Views = ["g11loci","g11original"];
export const papers = ["ma07","ma10","pa14","ch18","pa70","h0","h1","h2"];
export const originals = ["kew4","nuclear","chen","onekp","dates"];
export const timeViews = ["ch18","dates","pa70"];
export const families = {
  ...layerFamilies,
  g25:recentViews.slice(0,2), g24:recentViews.slice(2),
  g23:["working","challenged","replicated"],
  g22:["published","genetic","both","local","candidate"],
  g11:g11Views, joint:legacyUnits, source:originals.slice(0,4),
  time:timeViews, tel:["ma07","ma10","pa14","figure","li23","h0","h1","h2"]
};
export const familyName = id => layerFamily(id) || ({
  g25:t("G25 · 近邻检验","G25 · Nearest exterior"),
  g24:t("G24 · 对照 Kew 原树","G24 · Kew comparison"),
  g23:t("G23 · 直接比较", "G23 · Direct challenges"),
  g22:t("G10–22 · 原筛选", "G10–22 · Previous filters"),
  g11:t("G11 · 稳健性试验", "G11 · Robustness study"),
  joint:t("G21 · 全部取样单位", "G21 · All sampling units"),
  source:t("发表核树", "Published nuclear trees"),
  time:t("年代树", "Time trees"),
  tel:t("TEL · 文献案例", "TEL · Study trees")
}[id]);
export const viewName = key => layerName(key) || ({
  g25work:t("G25 · 工作树","G25 · Working tree"),
  g25strict:t("G25 · 严格复核","G25 · Strict review"),
  g24work:t("G24 · 工作树","G24 · Working tree"),
  g24strict:t("G24 · 严格复核","G24 · Strict review"),
  working:t("G23 · 工作树","G23 · Working tree"),
  replicated:t("G23 · 跨研究同向","G23 · Replicated"),
  challenged:t("G23 · 严格复核","G23 · Strict review"),
  local:t("G22 · 局部通过","G22 · Local screen"),
  published:t("G22 · 发表树无交叉","G22 · No published conflict"),
  genetic:t("G22 · 位点同向","G22 · Locus support"),
  both:t("G22 · 两项均通过","G22 · Joint screen"),
  candidate:t("G10 · 全部候选","G10 · All candidates"),
  g11loci:t("G11 · 位点复核后","G11 · Locus screen"),
  g11original:t("G11 · 原方案","G11 · Original protocol"),
  joint:t("G21 · 联合拟合","G21 · Joint fit"),
  stable:t("跨版稳定","Across editions"),
  tested:t("稳定且锚点复核","Stable + anchor check"),
  kew4:t("Kew 4.0 原树","Kew 4.0 source"),
  nuclear:t("Zuntini 2024 原树","Zuntini 2024 source"),
  chen:t("Chen 2022 泽泻目","Chen 2022 · Alismatales"),
  onekp:t("OneKP 被子植物","OneKP · Angiosperms"),
  dates:t("Zuntini · 9,511 份取样","Zuntini · 9,511 samples"),
  ch18:t("Chen · 泽泻目 18 种","Chen · 18 Alismatales"),
  pa70:t("Zuntini · 70 个目级标签","Zuntini · 70 order labels"),
  ma07:t("海草 · 主树","Seagrasses · Backbone"),
  ma10:t("海草 · 含补绘支","Seagrasses · Illustrated"),
  pa14:t("泽泻目 · 十四科","Alismatales · 14 families"),
  figure:t("OneKP · 加倍假说","OneKP · WGD hypotheses"),
  li23:t("Li · 质体树","Li · Plastid tree"),
  h0:t("泽泻目 H0 · 核树","Alismatales H0 · Nuclear"),
  h1:t("泽泻目 H1 · 网络投影","Alismatales H1 · Network"),
  h2:t("泽泻目 H2 · 备选","Alismatales H2 · Alternative")
}[key] || key);
export const isView = key => Object.values(families).some(v => v.includes(key));

export class Library {
  async load() {
    const [catalog, original, papersData, chinese, wd, update] = await Promise.all([
      file("catalog"), file("g23"), file("papers"), file("vernacular",true), file("wikidata",true), file("atlas25")
    ]);
    let at=0;
    const anchor={...original,views:original.views.concat(update.views),
      counts:{...original.counts,...update.counts},nodes:original.nodes.map(raw=>{
        if (raw.length===3) return raw;
        const row=raw.slice();
        row[3] |= parseInt(update.masks[at++],16) << original.views.length;
        return row;
      })};
    if (at!==update.masks.length) throw new Error("Incompatible topology index");
    this.reviews=new Map(update.branches.map(c=>[c.node,c]));
    Object.assign(this, {catalog, anchor, papers: papersData});
    this.chinese = new Map(chinese.map(([name, ...rest]) => [name, rest]));
    this.hints = new Map(wd.map(([name, ...rest]) => [name, rest]));
    this.taxa = keyed(papersData.taxa);
    this.events = keyed(papersData.events);
    this.sources = keyed(papersData.sources);
    this.evidence = keyed(papersData.evidence);
    this.lineages = keyed(papersData.lineages);
    this.eventTags = new Map();
    this.exactEvents = new Map();
    this.recordEvents = new Map();
    for (const r of papersData.placements) {
      for (const node of r.nodes) addTo(this.exactEvents,node,r.event);
    }
    for (const e of papersData.events) {
      for (const id of e.taxa) addTo(this.eventTags,this.taxa.get(id)?.latin,e.id);
      if (e.lineage) {
        const key = this.lineages.get(e.lineage).anchor;
        addTo(this.exactEvents,key,e.id);
        for (const sample of papersData.scope[key]) addTo(this.recordEvents,sample,e.id);
      }
    }
    this.records = new Map();
    this.sampleMap = new Map();
    this.units = new Map();
    this.names = new Map();
    this.ranks = new Map();
    this.userLabels = new Map();
    this.accepted = new Map();
    for (const [id,sample,unit,study,name,family,order,match,accepted,flag,accession,refConflict] of catalog.rows) {
      const rec = {id,sample,unit,study,name,family,order,match,accepted,flag,accession,refConflict};
      this.records.set(id,rec);
      this.sampleMap.set(sample,rec);
      addTo(this.units,unit,rec);
      addTo(this.names,name,rec);
      if (accepted) addTo(this.accepted, accepted, rec);
      for (const [level,k] of [["order",order],["family",family]]) {
        if (!k) continue;
        if (!this.ranks.has(k)) this.ranks.set(k,{name:k,level,records:[],zh:catalog.ranks[k]?.[0]});
        this.ranks.get(k).records.push(rec);
      }
    }
    this.ord = new Map();
    this.orig = new Map();
    this.base = new Map();
    this.anchors = new Map();
    anchor.nodes.forEach((row,i) => {
      const code = gcode(i);
      this.orig.set(code,row[1]);
      this.base.set(row[1],i);
      if (row[2]) this.ord.set(row[2],this.records.get(row[1]));
      else this.anchors.set(row[1],code);
    });
    this.cases = new Map(anchor.cases.map(c => [c.node, c]));
    this.cache = new Map();
    return this;
  }

  vernacular(latin) {
    if (this.userLabels.has(latin)) return this.userLabels.get(latin);
    const [ch, aliases=[]] = this.catalog.labels[latin] || [];
    const [wd,hans,zh,hant,en] = this.hints.get(latin) || [];
    const trusted = this.chinese.get(latin)?.[0] || (ch !== latin ? ch : "");
    const names = unique([trusted, ...aliases, hans, zh, hant, en]);
    const result = {zh:trusted || hans || zh || hant || "", trusted, wd, en:en || "", aliases:names};
    this.userLabels.set(latin,result);
    return result;
  }

  async loadNames() {
    if (!this.synonyms) this.synonyms = await file("names");
    return this.synonyms;
  }

  caseLabels(id) {
    const start = this.base.get(this.orig.get(id) || id);
    if (start == null) return [];
    const list = [];
    for (let i=start+1; i<this.anchor.nodes.length; i++) {
      const [p, , ord] = this.anchor.nodes[i];
      if (p < start) break;
      if (ord) list.push(this.ord.get(ord));
    }
    return list;
  }

  async tree(view) {
    if (!isView(view)) throw new Error("Unknown tree");
    if (this.cache.has(view)) return this.cache.get(view);
    if (layerSpec(view) && !this.layers) {
      const data=await file("layers");
      this.layers ??= new LayerIndex(this,data);
    }
    const input = layerSpec(view)?.study===40 ? await file("conditional") : g11Views.includes(view) ? await file("g11") : legacyUnits.includes(view) ? await file("joint") :
      originals.includes(view) ? await file(view) : null;
    const tree = new Tree(this,view,input);
    if (this.cache.size > 1) this.cache.delete(this.cache.keys().next().value);
    this.cache.set(view,tree);
    return tree;
  }
}

const gcode = i => "i10-n" + String(i+1).padStart(5,"0");
const mergeLabels = (arr,key) => {
  const items = [];
  for (const node of arr) {
    const labels = node[key];
    if (labels == null) return null;
    for (const name of labels) {
      if (!name) return null;
      if (!items.includes(name)) items.push(name);
      if (items.length > 2) return null;
    }
  }
  return items;
};

export class Tree {
  constructor(lib,key,input) {
    this.lib = lib;
    this.key = key;
    this.layer = layerSpec(key);
    this.registry = this.layer ? lib.layers : lib;
    this.anchor = mainViews.includes(key);
    this.latest = recentViews.includes(key) || key==="candidate";
    const strict = key.startsWith("g24")?"g24strict":this.latest?"g25strict":"challenged";
    this.strongMask = this.layer?.strongMask ?? (1 << lib.anchor.views.indexOf(strict));
    this.joint = allViews.includes(key);
    this.g11 = g11Views.includes(key);
    this.dated = timeViews.includes(key);
    this.study = lib.papers.trees.find(t => t.id === key);
    this.network = lib.papers.reticulations.filter(n=>n.tree === key);
    this.nodes = [];
    this.byId = new Map();
    this.byRecord = new Map();
    this.bySource = new Map();
    this.byRank = new Map();
    this.leaves = [];
    if (this.anchor) this.makeAnchor();
    else if (this.g11) this.makeG11(input);
    else if (this.layer?.study===40) this.registry.makeConditional(this,input);
    else if (this.layer?.whole) this.registry.makeWhole(this);
    else if (this.joint) this.makeJoint(input);
    else if (this.study) this.makeStudy();
    else this.makePublished(input);
    this.root = this.nodes[0];
    this.index();
  }

  insert(parent, id, fields) {
    const n = {id,parent,children:[],depth:parent ? parent.depth + 1 : 0,records:[], ...fields};
    if (parent) parent.children.push(n);
    this.nodes.push(n);
    this.byId.set(id,n);
    if (n.code) this.bySource.set(n.code,n);
    return n;
  }

  makeAnchor() {
    const {nodes,views,gates} = this.lib.anchor;
    const mask = this.layer?.mask ?? (1 << views.indexOf(this.key));
    const idx = [];
    nodes.forEach((row,i) => {
      const [p,id,ordinal,oldFlags,gate,loci,q1,gcf,min,pooled,forced,starts,oldOutside] = row;
      const flags=this.layer ? this.registry.flags[i] : oldFlags;
      const outside=this.layer ? this.registry.data.outside[i+1] ?? oldOutside : oldOutside;
      const parent = idx[p];
      if (p>=0 && !ordinal && this.key !== "candidate" && !(flags & mask)) {
        idx.push(parent);
        return;
      }
      const code = gcode(i);
      const values = ordinal ? {records:[this.registry.records.get(id)],ordinal} :
        {flags,gate:gates[gate],loci,q1,gcf,min,pooled,forced,starts,outside,...(this.layer ? (p<0 ? {} : this.registry.metadata(this.layer,i+1)) :
          {case:this.lib.cases.get(code),review:this.lib.reviews.get(code)})};
      idx.push(this.insert(parent,id,{code,...values}));
    });
  }

  makeJoint(input) {
    const idx = [];
    for (const [p,id,code,views,stable,tested,anchor] of input) {
      const parent = idx[p];
      if (p>=0 && code !== undefined && ((this.key === "stable" && !stable) || (this.key === "tested" && !tested))) {
        idx.push(parent);
        continue;
      }
      idx.push(this.insert(parent,id, {code,views,stable,tested,anchor,records:this.lib.units.get(id) || []}));
    }
  }

  makeG11(input) {
    const idx = [];
    for (const [p,id,code,review,original,q1,loci,min,conflicts] of input.nodes) {
      const parent = idx[p];
      if (review !== undefined && !(this.key === "g11loci" ? review : original)) {
        idx.push(parent);
        continue;
      }
      const rec = this.lib.records.get(id);
      idx.push(this.insert(parent,id, {code,q1,loci,min,conflicts,records:rec ? [rec] : []}));
    }
  }

  makeStudy() {
    for (const node of this.lib.papers.nodes.filter(n=>n.tree === this.key)) {
      const taxon = this.lib.taxa.get(node.taxon);
      this.insert(this.byId.get(node.parent),node.id,{data:node, taxon,
        name:taxon?.latin, times:node.times, special:node.extra, disputed:node.disputed});
    }
  }

  makePublished(input) {
    const key = this.key;
    for (const [p,id,sample,a,b] of (input?.rows || this.lib.papers[key])) {
      const rec = this.lib.sampleMap.get(sample);
      const fields = {sample,records:rec ? [rec] : [], metrics:[]};
      if (key === "figure") fields.name = this.lib.papers.figureSamples[sample];
      if (key === "li23") {
        fields.name = this.lib.papers.liSamples[sample]?.[0];
        fields.metrics = [["BS (%)",a],["PP",b]];
      }
      if (key === "dates") fields.times = [{model:"treePL · 154 Ma",estimate:a},{model:"treePL · 247 Ma",estimate:b}];
      else if (input) fields.metrics = input.fields.map((k,j)=>[k,[a,b][j]]);
      this.insert(this.nodes[p],id,fields);
    }
  }

  index() {
    const {lib} = this;
    const visit = n => {
      n.first = this.leaves.length;
      n.leaf = n.children.length === 0;
      n.events = lib.exactEvents.get(n.id) || [];
      n.eventCount = n.events.length;
      n.conflict = this.layer ? n.dispute : this.latest ? n.review : n.case;
      n.caseCount = n.conflict ? 1 : 0;
      if (n.leaf) {
        this.leaves.push(n);
        n.name ||= unique(n.records.map(r=>r.name)).join(" / ") || tx(n.data?.label) || n.id;
        n.families = unique(n.records.map(r=>r.family));
        n.orders = unique(n.records.map(r=>r.order));
        if (n.taxon?.family) n.families = [lib.taxa.get(n.taxon.family)?.latin];
        if (n.taxon?.rank === "family") n.families = [n.taxon.latin];
        if (n.taxon?.rank === "order") n.orders = [n.taxon.latin];
        for (const rec of n.records) {
          this.byRecord.set(rec.id,n);
          this.byRecord.set(rec.sample,n);
          for (const k of [rec.family,rec.order]) if (k) addTo(this.byRank,k,n);
        }
        if (!n.orders.length || n.records.some(r=>!r.order)) n.orders = null;
        if (!n.families.length || n.records.some(r=>!r.family)) n.families = null;
      } else {
        for (const c of n.children) {
          visit(c);
          n.eventCount += c.eventCount;
          n.caseCount += c.caseCount;
        }
        n.families = mergeLabels(n.children,"families");
        n.orders = mergeLabels(n.children,"orders");
      }
      n.last = this.leaves.length - 1;
      n.size = n.last - n.first + 1;
    };
    visit(this.root);
    // A family or order is only a label. It never creates a branch.
    for (const [label, tips] of this.byRank) {
      const members = unique(tips);
      this.byRank.set(label,members);
      if (members.length < 2) continue;
      const node = mrca([members[0],members.at(-1)]);
      if (members.length === node.size) (node.exact ??= []).push(label);
    }
  }

  get(id) {
    if (!id) return;
    return this.byId.get(id) || this.byRecord.get(id) || this.bySource.get(id);
  }

  sameOrAncestor(id) {
    if (this.get(id)) return this.get(id);
    if (!this.anchor) return;
    let i = this.lib.base.get(this.lib.orig.get(id) || id);
    while (i >= 0) {
      const [p,label] = this.lib.anchor.nodes[i];
      if (this.byId.has(label)) return this.byId.get(label);
      i = p;
    }
  }

  tipLabel(n) {
    if (n.taxon) return t(n.taxon.label.zh, n.taxon.label.en);
    return this.lib.vernacular(n.name).zh || this.lib.catalog.ranks[n.name]?.[0] || "";
  }

  rankName(k) {
    return t(this.lib.catalog.ranks[k]?.[0] || k,k);
  }

  label(n, full=false) {
    if (n.leaf) return (lang === "zh" && this.tipLabel(n)) || n.name;
    if (n.data?.label && !n.parent) return tx(n.data.label);
    if (!n.parent) return this.key === "figure" ? "OneKP" :
      (this.key === "chen" || this.key === "pa14" ? t("泽泻目","Alismatales") :
        this.key === "li23" ? t("质体树","Plastids") : t("被子植物","Angiosperms"));
    if (n.data?.label && !["Sampled ancestor","Sampled MRCA"].includes(n.data.label.en)) return tx(n.data.label);
    if (n.exact?.length) return this.rankName(n.exact[0]);
    if (n.families?.length === 2 && full) return n.families.map(x => this.rankName(x)).join(t("与"," + "));
    const a = this.leaves[n.first].name, b = this.leaves[n.last].name;
    if (n.families?.length === 1) {
      const g = a.split(" ")[0], end = b.split(" ")[0];
      return g === end ? g + t(" 取样组"," group") : g + " … " + end;
    }
    if (n.orders?.length === 1 && !full) return this.rankName(n.orders[0]) + t(" 部分"," subset");
    return full ? a + " … " + b : a.split(" ")[0] + " … " + b.split(" ")[0];
  }
}

export function mrca(nodes) {
  if (!nodes.length) return null;
  let n = nodes[0];
  for (const v of nodes) {
    while (n && !contains(n,v)) n = n.parent;
  }
  return n;
}
export function contains(n,v) {
  return !!(n && v && n.first<=v.first && n.last>=v.last);
}
export function ancestors(n) {
  const v = [];
  while (n) {v.push(n); n = n.parent;}
  return v.reverse();
}
export function contextNode(node, target=14) {
  let n = node;
  if (n.size >= target) return n;
  while (n.parent && n.size < 7 && (n.leaf || n.parent.size <= 2*target)) n = n.parent;
  while (n.parent && n.parent.size <= target) n = n.parent;
  return n;
}
export function scopeText(tree) {
  const n = count(tree.leaves.length), k = count(tree.nodes.length - tree.leaves.length - 1);
  if (tree.study) return tx(tree.study.description);
  if (tree.key === "figure") return t("1,178 份取样 · 含被子植物以外的对照","1,178 samples · Includes outgroups");
  return t(n + (tree.joint ? " 个取样单位" : " 份取样") + " · " + k + " 个非根内部分支",
    n + (tree.joint ? " units" : " samples") + " · " + k + " non-root clades");
}
