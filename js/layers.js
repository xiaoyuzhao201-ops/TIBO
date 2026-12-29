/** Public G27–G40 layers. Never change the old record -> expanded unit map. */
import {t,link,treeLink} from "./lib.js";

export const layerFamilies = {
  g37:["g37work","g37strict","g37wholework","g37wholestrict"],
  g40:["g40wholework","g40wholestrict"],
  g33:["g33work","g33strict","g33wholework","g33wholestrict"],
  g31n:["g31nwork","g31nstrict","g31nwholework","g31nwholestrict"],
  g27:["g27work","g27strict","g28wholework","g28wholestrict"]
};
export const layerKeys = Object.values(layerFamilies).flat();
export const layerAnchors = layerKeys.filter(k=>!k.includes("whole"));
export const layerWhole = layerKeys.filter(k=>k.includes("whole"));
export const layerFamily = k => ({
  g37:t("G37 · 早期版本复核","G37 · Earlier releases"),
  g40:t("G40 · 条件成员","G40 · Conditional membership"),
  g33:t("G33 · Kew 3.0 对照","G33 · Kew 3.0 comparison"),
  g31n:t("G31 N · 各自可测范围","G31 N · Own coverage"),
  g27:t("G27–28 · 更新登记","G27–28 · Updated registry")
}[k]);

export function layerSpec(key) {
  if (!layerKeys.includes(key)) return null;
  const study=Number(key.slice(1,3)), strict=key.endsWith("strict"), whole=key.includes("whole");
  const level=strict?"strict":"working";
  if (study===40) return {study,strict,whole,level,anchorKey:layerFamilies.g37[+strict],wholeKey:key,
    mask:1<<(6+strict),strongMask:128};
  const base=study===37?6:study===33?4:study===31?2:0;
  const group=study===37?"g37":study===33?"g33":study===31?"g31n":"g27";
  const anchorKey=layerFamilies[group][+strict], wholeKey=layerFamilies[group][2+strict];
  return {study,strict,whole,level,anchorKey,wholeKey,mask:1<<(base+strict),strongMask:2<<base};
}
export function layerName(key) {
  const spec=layerSpec(key);
  if (!spec) return "";
  const {study,whole,strict}=spec;
  if (study===40) return strict?t("G40 · 严格层 · 全部要求","G40 · Strict · All constraints"):
    t("G40 · 工作层 · 暂缓冲突","G40 · Working · Conflicts deferred");
  const prefix=study===31?"G31 N":"G"+study;
  const scope=whole?t("全登记","All units"):t("锚点","Anchors");
  return prefix+" · "+scope+" · "+(strict?t("严格层","Strict"):t("工作层","Working tree"));
}
const code = i=>"i10-n"+String(i).padStart(5,"0");

export class LayerIndex {
  constructor(lib,data) {
    if (data.format!==2 || data.masks.length!==2*lib.anchor.nodes.length)
      throw new Error("Incompatible G27–G37 layers");
    this.data=data;
    this.flags=new Uint8Array(data.masks.length/2);
    for (let i=0;i<this.flags.length;i++) this.flags[i]=parseInt(data.masks.slice(2*i,2*i+2),16);
    for (const k of layerAnchors) {
      const {mask}=layerSpec(k);
      lib.anchor.counts[k]=this.flags.reduce((n,v)=>n+!!(v&mask),0);
    }
    this.units=new Map(lib.units);
    this.records=new Map(lib.records);
    for (const [id,unit] of Object.entries(data.edits)) {
      const original=lib.records.get(id);
      if (lib.units.get(original.unit).length!==1 || lib.units.has(unit))
        throw new Error("Incompatible G27 unit");
      const rec={...original,unit};
      this.units.delete(original.unit);
      this.records.set(id,rec);
      if (!this.units.has(unit)) this.units.set(unit,[]);
      this.units.get(unit).push(rec);
    }
    this.sorted=[...this.units.keys()].sort();
    if (this.sorted.length!==22005) throw new Error("Missing G27 units");
    this.claims=data.whole.map(w=>{
      const result=new Map(w.none.map(i=>[i,"none"]));
      for (const [i] of w.forks) result.set(i,"one");
      return result;
    });
  }

  metadata(spec,i) {
    const flags=this.flags[i-1], codes=this.data.disputes[i]||0;
    const status=this.claims[+spec.strict].get(i) || "many";
    const dispute=spec.study>=33 ? codes : codes&1;
    return {flags,dispute,status};
  }

  makeConditional(tree, input) {
    const {lib,layer}=tree;
    for (const [p,k,i,strict] of input[layer.level]) {
      const parent=tree.nodes[p];
      if (typeof k==="number") {
        const unit=this.sorted[k];
        tree.insert(parent,unit,{records:this.units.get(unit)});
      } else if (!i) tree.insert(null,k,{});
      else {
        const source=code(i), target=lib.orig.get(source);
        const group=tree.insert(parent,k,{...this.metadata(layer,i),code:source,target,strict:!!strict});
        tree.bySource.set(target,group);
      }
    }
    if (tree.nodes.length!==22006+(layer.strict?1468:6415)) throw new Error("Incomplete G40");
  }

  makeWhole(tree) {
    const {lib,layer}=tree;
    const {root,forks,owners}=this.data.whole[+layer.strict];
    const children=new Map([[0,[]]]);
    for (const [i,parent] of forks) {
      children.get(parent).push(i);
      children.set(i,[]);
    }
    owners.forEach((parent,i)=>children.get(parent).push(this.sorted[i]));
    // Keep original child order even when a G28 parent is contracted.
    const visit=(parent,token)=>{
      if (typeof token==="string") {
        tree.insert(parent,token,{records:this.units.get(token)});
        return;
      }
      if (!token) parent=tree.insert(null,root,{});
      else {
        const meta=this.metadata(layer,token);
        if (meta.flags & layer.mask) {
          const [id,shown]=this.data.groups[token];
          const source=code(token), target=lib.orig.get(source);
          const strict=!!(meta.flags & layer.strongMask) && this.claims[1].get(token)==="one";
          parent=tree.insert(parent,id,{code:source,target,shown,strict,...meta});
          tree.bySource.set(target,parent);
        }
      }
      for (const item of children.get(token)) visit(parent,item);
    };
    visit(null,0);
    if (tree.nodes.length!==this.units.size+1+this.data.counts[layer.study+"/"+layer.level])
      throw new Error("Incorrect whole-tree size");
  }
}

export function disputeText(bits) {
  if (bits===3) return t("旧异议及 Kew 3.0 交叉","Earlier dispute and Kew 3.0 crossing");
  if (bits===2) return t("与 Kew 3.0 交叉","Kew 3.0 crossing");
  return t("锚点有发表树分歧","Published conflict on anchors");
}
export const researchLink=(tree,node)=>link("research",{node,study:tree.layer.study,layer:tree.layer.study===40?tree.layer.level:null});
export function memberLink(tree,n) {
  if (!tree.layer || !n.parent || n.leaf) return null;
  const {whole,anchorKey,wholeKey}=tree.layer;
  if (whole) return treeLink(anchorKey,n.target);
  return n.status==="one" ? treeLink(wholeKey,n.code) : null;
}
