// Node >=22. Run from TIBO root. Uses the site's real models and HTML renderers.
// The minimal DOM below captures emitted markup only. This is not a browser test.
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {pathToFileURL} from "node:url";
const moduleAt = name => import(pathToFileURL("site/js/"+name+".js"));
const {Library,families}=await moduleAt("models");
const {related,panel}=await moduleAt("facts");
const {render}=await moduleAt("events");
const {setLang,h}=await moduleAt("lib");
globalThis.fetch=async path=>{
  assert.match(path,/^data\/[a-z0-9]+\.(tsv|json\.gz)$/);
  return new Response(await readFile("site/"+path));
};
globalThis.innerWidth=1440;
let route="";
globalThis.history={replaceState(_a,_b,url){route=url}};
const controls=new Map();
for(const selector of ["#main","#event-type","#event-level","#event-search","#event-index",
    ".index-count","#event-body","#details","#current-node"]){
  controls.set(selector,{addEventListener(){},value:"",innerHTML:"",scrollTop:0,querySelector(){return null}});
}
globalThis.document={documentElement:{},querySelector(s){assert(controls.has(s),s);return controls.get(s)}};
const lib=await new Library().load(),p=lib.papers;
const expected=new Map(), placed=new Map(), samples=new Map(), taxa=new Map();
function add(map,key,value) {
  if(!map.has(key))map.set(key,[]);
  map.get(key).push(value);
}
for(const {tree,nodes,event} of p.placements) for(const key of nodes) {
  add(expected,tree+"/"+key,event);add(placed,event,tree+"/"+key);
}
for(const event of p.events) {
  for(const id of event.taxa)add(taxa,lib.taxa.get(id).latin,event.id);
  if(!event.lineage)continue;
  const anchor=lib.lineages.get(event.lineage).anchor;
  const tree=event.source==="kp19"?"figure":"li23";
  add(expected,tree+"/"+anchor,event.id);
  add(placed,event.id,tree+"/"+anchor);
  for(const tip of p.scope[anchor])add(samples,tip,event.id);
}
const active=new Set(), views=Object.values(families).flat(), sourceTrees=new Map();
assert.equal(new Set(views).size,50);
assert.equal(views.length,new Set(views).size);
let total=0, panels=0, duplicateLinks=[];
for(const key of views){
  const tree=await lib.tree(key);
  if(tree.study||["li23","figure"].includes(key))sourceTrees.set(key,tree);
  const counts=new Map();
  for(let i=tree.nodes.length-1;i>=0;i--){
    const node=tree.nodes[i], location=key+"/"+node.id;
    const direct=expected.get(location)??[];
    if(direct.length||node.events.length) {
      assert.deepEqual([...node.events].sort(),[...direct].sort(),location);
      active.add(location);
    }
    const count=node.children.reduce((n,c)=>n+counts.get(c),direct.length);
    assert.equal(node.eventCount,count,location);
    counts.set(node,count);
    total++;
    if(!node.leaf&&!node.eventCount&&!sourceTrees.has(key))continue;
    const block=related(lib,node);
    const scope=[node.sample,...node.records.map(r=>r.sample)].flatMap(k=>samples.get(k)??[]);
    assert.deepEqual(new Set(block.scope),new Set(scope.filter(id=>!direct.includes(id))),location);
    const viaName=[node.name,...node.records.map(r=>r.name)].flatMap(k=>taxa.get(k)??[]);
    const weaker=viaName.filter(id=>!direct.includes(id)&&!scope.includes(id)&&!block.inherited.includes(id));
    assert.deepEqual(new Set(block.name),new Set(weaker),"name alone cannot imply an event at "+location);
    if(!sourceTrees.has(key))continue;
    const inherited=[];
    for(let a=node.parent;a;a=a.parent)inherited.push(...expected.get(key+"/"+a.id)??[]);
    assert.deepEqual(new Set(block.inherited),new Set(inherited),location);
    panel({tree,lib,selected:node,tab:"events",comparing:[]});
    const html=controls.get("#details").innerHTML;
    const ids=[...html.matchAll(/class="event-line" href="#events\?id=([^"]+)"/g)].map(m=>m[1]);
    const badge=html.match(/data-id="events" aria-pressed="true">[^0-9]*(\d+)</);
    assert(badge,location);
    assert.equal(+badge[1],new Set(ids).size,"event badge vs distinct links "+location);
    if(ids.length!==new Set(ids).size)duplicateLinks.push([location,ids.filter((id,i)=>i!==ids.indexOf(id))]);
    for(const id of direct)assert(ids.includes(id),"missing direct event in panel "+location);
    if(p.conflicts?.[node.id])assert(html.includes(p.conflicts[node.id]),location);
    if(key==="ma10"&&ids.includes("e05"))assert(html.includes("s07"),location);
    panels++;
  }
}
assert.deepEqual(active,new Set(expected.keys()));
console.log("Actual models",views.length,"views",total,"node occurrences",active.size,
    "directly marked nodes",panels,"event panel fragments checked");
console.log("Repeated links in same panel",duplicateLinks.length,JSON.stringify(duplicateLinks.slice(0,5)));
assert.equal(duplicateLinks.length,0,"duplicate entries on the same panel");
let pageCount=0,placementCount=0,tipCount=0,relationCount=0,sourceCount=0;
for(const lang of ["zh","en"]){
  setLang(lang);
  for(const event of p.events){
    const id=event.id;
    render(lib,{id},new AbortController().signal);
    const body=controls.get("#event-body").innerHTML;
    assert.equal(new URLSearchParams(route.split("?")[1]).get("id"),id);
    assert(body.includes(h(event.claim[lang]))&&body.includes(h(event.gap[lang])),id);
    assert(!/\b(?:undefined|NaN|\[object Object\])\b/.test(body),id);
    const positions=[],descendants=[],relations=[];
    for(const m of body.matchAll(/<a\b[^>]*?href="(#[^"]+)"/g)){
      const [type,q]=m[1].replaceAll("&amp;","&").split("?");
      const a=new URLSearchParams(q);
      if(type==="#events"){
        relations.push(a.get("id"));relationCount++;continue;
      }
      if(type!=="#tree"||a.has("find")) continue;
      const key=a.get("view"), node=sourceTrees.get(key).get(a.get("id"));
      assert(node,id+" "+m[1]);
      if(a.get("tab")==="events"){
        assert(node.events.includes(id),id+" "+m[1]);
        positions.push(key+"/"+node.id);placementCount++;
      }else{
        assert(node.leaf && node.sample,id+" "+m[1]);
        descendants.push(node.sample);tipCount++;
      }
    }
    assert.deepEqual(positions.sort(),[...placed.get(id)??[]].sort(),id);
    const anchor=lib.lineages.get(event.lineage)?.anchor;
    assert.deepEqual(descendants.sort(),[...p.scope[anchor]??[]].sort(),id);
    const links=p.relations.filter(r=>[r.from,r.to].includes(id));
    assert.deepEqual(relations.sort(),links.map(r=>r.from===id?r.to:r.from).sort(),id);
    const deltas=p.changes.filter(r=>event.changes?.includes(r.id));
    const structures=p.structures.filter(r=>r.events?.includes(id));
    const evidence=new Set([...event.evidence,...[...links,...deltas,...structures,
      ...p.observations.filter(r=>event.observations?.includes(r.id)),
      ...p.placements.filter(r=>r.event===id),...event.times??[],
      ...event.lineage?[lib.lineages.get(event.lineage)]:[]].flatMap(r=>r.evidence)]);
    for(const eid of evidence){
      const item=lib.evidence.get(eid), src=lib.sources.get(item.source);
      assert(body.includes(h(item.where))&&body.includes(h(item.note[lang]))&&body.includes(h(src.license)),eid);
      if(src.url.startsWith("https://")){
        assert(body.includes('href="'+h(src.url)+'"'),eid);
        sourceCount++;
      }
    }
    for(const r of deltas){
      assert(body.includes("["+r.start+", "+r.end+")") && body.includes(h(r.external)) && body.includes(h(r.reference)),r.id);
    }
    pageCount++;
  }
}
console.log("Bilingual event detail fragments",pageCount,"placement links",placementCount,
   "descendant links",tipCount,"relation links",relationCount,"HTTPS evidence references",sourceCount);
