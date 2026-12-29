/* Numerical and route parity for the journal. Run with Node 22+ from the project root. */
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {Library} from "../site/js/models.js";
import {file,setLang,h,unique} from "../site/js/lib.js";
import {content as members,diagnose} from "../site/js/journal-members.js";
import {inspectRoles} from "../site/js/journal-roles.js";
import {content as screen, clear} from "../site/js/journal-screen.js";
import {content as ledger} from "../site/js/journal-ledger.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const lib=await new Library().load(), a=await file("membership"), b=await file("roles");
const guide=await file("ledger"), maps={masks:new Map()};
let renders=0,cohorts=0,diagonals=0;
async function render(fn,p,expected=[]) {
  let html;
  try {
    html=await fn(lib,p);
    const checked=fn===ledger?html.replaceAll("<small>undefined</small>","").replaceAll("is undefined.","is unset."):html;
    assert(!/(\bNaN\b|\bundefined\b|\[object Object\]|href="[^"]*javascript:)/.test(checked),"bad value");
    for(const word of expected) assert(html.includes(h(word)),"missing "+word);
  } catch(err) {console.error(p);throw err;}
  renders++;
  return html;
}
const list=["z24","onekp","chen"];
function refs(layer) {
  return list.map(name=>new Map(b.refs[layer][name].map(([kew,peer,x])=>[kew,x])));
}

for(const layer of ["strict","working"]) {
  const positions=refs(layer);
  const checks=new Map();
  const node0=Object.keys(a.groups[layer])[0];
  for(let j=0;j<=20475;j++) {
    const index=diagnose(a,layer,node0,"7",j,maps).cohort;
    const reg=a.anchors[j-1]?.[1]||null;
    const xyz=positions.map(m=>m.get(reg)??0);
    const key=[index,...xyz].join("/");
    checks.set(key,[j,...xyz]);
  }
  assert.deepEqual(Object.keys(a.groups[layer]),Object.keys(b.groups[layer]));
  for(const [node,row] of Object.entries(a.groups[layer])){
    const target=b.groups[layer][node];
    assert.equal(row.g54,target.same);
    assert.equal(row.original,target.original);
    for(const [mask,v] of Object.entries(row.conditions)) {
      let n=0,c=0,r=0,hard=0;
      for(const [index,s] of Object.entries(a.cohorts[layer][mask])){
        const j=s.anchors[0]||0;
        const decision=diagnose(a,layer,node,mask,j,maps);
        assert.equal(decision.cohort,+index);
        assert.equal(decision.row,s);
        if(decision.state==="lost")n+=Number(s.count);
        if(decision.state==="changed")c+=Number(s.count);
        if(decision.state!=="same"&&s.conflicts==="0")hard+=Number(s.count);
        if(index==="0")assert.equal(decision.state==="same",v.zero_same==="1");
        r+=Number(s.count);
        cohorts++;
      }
      assert.deepEqual([r,n,c,hard],[20475,Number(v.lost),Number(v.changed),Number(v.failed_hard_feasible)]);
    }
    for(const [j,z,o,c] of checks.values()){
      const r=diagnose(a,layer,node,"7",j,maps);
      const q=inspectRoles(b,layer,node,z,o,c);
      assert.equal(q.state,r.state);
      assert.equal(q.hard,+r.row.conflicts===0);
      diagonals++;
    }
  }
  for(const r of b.states.filter(x=>x.layer===layer)){
    const ids=list.map((k,i)=>(+r.step & (1<<i))?r[k]:null);
    const xyz=positions.map((m,i)=>m.get(ids[i]));
    const q=inspectRoles(b,layer,r.node,...xyz);
    assert.equal(q.hard,r.conflicts==="0");
    assert.equal(q.state,r.ways==="1"?"same":"lost");
    assert.equal(r.low===r.high,r.ways==="1");
  }
}
console.log("Weighted membership classes",cohorts,"aligned diagonal cells",diagonals);
const [q31,q33,q34,q36,grass,screenData,regions,early]=await Promise.all(["panel31","kew33","kew34","kew36","grass","screen","kew33-arms","g30"].map(x=>file(x)));
const columns=["base","a","b","common","fresh_a","fresh_b"];
async function queries(id,rows,tests) {
  const found=new Set();
  for(const [node,data] of Object.entries(rows)){
    const cases=data.cases||data;
    if(!cases.length)await render(screen,{study:id,node},[node]);
    for(const [j,entry] of cases.entries()){
      for(const test of unique(columns.map(k=>entry[k]))){
        if(found.has(test))continue;
        await render(screen,{study:id,node,test,opponent:String(j+1)},[node,test]);
        found.add(test);
      }
    }
  }
  assert.deepEqual([...found].sort(),Object.keys(tests).sort());
  console.log("Question coverage",id,found.size);
}
await queries("31",q31.contexts,q31.tests);
await queries("33",q33.nodes,q33.tests);
for(const lang of ["zh","en"]){
  setLang(lang);
  for(const layer of ["strict","working"]){
    for(const node of Object.keys(a.groups[layer])){
      await render(members,{study:"66",layer,node},[node,"tibo.study_explain"]);
      await render(members,{study:"69",layer,node},[node,"tibo.role_query"]);
    }
    for(const r of b.states.filter(r=>r.layer===layer&&r.step===r.mask)){
      const p=Object.fromEntries(list.map(k=>[k,r[k]||"control"]));
      await render(members,{study:"69",layer,node:r.node,...p},[r.z24,r.onekp||r.chen,r.ways]);
    }
  }
  for(const [slug,x] of Object.entries(guide.guide.examples)){
    const html=await render(ledger,{study:"tel",example:slug},
      [guide.guide.release,...Object.values(x.facts).flatMap(v=>[v.code,v[lang]])]);
    for(const s of x.basis)assert(html.includes(s.sha256)&&html.includes(s.file)&&html.includes(s.role));
  }
  for(const doc of guide.releases){
    const list=Object.entries(guide.bindings).filter(([,v])=>v.release===doc.release);
    for(const [role,item] of list){
      await render(ledger,{study:"tel",release:doc.release,role},[doc.sha256,item.file,"file."+role]);
    }
  }
  for(const node of Object.keys(q33.nodes))await render(screen,{study:"37",node},[node]);
  for(const zone of ["x","z","y","d"]){
    const [test]=Object.keys(regions.tests);
    const node=q33.tests[test].nodes[0];
    await render(screen,{study:"33",node,test,zone},[test]);
  }
  for(const [node,keys] of Object.entries(q34.nodes)){
    for(const test of keys){
      await render(screen,{study:"34",node,test},[test]);
      for(const mode of Object.keys(q36.modes))await render(screen,{study:"36",node,test,mode},[test]);
    }
  }
  for(const [test,entries] of Object.entries(grass.tests)){
    const node=q33.tests[test].nodes.find(id=>screenData.grass[id]);
    for(const removed of unique(entries.map(x=>x.removed).filter(k=>k!=="0")).slice(-1)){
      await render(screen,{study:"35",node,test,removed},[test,removed]);
    }
  }
  for(const item of screenData.hydro)await render(screen,{study:"38",test:item.test,item:item.scope+" / "+item.version},[item.test]);
  for(const item of early.cases)for(const weight of ["row","quartet"]){
    await render(screen,{study:"30",node:item.node,item:item.id,weight},[item.node]);
  }
}
for(const [fn,params] of [[members,{study:"66",node:"toString"}],[screen,{study:"33",node:"__proto__"}],
  [ledger,{study:"tel",plan:"plan.g11",role:"g77.results.cases"}],[members,{study:"69",onekp:"bad"}],
  [screen,{study:"37",node:"i10-n36051",test:"<invalid>"}]]){
  await assert.rejects(()=>fn(lib,params),e=>e.record!=null);
}
assert(clear("test",{}).includes("item"));
console.log("Passed",renders,"research renders, two languages and invalid input checks.");
