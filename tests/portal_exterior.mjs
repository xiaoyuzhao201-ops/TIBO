/** Verify all displayed masks, links, region members and votes from the public files. */
import {readFile} from "node:fs/promises";
import {gunzipSync} from "node:zlib";
import {strict as assert} from "node:assert";
import {createHash} from "node:crypto";
import {Library,recentViews} from "../site/js/models.js";
import {file} from "../site/js/lib.js";
import {facets,scopes,members,unpack,selectTest} from "../site/js/review-core.js";

globalThis.fetch = async url => new Response(await readFile(new URL("../site/"+url,import.meta.url)));
const records=async(id,study="g25")=>{
  const content=await readFile(new URL("../study/"+study+"/"+id+".tsv.gz",import.meta.url));
  const [header,...data]=gunzipSync(content).toString().trimEnd().split("\n");
  const keys=header.split("\t");
  return data.map(s=>{
    const fields=s.split("\t");
    return Object.fromEntries(keys.map((k,i)=>[k,fields[i]??""]));
  });
};
const lib=await new Library().load(), db=await file("review"), regions=await file("regions");
assert.equal(lib.reviews.size,469);
for(const key of recentViews){
  const t=await lib.tree(key);
  const row=await records("results/"+(key.endsWith("work")?"working":"strict"),key.slice(0,3));
  assert.equal(row.length,t.nodes.length);
  for(const r of row){
    const n=t.byId.get(r.id);
    assert.equal(n.code,r.source);
    assert.equal(n.parent?.id||"",r.parent);
    assert.equal(n.records[0]?.id||"",r.sample);
  }
  const k=key.startsWith("g24")?"g24_":"";
  assert.equal(t.root.caseCount,[...lib.reviews.values()].filter(r=>r[k+(key.endsWith("work")?"working":"strict")]==="1").length);
  if(key==="g25strict") assert.equal(t.root.children.length,1199);
}
assert.deepEqual(Object.fromEntries(Object.entries(facets).map(([k,f])=>[k,[...lib.reviews.values()].filter(f).length])),
  {all:469,strict:31,kew:5,three:3,other:27,drop:23,turn:6,loss:6,old:8,original:31});
const cases=await records("inputs/contexts");
const verdicts=await records("results/contexts");
const tests=new Map((await records("inputs/comparisons")).map(v=>[v.test,v]));
const scores=new Map((await records("results/evidence")).map(v=>[[v.test,v.side].join("/"),v]));
const controls=new Map((await records("results/controls")).map(v=>[[v.context,v.side,v.view].join("/"),v]));
const key=v=>[v.node,v.branch,v.policy].join("/");
const source=new Map(cases.map((r,i)=>[key(r),[r,verdicts[i]]]));
assert.equal(source.size,3580);
function checkPanel(p,record){
  for(const k of db.columns){
    const expected=k==="vote"||k.startsWith("half")?record[k]:record[k]===""?null:Number(record[k]);
    assert.equal(p[k],expected,k);
  }
}
const checked=new Set(),checks=new Set(),seen=new Set();
for(const [id,list] of Object.entries(db.comparisons)) {
  const r=lib.reviews.get(id);
  assert.equal(r.contexts,String(list.length));
  assert.equal(String(lib.caseLabels(id).length),r.members);
  assert.equal(lib.orig.get(id),r.id);
  for(const c of list){
    assert.equal(c,selectTest(r,list,c));
    const rid=key({...c,node:id});
    const [x,v]=source.get(rid);
    source.delete(rid);
    for(const k of ["origin","peer","test","projected","ancestor_a","ancestor_b","shape"]) assert.equal(c[k],x[k]);
    for(const k of ["main","first","second","fresh","common_loci","context"]) assert.equal(c[k],v[k]);
    const arms=members(c,db,regions);
    const fixed=[arms.x,arms.z,arms.y].join("|")+"|";
    const sides=c.peer==="kew4"?["left"]:["left","right"];
    for(const k of scopes){
      assert.equal(c.results[k],v[k]);
      const [code,size]=db.tests[c[k]];
      const want=tests.get(code);
      assert.equal(code,x[k]);
      assert.equal(+want.d,size);
      assert.equal(size,arms[k].length);
      const digest=createHash("sha256").update(fixed+arms[k].join(",")).digest("hex");
      assert.equal(digest,want.signature);
      seen.add(code);
      for(const [i,s] of sides.entries()){
        const panel=code+"/"+s;
        checkPanel(unpack(c,db,k,i),scores.get(panel));
        checked.add(panel);
      }
    }
    for(const k of db.controls){
      assert.equal(c.results[k],v[k]);
      for(const [i,s] of sides.entries()){
        const control=c.context+"/"+s+"/"+k;
        checkPanel(unpack(c,db,k,i),controls.get(control));
        checks.add(control);
      }
    }
  }
}
assert.equal(source.size,0);
assert.equal(seen.size,9294);
assert.equal(checked.size,15846);
assert.equal(checks.size,45536);
console.log("Matched four trees, 469 candidates, 3580 source contexts, 9294 scope signatures, 15846 panels and 45536 controls.");
