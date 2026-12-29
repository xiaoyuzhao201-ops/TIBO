/* Check all G72 masks, repeated G75 identities and public paired-locus tables. */
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {Library} from "../site/js/models.js";
import {file,setLang} from "../site/js/lib.js";
import {content,inspectClade} from "../site/js/journal-clades.js";
globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const lib=await new Library().load();
const [d,m]=await Promise.all([file("clades"),file("matched")]);
let weight=0,checks=0,proof=0,renders=0;
const variants=Object.entries(d.clades);
assert.equal(variants.length,14871);
for(const [id,r] of variants){
  assert.match(id,/^i10-n\d{5}$/);
  assert.equal(r.tips.length,r.panels.length);
  assert(r.tips.length>=2&&r.tips.length<=8);
  assert(r.tips.every(t=>lib.records.has(t)));
}
for(const layer of ["working","strict"]){
  const summary=d.summary[layer].all;
  const classes=new Map();
  let hard=0;
  for(const [id,r] of variants){
    const j=r[layer],c=d.cohorts[layer][j];
    if(!classes.has(j))classes.set(j,[]);
    classes.get(j).push(id);
    hard+=Number(c.hard_feasible);
  }
  assert.equal(hard,+summary.feasible);
  let retained=0;
  for(const [n,g] of Object.entries(d.groups[layer])){
    let lost=0,changed=0;
    for(const [j,ids] of classes){
      const r=inspectClade(d,layer,n,ids[0]),v=r.endpoint;
      assert.equal(r.j,j);
      assert.equal(ids.length,+r.cohort.clades);
      assert.equal(v.unique==="1",v.ways==="1");
      const status=v.unique!=="1"?"lost":v.low===g.original?"same":"changed";
      assert.equal(r.status,status);
      if(status==="lost")lost+=ids.length;
      if(status==="changed")changed+=ids.length;
      if(status!=="same"&&+g.prior)for(const id of ids){
        const q=inspectClade(d,layer,n,id);
        for(const k of ["low","high","min_units","max_units","ways"])assert.equal(q.proof[k],v[k]);
        assert.equal(q.cohort.hard_feasible,q.proof.hard);
        for(const vote of q.proof.votes){
          if(vote.case){
            const a=m.cases[vote.case];
            assert.equal(a.record,vote.record);
            assert.equal(a.node,vote.cause);
            assert.equal(a.unit,vote.unit);
            assert.equal(a.withdrawn,vote.withdrawn);
          }else{
            assert.equal(vote.coverage,"empty_role");
            assert.equal(vote.after,"missing");
            assert.equal(vote.after_n,"0");
          }
        }
        proof++;
      }
      checks++;weight+=ids.length;
    }
    assert.equal(+g.lost,lost);
    assert.equal(+g.changed,changed);
    assert.equal(+g.same,+(lost+changed===0));
    assert.equal(inspectClade(d,layer,n,"control").status,"same");
    retained+=+g.same*+g.prior;
  }
  assert.equal(retained,+summary.retained);
}
assert.equal(weight,14871*561);
assert.equal(proof,295);
const sum=v=>v.reduce((a,b)=>a+b,0);
for(const c of Object.values(m.cases)){
  assert.equal(c.markers.length,353);
  const at="ABC".indexOf(c.direction);
  for(const r of c.grades){
    const shares=c.markers.map(([id,...cells],i)=>{
      if(r.half!=="all"&&i%2!==+r.half)return null;
      const v=cells.slice(0,4),w=cells.slice(4);
      if(!sum(v)||(r.scope!=="original"&&!sum(w)))return null;
      const row=r.scope==="after"?w:v;
      return row[at]/sum(row);
    }).filter(v=>v!=null);
    assert.equal(shares.length,+r.n);
    assert(Math.abs((sum(shares)-Math.max(...shares))/(shares.length-1)-Number(r.floor_approx))<5.1e-10);
  }
}
for(const lang of ["zh","en"]){
  setLang(lang);
  const check=async(p,want)=>{
    const html=await content(lib,p);
    assert(!/\b(undefined|NaN|Infinity)\b|\[object Object\]/.test(html),JSON.stringify(p));
    for(const token of want)assert(html.includes(token),token);
    renders++;
  };
  for(const [layer,groups] of Object.entries(d.groups)){
    for(const [node,g] of Object.entries(groups)){
      const clade=g.first||"control";
      await check({study:"72",layer,node,clade},[node,"clade-find","clade-answer",g.original]);
    }
  }
  for(const [key,row] of Object.entries(m.cases)){
    for(const half of ["all","0","1"])await check({study:"75",case:key,half},[row.record,row.node,"g75-chart"]);
  }
}
for(const p of [{study:"72",layer:"?"},{study:"72",node:"constructor"},{study:"72",clade:"__proto__"},
    {study:"75",case:"foo"},{study:"75",locus:"abc"},{study:"75",half:"-1"}]){
  await assert.rejects(()=>content(lib,p),err=>err.record!=null);
}
console.log({checks,weight,proof,renders});
