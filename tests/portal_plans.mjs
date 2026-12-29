/** Frozen G88–106 projections, paired comparisons and bilingual routes. */
import {strict as assert} from "node:assert";
import {readFile} from "node:fs/promises";
import {gunzipSync} from "node:zlib";
import {createHash} from "node:crypto";
import {Library} from "../site/js/models.js";
import {file,h,setLang} from "../site/js/lib.js";
import {content,clear} from "../site/js/journal-plans.js";
import {ref} from "../site/js/journal.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const lib=await new Library().load(),d=await file("plans");
const fmt=v=>BigInt(v).toLocaleString("en-US");
const tables={};
for(const [path,hash] of Object.entries(d.sources)){
  const raw=await readFile(new URL("../"+path,import.meta.url)),bytes=path.endsWith(".gz")?gunzipSync(raw):raw;
  assert.equal(createHash("sha256").update(bytes).digest("hex"),hash,path);
  const [header,...body]=bytes.toString().trimEnd().split("\n"),keys=header.split("\t");
  tables[path.split("/")[1].slice(1)+"/"+path.split("/").at(-1).split(".")[0]]=body.map(line=>{
    const values=line.split("\t");
    return Object.fromEntries(keys.map((k,i)=>[k,values[i]||null]));
  });
}
const weights=new Map();
for(const r of tables["94/patterns"]){
  const key=r.block+"/"+r.option;
  weights.set(key,1+(weights.get(key)||0));
}
for(const [group,keys] of Object.entries({88:"summary options witnesses:sources",91:"joint:summary nodes pairs patterns",94:"expanded:summary blocks histogram boundary",
  97:"full:summary dominance",100:"pooled:summary plans effects neighbors:comparisons",103:"positions factors units guards other",106:"profiles changes conditions materials arms"})){
  for(const s of keys.split(" ")){
    const [name,key=name]=s.split(":");
    let source=tables[group+"/"+key];
    if(name==="witnesses")source=source.filter(r=>r.conflict==="1");
    if(name==="boundary")source=source.filter(r=>r.block!==r.other_block);
    if(name==="patterns")source=source.map(r=>({...r,positions:String(weights.get(r.block+"/"+r.option))}));
    if(name==="neighbors")source=source.map(({count_in,count_out,cost_in,cost_out,...r})=>{
      for(const [plan,n,c] of [[r.plan_in,count_in,cost_in],[r.plan_out,count_out,cost_out]]){
        const row=d.plans.find(v=>v.plan===plan);
        assert.equal(row.assignments,n);assert.equal(row.cost,c);
      }
      return r;
    });
    assert.deepEqual(d[name],source,name);
  }
}
assert.equal(Object.keys(tables).length,Object.keys(d).length);
assert.deepEqual(clear("pair"),["a","b"]);assert.deepEqual(clear("kind"),["plan"]);assert.deepEqual(clear("plan"),[]);
let pages=0;
async function show(study,params={}){
  pages++;
  const html=await content(lib,{study:String(study),...params});
  assert.ok(html.includes("<span>G"+study+"</span>"));
  assert.doesNotMatch(html,/undefined|NaN|Infinity|\[object Object\]|>null</);
  assert.ok(html.includes(h(ref(106))));
  return html;
}
for(const lang of ["zh","en"]){
  setLang(lang);
  const basic=await show(91);
  assert.ok(basic.includes("78,501")&&basic.includes(">26<"));
  assert.ok(basic.includes(lang==="zh"?"联合配置":"Joint configurations"));
  for(const r of d.options){
    const html=await show(88,{kind:r.kind,plan:r.plan});
    assert.ok(html.includes(fmt(r.unique)));
    if(r.kind==="demand")assert.ok(html.includes(h(ref(100,{plan:r.plan}))));
    else assert.ok(html.includes("1,222"));
  }
  for(const r of d.pairs){
    const pair=r.node+"/"+r.other;
    for(const [example,pass] of [[r.example,true],[r.impossible,false]]){
      const [a,b]=example.split(","),html=await show(91,{pair,a,b}),count=r.counts.split(",")[16*Number(a)+Number(b)];
      assert.equal(Number(count)>0,pass);
      assert.ok(html.includes(">"+fmt(count)+"<"));
      assert.ok(html.includes(lang==="en"?(pass?"Compatible":"Incompatible"):(pass?"可同时实现":"无法同时实现")));
    }
  }
  for(const target of new Set(d.boundary.map(v=>v.node))){
    const html=await show(94,{target});
    for(const v of d.boundary.filter(r=>r.node===target))assert.ok(html.includes(v.other_block));
  }
  for(const v of d.full){
    const html=await show(97,{mode:v.mode});
    assert.ok(html.includes(v.assignments)&&html.includes(v.independent));
    if(v.mode==="record")assert.ok(html.includes(v.prior_projection));
  }
  for(const v of d.plans){
    for(let j=0;j<7;j++){
      const index=String(j),html=await show(100,{plan:v.plan,index});
      const swapped=v.choices.slice(0,j)+(v.choices[j]==="I"?"O":"I")+v.choices.slice(j+1);
      const w=d.plans.find(z=>z.choices===swapped);
      assert.ok(html.includes(v.assignments)&&html.includes(h(ref(88,{kind:"demand",plan:v.plan}))));
      if(w)assert.ok(html.includes(w.assignments)&&html.includes(h(ref(100,{plan:w.plan,index}))));
      else assert.ok(swapped.endsWith("II")&&html.includes(lang==="zh"?"没有只改此位":"No other plan"));
    }
  }
  for(const block of new Set(d.factors.map(v=>v.block))){
    const html=await show(103,{block});
    for(const v of d.positions.filter(r=>r.block===block))assert.ok(html.includes(v.owner));
    for(const v of d.other)assert.ok(html.includes(v.assignments));
  }
  for(const panel of new Set(d.profiles.map(r=>r.panel)))for(const node of new Set(d.arms.map(v=>v.node))){
    const html=await show(106,{panel,node});
    for(const v of d.profiles.filter(r=>r.panel===panel&&r.node===node&&r.window!=="native")){
      assert.ok(html.includes(fmt(v.observations))&&html.includes(v.joint_CCC));
    }
    for(const v of d.materials)assert.ok(html.includes(v.biosample)&&html.includes(v.project));
  }
  for(const [study,key] of [[88,"kind"],[88,"plan"],[91,"pair"],[91,"a"],[91,"b"],[94,"target"],[97,"mode"],[100,"plan"],[100,"index"],[103,"block"],[106,"node"],[106,"panel"],[0,"study"]]){
    await assert.rejects(content(lib,{study:String(study),[key]:"<bad>"}),e=>e.record==="<bad>");
  }
}
console.log("plans:",pages,"bilingual queries and",Object.keys(tables).length,"source tables verified");
