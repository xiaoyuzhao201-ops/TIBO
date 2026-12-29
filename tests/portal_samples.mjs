import {strict as assert} from "node:assert";
import {readFile} from "node:fs/promises";
import {file,setLang} from "../site/js/lib.js";
import {Library} from "../site/js/models.js";
import {content,clear} from "../site/js/journal-samples.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const d=await file("samples"),lib=await new Library().load();
let renders=0;
const nums=html=>[...html.matchAll(/class="j-number">(\d+)</g)].map(m=>m[1]);
const pct=v=>(Number(v)*100).toFixed(3)+"%";
const modes=["base","change_L","change_e","both"];
async function show(study,p={}) {
  const html=await content(lib,{study:String(study),...p});
  assert.doesNotMatch(html,/undefined|NaN|Infinity|>null</);
  assert.ok(html.includes(">G"+study+"</span>"));
  assert.ok(html.includes("study/g"+study+"/results/"));
  renders++;
  return html;
}
for(const key of ["mode","policy","case","root"])assert.deepEqual(clear(key),["window"]);
assert.deepEqual(clear("locus"),[]);
for(const lang of ["zh","en"]){
  setLang(lang);
  const en=lang==="en";
  for(const study of [95,98,101,104,107,110]){
    const html=await show(study);
    assert.ok(html.includes(en?"Study reports":"研究记录"));
  }
  for(const {k3,source} of d[95].references){
    const html=await show(95,{k3});
    assert.ok(html.includes('value="'+k3+'" selected'));
    assert.ok(html.includes(source));
    const sample=d[95].materials.find(x=>x.k3===k3);
    if(sample)assert.ok(html.includes(sample.sample));
  }
  for(const row of d[95].details){
    const {batch,mode,scope}=row;
    const html=await show(95,{batch,mode,scope,locus:"6544"});
    for(const value of [batch,mode,scope])assert.ok(html.includes('value="'+value+'" aria-pressed="true"'));
    assert.ok(html.includes(pct(row.mean_C))&&html.includes(pct(row.min_C)));
  }
  for(const row of d[95].ledger.filter(r=>r.mode==="base"&&r.batch==="full")){
    const html=await show(95,{locus:row.locus});
    assert.ok(html.includes('value="'+row.locus+'" selected'));
    if(!Number(row.nL)||!Number(row.ne)||!Number(row.nR)||!Number(row.nC))assert.ok(html.includes(en?"No vote":"无票"));
  }
  for(const row of d[98].paths) {
    const html=await show(98,{locus:row.locus});
    assert.ok(html.includes(row.changed+" / "+row.pairs));
    const items=d[98].quartets.filter(x=>x.locus===row.locus);
    assert.equal(items.length,+row.pairs);
    for(const q of items)for(const k of modes)assert.ok(html.includes(q[k]+" · "+q[k+"_edges"]+" · "+(q[k+"_max"]||"—")));
  }
  for(const c of d[98].thresholds){
    const html=await show(98,{mode:c.mode,window:c.hi_closed});
    assert.ok(html.includes('value="'+c.hi_closed+'" selected'));
    for(const k of ["all","even","odd"])assert.ok(html.includes(">"+c["min_"+k]+"</td>"));
  }
  for(const row of d[101].ledger){
    const html=await show(101,{locus:row.locus});
    if(row.has_file==="0")assert.ok(html.includes(en?"File unavailable":"原件缺档"));
    for(const x of d[101].calls.filter(v=>v.locus===row.locus)){
      const blank=en?"No vote":"无票";
      assert.ok(html.includes(">"+x.R+"</th><td>"+x.e+"</td><td>"+(x.old||blank)+"</td><td>"+(x.new||blank)+"</td>"));
    }
  }
  for(const v of d[101].grades){
    const html=await show(101,{scope:v.kind});
    assert.ok(html.includes(pct(v.mean_C))&&html.includes(pct(v.min_C)));
  }
  for(const r of d[104].samples){
    const html=await show(104,{record:r.record});
    assert.ok(html.includes('value="'+r.record+'" selected'));
    assert.ok(html.includes(">"+r.alias+"</td>"));
    if(r.sample)assert.ok(html.includes(r.sample)&&html.includes(r.run));
    else assert.ok(html.includes(">"+r.alias+"</td><td>—</td><td>—</td>"));
  }
  for(const {policy,case:which,root,windows} of d[107].summary) {
    const cells=d[107].windows.filter(r=>r.policy===policy&&r.case===which&&r.root===root);
    assert.equal(cells.length,Number(windows));
    for(const [i,r] of cells.entries()){
      const html=await show(107,{policy,case:which,root,window:String(i)});
      assert.ok(html.includes('value="'+i+'" selected'));
      assert.deepEqual(nums(html),[r.trees,r.allows_0,r.only_0,r.allows_1,r.only_1,r.allows_2,r.only_2]);
    }
  }
  for(const which of ["base","outside","both"]){
    const rows=d[110].results.filter(x=>x.case===which),r=rows.find(x=>x.fail==="111");
    const joint=d[110].joint.filter(x=>x.case===which);
    const html=await show(110,{case:which});
    assert.deepEqual(nums(html),[r.total,r.isolated,r.count,...rows.map(x=>x.count),...joint.map(x=>x.count)]);
    for(const item of joint)assert.ok(html.includes(">"+item.fail+"</th><td>"+item.native+"</td><td>"+item.no_same_name+"</td><td>"+item.direct+"</td>"));
    assert.equal(joint.reduce((v,x)=>v+BigInt(x.count),0n),BigInt(r.total));
  }
  for(const [study,keys] of [[95,["batch","mode","scope","locus","k3"]],[98,["window","locus","mode"]],[101,["scope","locus","k3"]],[104,["record"]],[107,["policy","case","root","window"]],[110,["case"]]]){
    for(const k of keys)await assert.rejects(show(study,{[k]:"<missing>"}),err=>err.record==="<missing>");
  }
}
console.log("Bilingual sample and tree views verified",renders);
