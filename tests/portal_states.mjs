import {strict as assert} from "node:assert";
import {readFile} from "node:fs/promises";
import {file,setLang} from "../site/js/lib.js";
import {Library} from "../site/js/models.js";
import {clear,content} from "../site/js/journal-marine.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const d=await file("marine-states"), lib=await new Library().load();
assert.deepEqual(clear("policy"),["terminal"]);
assert.equal(d.records.length,3);
assert.equal(d.spectrum.length,310);
let renders=0;
async function render(p) {
  const html=await content(lib,p);
  assert.doesNotMatch(html,/undefined|NaN|Infinity|>null</);
  if (p.study!=="86") assert.match(html,/i10-n09963/);
  renders++;
  return html;
}
for (const lang of ["zh","en"]) {
  setLang(lang);
  for (const r of d.records) {
    const html=await render({study:"80",record:r.record});
    assert.ok(html.includes('value="'+r.record+'" selected'));
    for (const k of ["sample","row","unit","donor"]) assert.ok(html.includes(r[k]));
    assert.match(html,/GBIF 4527476640/);
    assert.match(html,/GBIF 2428981450/);
    for (const v of d.registers) assert.ok(html.includes(v.source));
  }
  for (const {policy,terminal,...r} of d.comparisons) for (const profile of ["d4","d5"]) {
    const html=await render({study:"83",policy,terminal,profile});
    for (const key of [policy,profile,...(policy==="native"?[]:[terminal])]) assert.ok(html.includes('value="'+key+'" aria-pressed="true"'));
    const entries=d.spectrum.filter(v=>v.terminal===terminal&&v.policy===policy);
    const active=entries.filter(v=>v.profile===profile);
    assert.equal(active.length,+r[profile]);
    const counts=[...html.matchAll(/class="j-number">(\d+)</g)].map(m=>m[1]);
    assert.equal(BigInt(counts.shift()),active.reduce((s,v)=>s+BigInt(v.count),0n));
    if (policy!=="native") {
      const f=d.preferences.find(v=>v.profile===profile&&v.policy===policy);
      assert.deepEqual(counts.splice(0,3),[f.only0,f.only1,f.either]);
    }
    assert.deepEqual(counts,active.map(v=>v.count));
    for (const v of active) {
      const added=entries.some(x=>x.profile==="d4"&&x.optima===v.optima)?"":" *";
      assert.ok(html.includes(">"+v.optima.replaceAll("|"," / ")+added+"</td>"));
    }
  }
  assert.deepEqual(clear("policy",{study:"86"}),["unit"]);
  for (const policy of ["no_same_name","direct"]) {
    const trials=d.changes.filter(x=>x.policy===policy);
    const units=new Set(trials.map(x=>x.unit));
    assert.equal(units.size,policy==="direct"?45:26);
    for (const unit of units) {
      const html=await render({study:"86",policy,unit});
      assert.ok(html.includes('value="'+unit+'" selected'));
      const actual=[...html.matchAll(/class="j-number">(\d+)</g)].map(m=>m[1]);
      const expected=trials.filter(x=>x.unit===unit).flatMap(x=>[x.target_d4,x.target_d5]);
      assert.deepEqual(actual,expected);
    }
  }
  assert.equal(d.donors.length,110);
  for (const study of ["89","92"]) {
    await render({study});
    for (const r of d.links) {
      const html=await render({study,record:r.record});
      assert.ok(html.includes('value="'+r.record+'" selected'));
      for (const k of ["sample","source","alias","unit"]) assert.ok(html.includes(r[k]));
    }
    for (const r of d.donors) {
      const scenario=[r.policy,r.terminal,r.restore].join(".");
      const html=await render({study,scenario,domain:r.domain});
      assert.ok(html.includes('value="'+r.domain+'" selected'));
      assert.ok(html.includes('value="'+scenario+'" selected'));
      assert.deepEqual([...html.matchAll(/class="j-number">(\d+)</g)].map(x=>x[1]),[r.target,r.total]);
    }
  }
  await render({study:"86"});
  await render({study:"80"});
  await render({study:"83"});
  assert.match(await content(lib,{study:"77",node:"i10-n09963"}),/d4 → d5/);
  await assert.rejects(content(lib,{study:"83",policy:"native",terminal:"0"}));
  await assert.rejects(content(lib,{study:"80",record:"not-registered"}));
}
console.log("Marine states renders checked:",renders);
