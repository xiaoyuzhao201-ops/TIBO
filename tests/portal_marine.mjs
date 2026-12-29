/** Offline rendering of each selectable marine condition in both languages. */
import {strict as assert} from "node:assert";
import {readFile} from "node:fs/promises";
import {file,setLang} from "../site/js/lib.js";
import {Library} from "../site/js/models.js";
import {clear,content} from "../site/js/journal-marine.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const data=await file("marine"), original=await file("g29");
const lib=await new Library().load(), joint=await file("joint-marine");
let hits=0;
async function render(study,p,expected=[]) {
  const html=await content(lib,{study,...p});
  assert.doesNotMatch(html,/undefined|NaN|>null</);
  for (const value of expected) assert.ok(html.includes(value),study+" "+JSON.stringify(p)+" missing "+value);
  hits++;
  return html;
}
async function ratio(study,p,r) {
  const window=r.lo+".."+r.hi;
  return render(study,{...p,root:r.root,window},
    ['value="'+window+'" selected',r.trees,r.only_2,r.allows_2]);
}
assert.deepEqual(clear("source"),["sample","window"]);
assert.deepEqual(clear("layer"),["withdraw"]);
assert.equal(data.rates.length,5328);
assert.equal(Object.keys(original.views).length,39);
assert.equal(Object.values(original.views).filter(v=>v.units===362).length,16);
for (const lang of ["zh","en"]) {
  setLang(lang);
  let diagnostics=0;
  for (const r of data.rates) {
    const html=await render("62",{panel:r.panel,layer:r.layer,root:r.root,cost:r.cost,
      trait:r.treatment,withdraw:r.representative||"none"},[r.trees,r.placements,r.pairs]);
    const expected=r.layer==="strict"&&r.representative==="tbuf8473715781a38cf67ec";
    assert.equal(html.includes("Typhonium"),expected);
    if (expected) diagnostics++;
  }
  assert.equal(diagnostics,72);
  for (const source of ["p21","li23","joint","free"]) {
    const r=data.choices[source];
    const html=await render("65",{source},[BigInt(r.local_pairs).toLocaleString("en-US")]);
    assert.equal(html.match(/<tr>/g).length,Number(r.classes)+1);
  }
  for (const r of data.windows) {
    const html=await ratio("71",{source:r.case},r);
    if (r.case==="free") assert.ok(html.includes("{3}"));
  }
  for (const [source,items] of Object.entries(data.removals)) {
    for (const [sample,item] of Object.entries(items)) {
      const windows=data.removal_windows.filter(r=>r.case===item.profile);
      assert.ok(windows.length);
      for (const r of windows) {
        const html=await ratio("74",{source,sample},r);
        assert.ok(html.includes("study=71&amp;source="+source+"&amp;root="+r.root));
        assert.equal(html.includes(lang==="zh"?"没有来源号完全一致":"No testable triplet"),item.status==="untestable");
        assert.equal(html.includes("Ruppia brevipedunculata in Li 2023") || html.includes("把 Li 2023 的 Ruppia"),item.status==="counterfactual");
      }
    }
  }
  for (const view of Object.keys(original.views)) for (const root of ["0","1","free"]) {
    for (const cost of ["1:1","1:2","2:1"]) await render("29",{view,root,cost});
  }
  const nodes=[...new Set(joint.cases.map(r=>r.node))];
  assert.equal(nodes.length,3);
  for (const node of nodes) for (const phase of ["baseline","additional"]) {
    const cases=joint.cases.filter(r=>r.node===node);
    assert.deepEqual(cases.map(r=>r.mask+r.omit),["70","71","60","61"]);
    const a=cases[phase==="baseline"?0:2].profile, b=cases[3].profile;
    for (const root of ["0","1","free"]) for (const measure of ["trees","pairs","placements"]) {
      const change=joint.changes.find(r=>r.before===a&&r.after===b&&r.root===root&&r.measure===measure);
      assert.equal(Boolean(change),a!==b);
      const expected=[a+" → "+b,"Zostera marina","ERR4180097"];
      if (change) expected.push(change.old,change.new,change.shared);
      if (a==="d2"&&b==="d3") expected.push({trees:"571/617",pairs:"103/115",placements:"2/3"}[measure]);
      const spectrum=joint.counts.filter(r=>r.profile===b&&r.measure===measure&&r.root===root);
      for (const other of ["d4","d5"]) {
        const html=await render("77",{node,phase,measure,root,other},expected);
        for (const r of spectrum) assert.ok(html.includes(">"+r.optima.replaceAll("|","  /  ")+"</td>"));
        assert.ok(html.includes('value="'+other+'" aria-pressed="true"'));
        for (const row of joint.local.filter(r=>r.other_blocks===other&&r.treatment==="native"&&r.measure==="trees")) {
          const owners=row.owners.split(",").map(k=>k.slice(-5)).join(" / ");
          assert.ok(html.includes(">"+owners+"</th><td>"+row.classes+"</td><td>18</td>"));
        }
      }
    }
  }
  for (const id of ["29","62","65","68","71","74","77"]) await render(id,{});
}
console.log("Marine study renders checked:",hits);
