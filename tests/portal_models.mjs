// Run from a fresh checkout with Node >= 22. No browser or local research archive needed.
import {readFile} from "node:fs/promises";
import {strict as assert} from "node:assert";
import {Library, families, mrca, firstTip, firstRoot, firstOrder} from "../site/js/models.js";
import {file} from "../site/js/lib.js";
globalThis.fetch = async url => new Response(await readFile(new URL("../site/" + url,import.meta.url)));
const lib = await new Library().load();
assert.equal(lib.records.size,30770);
assert.equal(lib.units.size,22006);
assert.equal(lib.events.size,285);
assert.equal(lib.cases.size,322);
assert.equal(lib.vernacular("Zostera marina").zh,"大叶藻");
const main = await lib.tree("working");
assert.equal(main.get(firstTip).name,"Zostera marina");
assert.equal(main.get(firstRoot).size,14);
assert.equal(main.get(firstOrder).size,301);
assert.equal(mrca(main.byRank.get("Alismatales")).id,firstOrder);
assert.equal(main.get("k4-s00056").records[0].accession,"GCA_001185155.1");
assert.equal(main.get("i10-n01605").size,2);
const tests = await file("evidence");
assert.equal(Object.values(tests).flat().length,2220);
for (const [key,c] of lib.cases) {
  assert.equal(tests[key].length,Number(c.comparisons));
  assert.equal(lib.caseLabels(key).length,lib.anchor.nodes[lib.base.get(c.id)] ?
    (await lib.tree("candidate")).get(c.id).size : 0);
  for (const row of tests[key]) {
    for (const ord of [...row.x,...row.y,...row.z]) assert(lib.ord.get(ord));
    for (const d of [row.left,row.right]) {
      if (d.usable) assert(Math.abs(d.xz+d.xy+d.yz+d.unresolved-1)<1e-10);
      else assert.equal(d.xz,null);
    }
  }
}
const views = Object.values(families).flat();
for (const view of views) {
  const tree = await lib.tree(view);
  const size = tree.leaves.length;
  const groups = tree.nodes.length-size-1;
  console.log(view, size, groups, tree.root.eventCount);
  assert.equal(tree.byId.size,tree.nodes.length);
  assert.equal(tree.root.size,size);
  if (tree.anchor && view !== "candidate") assert.equal(groups,lib.anchor.counts[view]);
  if (tree.g11) assert.equal(groups,view === "g11original"?10680:10813);
  for (const n of tree.nodes) {
    assert(n.size>0 && tree.get(n.id)===n);
    assert(n.leaf || n.size === n.children.reduce((v,k)=>v+k.size,0));
    if (n.leaf) assert(n.name);
    if (tree.dated) {
      assert(n.times?.length);
      n.times.forEach(({estimate},i)=> {
        assert(Number.isFinite(estimate));
        if (n.parent) assert(estimate<=n.parent.times[i].estimate+1e-6);
      });
    }
    for (const e of n.events) assert(lib.events.get(e));
  }
}
const names = await lib.loadNames();
assert.equal(Object.keys(names).length,19138);
assert.equal(Object.values(names).reduce((k,v)=>k+v.length-1,0),73307);
for (const [k,v] of Object.entries(names)) assert(k===v[0][0] && lib.accepted.has(k));
console.log("Verified", views.length,"views");
