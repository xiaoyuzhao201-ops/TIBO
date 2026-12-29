/** All displayed G27–40 edges, placements, flags, order and original-record identities. */
import {readFile} from "node:fs/promises";
import {gunzipSync} from "node:zlib";
import {strict as assert} from "node:assert";
import {createHash} from "node:crypto";
import {Library} from "../site/js/models.js";
import {layerKeys,researchLink,memberLink} from "../site/js/layers.js";
import {matchMembers} from "../site/js/compare.js";
import {Search} from "../site/js/search.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
async function table(path) {
  const raw=gunzipSync(await readFile(new URL("../study/"+path+".tsv.gz",import.meta.url)));
  const [header,...data]=raw.toString().trimEnd().split("\n"), keys=header.split("\t");
  return data.map(row=>{
    const fields=row.split("\t");
    return Object.fromEntries(keys.map((k,i)=>[k,fields[i]||""]));
  });
}
const identity=(kind,records)=>kind+createHash("sha256").update([...records].sort().join("\0")).digest("hex").slice(0,20);
const lib=await new Library().load();
const old=await lib.tree("g25strict"), oldJoint=await lib.tree("joint");
assert(!lib.layers);
const units=new Map((await table("g28/results/units")).map(r=>[r.unit,r.records.split(",").sort()]));
const prior=new Set((await table("g27/g25/results/disputed")).map(r=>r.node));
const newer=new Set((await table("g33/results/decisions")).filter(r=>r.status==="crossing").map(r=>r.node));
const claims=await table("g28/results/claims");
const candidates=new Map((await table("g27/g23/inputs/candidates")).map(r=>[r.node,r]));
const paths={
  g27:"g27/g25/results/",g28whole:"g28/results/",
  g31n:"g31/results/N_",g31nwhole:"g31/results/N_whole_",
  g33:"g33/results/",g33whole:"g33/results/whole_",
  g37:"g37/results/",g37whole:"g37/results/whole_"
};
const expected={g27:[288,31],g28whole:[114,8],g31n:[270,24],g31nwhole:[104,5],g33:[415,38],g33whole:[177,10],g37:[414,38],g37whole:[177,10]};
let checked=0;
for(const [stem,path] of Object.entries(paths)){
  const strict=new Set((await table(path+"strict")).map(r=>r.id));
  for(const level of ["working","strict"]){
    const key=stem+(level==="working"?"work":"strict");
    assert(layerKeys.includes(key));
    const whole=stem.endsWith("whole"), tree=await lib.tree(key);
    const declared=await table(path+level);
    const layer=new Map(claims.filter(r=>r.layer===level).map(r=>[r.node,r]));
    assert.equal(tree.nodes.length,declared.length);
    assert.equal(tree.leaves.length,whole?22005:20475);
    assert.equal(tree.root.caseCount,expected[stem][+(level==="strict")]);
    assert.equal(tree.joint,whole);
    assert.equal(tree.anchor,!whole);
    const records=new Map();
    for(let i=tree.nodes.length-1;i>=0;i--){
      const n=tree.nodes[i], r=declared[i];
      assert.equal(n.id,r.id);
      assert.equal(n.parent?.id||"",r.parent);
      assert.equal(n.code||"",r.source);
      assert.equal(n.leaf,!!r.sample);
      if(n.leaf){
        const ids=n.records.map(x=>x.id).sort();
        assert.deepEqual(ids,whole?units.get(n.id):[n.id]);
        if(whole) assert.equal(identity("tbu",ids),n.id);
        for(const rec of n.records){
          assert(tree.get(rec.id)===n && tree.get(rec.sample)===n);
          if(whole) assert.equal(rec.unit,n.id);
        }
        records.set(n,ids);
      }else{
        const ids=n.children.flatMap(c=>records.get(c));
        assert.equal(identity(whole?"tbg":"tbc",ids),n.id);
        records.set(n,ids);
        for(const c of n.children) records.delete(c);
        if(!i) continue;
        const q=layer.get(n.code);
        assert.equal(n.status,q.status);
        assert.equal(n.dispute,Number(prior.has(n.code))+(/^g3[37]/.test(stem) && newer.has(n.code)?2:0));
        assert.equal(n.conflict,n.dispute);
        assert.equal(whole?n.strict:!!(n.flags&tree.strongMask),strict.has(n.id));
        assert(tree.get(n.code)===n && !n.case && !n.review);
        assert.equal(!!memberLink(tree,n),q.status==="one");
        if(whole){
          assert.equal(n.id,q.low);
          assert.equal(n.target,r.target);
          assert.equal(n.shown,+r.shown);
          assert(tree.get(n.target)===n);
          assert.equal(identity("tbc",ids.filter(id=>lib.records.get(id).study==="kew4")),n.target);
        }else{
          const c=candidates.get(n.code);
          assert.deepEqual([...n.outside].map(a=>lib.anchor.votes[+a]),lib.anchor.tests.map(k=>c[k]));
        }
      }
      checked++;
    }
    console.log(key,declared.length,tree.root.caseCount);
  }
}
const rows40=await table("g40/results/trees");
const strict40=new Set(rows40.filter(v=>v.policy==="split"&&v.layer==="strict").map(r=>r.id));
for (const [level,policy,view] of [["working","split_deferred","g40wholework"],["strict","split","g40wholestrict"]]){
  const byId=new Map(rows40.filter(v=>v.policy===policy&&v.layer===level).map(v=>[v.id,v]));
  const tree=await lib.tree(view);
  const present=new Map(claims.filter(r=>r.layer===level).map(r=>[r.node,r]));
  assert.equal(byId.size,tree.nodes.length);
  assert.equal(tree.leaves.length,22005);
  const members=new Map();
  for(const n of tree.nodes.slice().reverse()){
    const r=byId.get(n.id);
    assert(r);
    byId.delete(n.id);
    assert.equal(n.parent?.id||"",r.parent);
    assert.equal(n.leaf,!!r.sample);
    if(n.leaf){
      const ids=n.records.map(v=>v.id).sort();
      assert.deepEqual(ids,units.get(n.id));
      assert.equal(identity("tbu",ids),n.id);
      assert.equal(r.sample,n.id);
      for(const id of ids)assert.equal(tree.get(id),n);
      members.set(n,ids);
    }else{
      const ids=n.children.flatMap(v=>members.get(v));
      for(const v of n.children)members.delete(v);
      members.set(n,ids);
      assert.equal(identity("tbg",ids),n.id);
      if(!n.parent)continue;
      assert.equal(n.target,r.target);
      assert.equal(n.code,r.source);
      assert.equal(tree.get(n.code),n);
      assert.equal(tree.get(n.target),n);
      assert.equal(n.status,present.get(n.code).status);
      assert.equal(n.strict,strict40.has(n.id));
      assert.equal(n.dispute,Number(prior.has(n.code))+2*Number(newer.has(n.code)));
      assert.equal(identity("tbc",ids.filter(id=>lib.records.get(id).study==="kew4")),n.target);
      assert(memberLink(tree,n));
    }
    checked++;
  }
  assert.equal(byId.size,0);
  assert.equal(members.get(tree.root).length,30770);
  console.log(view,tree.nodes.length,tree.root.caseCount);
}
assert.equal(layerKeys.length,18);
const current=await lib.tree("g33wholestrict"), anchors=await lib.tree("g33strict");
const sample="tbm019281", mate="tbm009489", merged="tbu34d4d46f76cace77e2b7";
assert(current.get(sample)===current.get(mate) && current.get(merged)===current.get(sample));
assert(!current.get(lib.records.get(sample).unit));
assert(!oldJoint.get(merged) && oldJoint.get(sample)!==oldJoint.get(mate));
assert(!matchMembers(oldJoint,oldJoint.get(sample),current,true).exactRecords);
assert(!matchMembers(current,current.get(sample),anchors,true).exactRecords);
assert.equal(old.get("i10-n40169"),undefined);
assert(anchors.get("i10-n40169"));
assert.equal(anchors.get("i10-n01423").dispute,2);
assert.equal(researchLink(anchors,"i10-n01423"),"#research?node=i10-n01423&study=33");
for(const [tree,key] of [[oldJoint,merged],[current,lib.records.get(sample).unit],[oldJoint,merged]]){
  const search=Object.assign(Object.create(Search.prototype),{lib,app:{tree}});
  assert.equal(search.find(key).list.length,0);
}
assert((await lib.tree("g28wholestrict")).get("i10-n28663"));
assert(!(await lib.tree("g28wholework")).get("i10-n28663"));
assert.equal((await lib.tree("g27strict")).get("i10-n40515").status,"none");
assert.equal((await lib.tree("g33strict")).get("i10-n40515").status,"none");
assert.equal(oldJoint.leaves.length,22006);
assert.equal(lib.units.size,22006);
assert.equal(lib.layers.units.size,22005);
console.log("Exact member sets and flags verified for",checked,"non-root rows.");
