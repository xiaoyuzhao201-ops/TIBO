import {readFile} from "node:fs/promises";
import {strict as assert} from "node:assert";
import {Library,families,firstRoot} from "../site/js/models.js";
import {positions} from "../site/js/radial.js";
globalThis.fetch = async url => new Response(await readFile(new URL("../site/"+url,import.meta.url)));
const lib=await new Library().load();
let views=0,total=0,leaves=0;
for(const key of Object.values(families).flat()){
  const tree=await lib.tree(key);
  if(tree.study||tree.dated||tree.network.length) continue;
  const full=positions(tree.root);
  assert.equal(full.size,tree.nodes.length);
  for(const n of tree.nodes){
    const p=full.get(n);
    assert(p && Number.isFinite(p.x) && Number.isFinite(p.y));
    if(n.parent) assert(full.get(n.parent).r<p.r);
    if(n.leaf) {
      assert.equal(tree.leaves[n.first],n);
      const expected=((n.first+.5)/tree.root.size)*2*Math.PI-Math.PI/2;
      assert(Math.abs(p.a-expected)<1e-8);
    } else {
      assert(full.get(n.children[0]).a<=p.a&&p.a<=full.get(n.children.at(-1)).a);
    }
  }
  if(key==="g25work"){
    const root=tree.get(firstRoot);
    const sub=positions(root,.46);
    assert.equal([...sub.keys()].filter(n=>n.leaf).length,14);
    for(const n of sub.keys()) assert(n.first>=root.first && n.last<=root.last);
    console.log("Subtree",root.id,root.size,sub.size);
  }
  views++;total+=full.size;leaves+=tree.leaves.length;
}
assert(views>0 && total>leaves);
console.log({views,total,leaves});
