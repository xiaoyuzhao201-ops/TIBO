/** Offline exhaustive G76/G79/G82/G85 routes, controls and exact archive checks. */
import {strict as assert} from "node:assert";
import {readFile} from "node:fs/promises";
import {gunzipSync} from "node:zlib";
import {createHash} from "node:crypto";
import {Library} from "../site/js/models.js";
import {file,h,setLang} from "../site/js/lib.js";
import {content,clear} from "../site/js/journal-conflicts.js";
import {ref} from "../site/js/journal.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const lib=await new Library().load(),data=await file("exteriors");
const fmt=v=>BigInt(v).toLocaleString("en-US");
const rate=v=>{
  if(v==null)return "—";
  const [a,b=1]=v.split("/");
  return (100*(Number(a)/Number(b))).toFixed(4)+"%";
};
const focus=r=>r.node+"/"+r.record;
for(const [name,study,path,dir='results'] of [["distance",76,"summary.tsv"],["layers",76,"profiles.tsv.gz"],
  ["weight",79,"summary.tsv"],["equal",79,"profiles.tsv.gz"],["positions",79,"positions.tsv"],["changes",79,"differences.tsv"],
  ["five",82,"profiles.tsv"],["switches",82,"changes.tsv"],["triples",82,"frequencies.tsv"],
  ["withdrawals",82,"withdrawals.tsv","independent"],["topologies",82,"trees.tsv","counts"],
  ["coverage",70,"coverage.tsv","counts"],
  ["native",85,"profiles.tsv"],["rules",85,"decisions.tsv"],["graph",85,"summary.tsv"],["edges",85,"edges.tsv.gz"]]){
  const key="study/g"+study+"/"+dir+"/"+path;
  const bytes=await readFile(new URL("../"+key,import.meta.url));
  const block=path.endsWith(".gz")?gunzipSync(bytes):bytes;
  assert.equal(createHash("sha256").update(block).digest("hex"),data.sources[key]);
  const [header,...rows]=block.toString().trimEnd().split("\n"),keys=header.split("\t");
  assert.deepEqual(data[name],rows.map(s=>{
    const values=s.split("\t");
    return Object.fromEntries(keys.map((k,i)=>[k,values[i]||null]));
  }));
}
function matrix(html){
  return [...html.matchAll(/<tbody>(.*?)<\/tbody>/gs)].map(v=>
    [...v[1].matchAll(/<tr>(.*?)<\/tr>/gs)].map(row=>
      [...row[1].matchAll(/<t[hd][^>]*>(.*?)<\/t[hd]>/gs)].map(c=>c[1].replace(/<[^>]*>/g,"").trim())));
}
const links=new Set();
let renders=0,joint=0,absent=0,graphs=0;
for(const lang of ["zh","en"]){
  setLang(lang);
  const call=v=>v==="unresolved"?(lang==="zh"?"未过线":"No call"):v==="no_registration"?(lang==="zh"?"无登记":"No registration"):v;
  const lower=(r,k="")=>[fmt(r[k+"n"]),fmt(r[k+"n0"])+" / "+fmt(r[k+"n1"]),call(r[k+"K"]),rate(r[k+"K_C"]),call(r[k+"Z"]),rate(r[k+"Z_C"])];
  for(const version of ["1.1","2.1"]){
    const rows=data.coverage.filter(r=>r.version===version);
    for(const target of new Set(rows.map(focus)))for(const panel of new Set(data.five.map(r=>r.panel))){
      const coverage=rows.filter(v=>focus(v)===target).map(r=>[r.L,r.R,r.e,r.C,r.missing||"—"]);
      const same=v=>focus(v)===target&&v.version===version&&v.panel===panel;
      const options=data.five.filter(same);
      assert.equal(options.length,version==="1.1"||target.includes("00496")?0:6);
      for(const r of options.length?options:[{}]){
        const {source,window}=r;
        const html=await content(lib,{study:"82",version,target,panel,source,window});
        assert.doesNotMatch(html,/undefined|NaN|>null<|Infinity/);
        const tables=matrix(html);
        assert.deepEqual(tables.pop(),coverage);
        assert.ok(html.includes(h(ref(73,{panel,target,version}))));
        if(!source){absent++;assert.equal(tables.length,0);continue;}
        joint++;
        const [calls,bounds,changes,counts]=tables;
        assert.ok(html.includes(h(ref(79,{panel,target,version}))));
        const sameSource=v=>same(v)&&v.source===source;
        const match=v=>sameSource(v)&&v.window===window;
        assert.deepEqual(calls.map(v=>v.slice(1)),["I","left","right"].map(k=>[
          r[k]||(lang==="zh"?"未过线":"No call"),...["A","B","C"].map(c=>rate(r[k+"_"+c]))]));
        assert.deepEqual(bounds.map(v=>[v[0],...v.slice(2)]),data.withdrawals.filter(match).map(v=>
          [v.triple,v.n,rate(v.minimum),v.drop_locus,v.drop_position]));
        assert.deepEqual(changes,data.switches.filter(sameSource).map(v=>[v.I,fmt(v.pairs),fmt(v.all_CC),fmt(v.some_CC),fmt(v.no_CC)]));
        assert.deepEqual(counts,data.triples.filter(match).map(v=>[v.triple,fmt(v.count),data.topologies.filter(a=>a.triple===v.triple).map(a=>a.cherries||"—").join(" / ")]));
        for(const [key,value] of Object.entries({source,window,version}))assert.ok(html.includes('data-param="'+key+'" value="'+value+'" aria-pressed="true"'));
        assert.ok(html.includes(lang==="zh"?"联合未过线":"joint test does not")===Boolean(["B","C"].includes(r.I)&&r.left==="C"&&r.right==="C"));
      }
    }
  }
  for(const p of [{source:"X"},{window:"odd"},{target:"missing"}])await assert.rejects(content(lib,{study:"82",...p}),e=>Boolean(e.record));
  for(const scope of data.graph){
    const {panel,window,test,defer}=scope;
    const html=await content(lib,{study:"85",panel,window,test,defer});
    graphs++;
    assert.doesNotMatch(html,/undefined|NaN|>null<|Infinity/);
    for(const [k,v] of Object.entries({window,test,defer}))assert.ok(html.includes('data-param="'+k+'" value="'+v+'" aria-pressed="true"'));
    const [summary,records,remaining=[]]=matrix(html);
    const same=v=>v.panel===panel&&v.window===window&&v.test===test;
    assert.deepEqual(summary.map(v=>v.slice(1)),data.graph.filter(same).map(v=>[v.original,v.direct,v.unavailable,v.changed,v.direct_left,v.remaining]));
    assert.equal(remaining.length,+scope.remaining);
    const provider=panel.startsWith("z24-")?panel:"z24-loci";
    const selected=data.rules.filter(same);
    assert.equal(records.length,+scope.direct);
    for(const [i,r] of selected.entries()){
      const v=data.native.find(a=>a.panel===provider&&a.window===window&&a.node===r.node&&a.block===r.block&&a.record===r.original);
      const joint=v.original_I+"CC";
      assert.ok(records[i][0].includes(v.record));
      assert.deepEqual(records[i].slice(1,-1),[v.original_I,+v.available?fmt(v.n):"—",rate(v["I_"+v.original_I]),rate(v.left_C),rate(v.right_C),joint+" "+rate(v["joint_"+joint])]);
      if(!+v.available)assert.equal(records[i].at(-1),lang==="zh"?"未测 · 保持":"Untested · retain");
    }
    for(const [i,r] of data.edges.filter(v=>same(v)&&v.defer===defer).entries()){
      for(const [j,prefix] of ["","other_"].entries()){
        for(const key of ["node","block"])assert.ok(remaining[i][j].includes(r[prefix+key]));
      }
    }
    for(const [,url] of html.matchAll(/href="(#tree[^"]+)"/g)){
      if(links.has(url))continue;
      links.add(url);
      const args=new URLSearchParams(url.replaceAll("&amp;","&").split("?")[1]);
      assert.ok((await lib.tree(args.get("view"))).get(args.get("id")),url);
    }
  }
  for(const p of [{test:"other"},{defer:"none"},{panel:"z24-loci"},{window:"all"}])
    await assert.rejects(content(lib,{study:"85",...p}),e=>Boolean(e.record));
  for(const d of data.distance){
    const {panel,version}=d,target=focus(d);
    const same=r=>r.version===version&&r.panel===panel&&focus(r)===target;
    const w=data.weight.find(same),layers=data.layers.filter(same),equal=data.equal.filter(same);
    const pos=data.positions.filter(same).map(r=>lower(r));
    const dif=data.changes.filter(same).map(r=>[fmt(r.positive),fmt(r.negative),fmt(r.tied),rate(r.mean),rate(r.minimum)]);
    for(const [i,r] of layers.entries()){
      const step=r.step;
      for(const study of ["76","79"]){
        const html=await content(lib,{study,version,panel,target,step});
        renders++;
        assert.doesNotMatch(html,/undefined|NaN|>null<|Infinity/);
        for(const item of ["<span>G"+study+"</span>",d.block,d.record,r.sister,'data-param="version" value="'+version+'" aria-pressed="true"',
          h(ref(study==="76"?79:76,{panel,target,version,step})),h(ref(73,{panel,target,version})),...Object.values(data.sources)])
          assert.ok(html.includes(item),item);
        for(const [k,v] of Object.entries({panel,target,step})){
          const options=html.split('<select name="'+k+'"')[1].split("</select>")[0];
          assert.ok(options.includes('value="'+v+'" selected'));
          assert.equal(options.match(/ selected>/g)?.length,1);
        }
        const metrics=[...html.matchAll(/<dd>([^<]*)<small>/g)].map(m=>m[1]);
        assert.deepEqual(metrics,[fmt(r.size),fmt(r.cumulative),d.first_C,study==="76"?d.first_measured:w.first_C]);
        const [selected,positions,changes]=matrix(html);
        assert.deepEqual(selected.map(v=>v.slice(1)),study==="76"?["shell_","near_","scope_"].map(k=>lower(r,k)):[lower(r,"near_"),lower(equal[i])]);
        if(study==="79"){
          assert.deepEqual(positions.map(v=>v.slice(1)),pos);
          assert.deepEqual(changes.map(v=>v.slice(2)),dif);
        }
        for(const [,url] of html.matchAll(/href="(#tree[^"]+)"/g)){
          if(links.has(url))continue;
          links.add(url);
          const args=new URLSearchParams(url.replaceAll("&amp;","&").split("?")[1]);
          assert.ok((await lib.tree(args.get("view"))).get(args.get("id")),url);
        }
      }
    }
  }
  for(const study of ["76","79"]){
    assert.deepEqual(clear("version",{study}),["target","step"]);
    assert.deepEqual(clear("target",{study}),["step"]);
    assert.deepEqual(clear("panel",{study}),[]);
    for(const p of [{step:"0"},{step:"50"},{version:"1.1",target:"i10-n08258/tbm008235"},{version:"3.0"},{panel:"g40"}])
      await assert.rejects(content(lib,{study,...p}),e=>Boolean(e.record));
    for(const version of ["1.1","2.1"])assert.match(await content(lib,{study,version}),/<tbody>/);
  }
}
assert.deepEqual([renders,joint,absent,graphs],[6016,576,112,324]);
console.log("Exterior studies:",renders+joint+absent+graphs,"renders,",links.size,"tree routes");
