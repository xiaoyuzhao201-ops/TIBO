/** Exhaustive offline checks for conditions, material links and paired observations. */
import {strict as assert} from "node:assert";
import {readFile} from "node:fs/promises";
import {gunzipSync} from "node:zlib";
import {createHash} from "node:crypto";
import {Library} from "../site/js/models.js";
import {file,setLang,treeLink,h} from "../site/js/lib.js";
import {content,clear} from "../site/js/journal-conflicts.js";
import {studyModule} from "../site/js/study-index.js";
import {ref,label} from "../site/js/journal.js";

globalThis.fetch=async url=>new Response(await readFile(new URL("../site/"+url,import.meta.url)));
globalThis.document={documentElement:{}};
const lib=await new Library().load(),data=await file("conflicts");
const routes=new Set(),checkedTrees=new Set();
const fmt=n=>n==null?"—":BigInt(n).toLocaleString("en-US");
const focus=r=>r.node+"/"+r.record;
const zPanel=p=>p.startsWith("z24-")?p:"z24-loci";
const panels=Object.keys(data.rules);
let renders=0;
const rawTables={};
for(const [path,digest] of Object.entries(data.sources)){
  const bytes=await readFile(new URL("../"+path,import.meta.url));
  const raw=path.endsWith(".gz")?gunzipSync(bytes):bytes;
  assert.equal(createHash("sha256").update(raw).digest("hex"),digest,path);
  const [header,...lines]=raw.toString().trimEnd().split("\n"),fields=header.split("\t");
  rawTables[path]=lines.map(line=>{
    const parts=line.split("\t");
    return Object.fromEntries(fields.map((k,i)=>[k,parts[i]||null]));
  });
}
function table(n,name,dir="results"){return rawTables["study/g"+n+"/"+dir+"/"+name];}
for(const [key,n,name,dir] of [["singles",67,"records.tsv"],["subsets",67,"subsets.tsv"],
  ["earlier",70,"summary.tsv"],["profiles",70,"profiles.tsv"],["limits",70,"limits.tsv","contrast"],
  ["outer",73,"summary.tsv"],["coverage",73,"coverage.tsv","counts"],["outer_joint",73,"joint.tsv"],
  ["outer_votes",73,"profiles.tsv"],["outer_limits",73,"limits.tsv"],["variables",64,"variables.tsv"]])assert.deepEqual(data[key],table(n,name,dir));
assert.deepEqual(data.pairs,table(63,"paired.tsv").filter(v=>v.scope==="literal"));
assert.deepEqual(data.eminium,table(63,"details.tsv.gz").filter(v=>v.scope==="literal"&&v.view==="paired"));
for(const r of table(67,"summary.tsv"))assert.deepEqual({panel:r.panel,rule:r.rule,...data.rules[r.panel][r.rule]},r);
for(const r of table(64,"summary.tsv"))assert.deepEqual({panel:r.panel,...data.extra[r.panel]},r);
const edges=table(61,"edges.tsv.gz").filter(r=>r.change!=="lost");
const key=r=>[r.panel,r.mask,r.window,r.node,r.block,r.action,r.other_node,r.other_block,r.other_action].join("/");
const shared=new Map(table(64,"edges.tsv.gz").map(r=>[key(r),r.shared]));
assert.equal(shared.size,59);
for(const r of edges)if(shared.has(key(r)))r.shared=shared.get(key(r));
assert.deepEqual(data.cases.map(({edges,...r})=>r),table(61,"cases.tsv"));
assert.equal(data.cases.length,174);
assert.equal(edges.length,4078);
assert.equal(data.pairs.length,42);
assert.equal(data.earlier.length,48);
assert.equal(data.subsets.length,284);
assert.deepEqual(clear("mask",{mask:"0",window:"paired"}),["edge","window"]);
assert.deepEqual(clear("mask",{mask:"7",window:"native"}),["edge","window"]);
assert.deepEqual(clear("mask",{mask:"5",window:"balanced"}),["edge"]);
for(const k of ["panel","window"])assert.ok(clear(k,{}).includes("edge"));

function assertIn(html,expected){
  for(const text of expected){
    if(typeof text==="string")assert.ok(html.includes(text),"absent: "+text);
    else{
      const options=html.split('<select name="'+text.key+'"')[1]?.split("</select>")[0];
      assert.ok(options?.includes('value="'+text.value+'" selected'),text.key+" expected "+text.value);
      assert.equal(options.match(/ selected>/g)?.length,1);
    }
  }
}
function matrix(html){
  return [...html.matchAll(/<tbody>(.*?)<\/tbody>/gs)].map(v=>
    [...v[1].matchAll(/<tr>(.*?)<\/tr>/gs)].map(row=>
      [...row[1].matchAll(/<t[hd][^>]*>(.*?)<\/t[hd]>/gs)].map(c=>c[1].replace(/<[^>]*>/g,"").trim())));
}
async function render(study,p={},expected=[]){
  const html=await content(lib,{study,...p});
  assert.doesNotMatch(html,/undefined|NaN|>null<|Infinity/);
  assertIn(html,["<span>G"+study+"</span>",...expected]);
  for(const [,url] of html.matchAll(/<a [^>]*href="(#[^"]+)"/g)){
    if(routes.has(url))continue;
    routes.add(url);
    const [page,query]=url.replaceAll("&amp;","&").split("?");
    const args=Object.fromEntries(new URLSearchParams(query));
    if(page==="#tree"){
      assert.ok((await lib.tree(args.view)).get(args.id),url);
      checkedTrees.add(args.id);
    }else if(page==="#research"){
      const target=await (await studyModule(args.study)).content(lib,args);
      assertIn(target,["<span>G"+args.study+"</span>"]);
      assert.doesNotMatch(target,/undefined|NaN|>null</);
    }else assert.fail(url);
  }
  renders++;
  return html;
}
function metrics(html,values){
  assert.deepEqual([...html.matchAll(/<dd>([^<]*)<small>/g)].map(m=>m[1]),values.map(fmt));
}
function selected(k,v){return {key:k,value:v};}
function pressed(k,v){return 'data-param="'+k+'" value="'+v+'" aria-pressed="true"';}
for(const lang of ["zh","en"]){
  setLang(lang);
  for(const c of data.cases){
    const {panel,mask,window}=c;
    const found=edges.filter(r=>r.panel===panel&&r.mask===mask&&r.window===window);
    assert.deepEqual(c.edges,found);
    assert.equal(found.length,+c.conflicts);
    for(let i=0;i<Math.max(1,found.length);i++){
      const r=found[i],edge=r?String(i+1):undefined;
      const html=await render("61",{panel,mask,window,edge},[selected("panel",panel),selected("mask",mask),selected("window",window)]);
      metrics(html,[c.demands,c.conflicts,c.min_removed,c.deferred]);
      if(!r){assert.ok(!html.includes('name="edge"'));continue;}
      assertIn(html,[selected("edge",edge),r.block,r.other_block]);
      for(const p of [r.first_path,r.second_path]){
        for(const pair of p.split(","))assertIn(html,[h(treeLink("g37work",pair.split("/")[0]))]);
      }
      if(r.shared)assertIn(html,[h(treeLink("g37wholework",r.shared))]);
    }
  }
  for(const panel of new Set(data.variables.map(r=>r.panel))){
    for(const window of ["native","scope_only","shares_only"]){
      const rows=data.variables.filter(r=>r.panel===panel&&r.window===window);
      const html=await render("64",{panel,window},[pressed("window",window)]);
      const [summary,vars]=matrix(html);
      assert.equal(vars.length,4);
      assert.deepEqual(summary.map(v=>v.slice(1)),Object.values(data.extra).map(r=>[r.pairs,r.dual,r.drop_in,r.drop_out]));
      rows.forEach((r,i)=>{
        assert.equal(vars[i][3],r.shared||"—");
        assertIn(vars[i][0],[r.block.slice(0,6),r.node.slice(-5)]);
        for(const [j,code] of [r.include,r.exclude].entries())if(code)assertIn(vars[i][j+1],code.split(","));
      });
    }
  }
  for(const panel of panels){
    const singles=data.singles.filter(r=>r.panel===zPanel(panel));
    assert.equal(singles.length,13);
    for(const r of singles){
      const target=focus(r);
      const html=await render("67",{panel,target},[selected("target",target),data.materials[r.record].accession,
        h(r.node==="i10-n00496"?ref(63):ref(70,{panel:r.panel,target}))]);
      const [summary,sets]=matrix(html);
      assert.deepEqual(summary.map(v=>v.slice(1)),["native","testable","required","subsets","any_side"].map(k=>{
        const x=data.rules[panel][k];return [x.before,x.kept,x.remaining];
      }));
      const source=data.subsets.filter(v=>v.panel===r.panel&&focus(v)===target);
      assert.equal(sets.length,2**Number(r.right)-1);
      assert.deepEqual(sets.map(v=>v.slice(0,2)),source.map(v=>[v.kept,v.n]));
    }
  }
  for(const r of data.earlier){
    const target=focus(r),panel=r.panel;
    for(const half of ["all","0","1"]){
      const html=await render("70",{panel,target,half},[pressed("half",half),selected("target",target),
        h(ref(67,{panel:panel==="z24-loci"?"g40":panel,target}))]);
      metrics(html,[r.loci,r.quartets,r.changed,r.resolved_change]);
      const [calls,limits]=matrix(html);
      const votes=data.profiles.filter(v=>v.panel===panel&&focus(v)===target);
      assert.deepEqual(calls.map(v=>v[2]),votes.flatMap(v=>[v.K_n,v.Z_n]));
      assert.equal(calls.length,4);
      const selectedLimits=data.limits.filter(v=>v.panel===panel&&focus(v)===target&&v.half===half);
      assert.equal(limits.length,6);
      assert.deepEqual(limits.map(v=>v.slice(2,7)),selectedLimits.map(v=>[v.n,fmt(v.quartets),v.A,v.B,v.C]));
    }
  }
  let measured=0,absent=0;
  for(const r of data.coverage){
    const version=r.version,target=focus(r);
    for(const panel of new Set(data.outer.map(v=>v.panel))){
      const match=v=>v.version===version&&focus(v)===target&&v.panel===panel;
      const windows=data.outer.filter(match);
      assert.equal(windows.length,r.missing?0:version==="1.1"?1:2);
      for(const row of windows.length?windows:[null]){
        const compare=row?.window;
        const html=await render("73",{panel,target,version,compare},[pressed("version",version),
          selected("target",target),selected("panel",panel),h(r.node==="i10-n00496"?ref(63):ref(70,{panel,target}))]);
        const [coverage,votes,...joints]=matrix(html);
        assert.deepEqual(coverage,[["Kew "+version+" / Z24",r.missing?.includes("e")?"—":r.e,r.A||"—",r.C||"—",fmt(r.D)]]);
        if(!row){
          absent++;
          assert.equal(votes,undefined);
          assertIn(html,[lang==="zh"?"不能测 O":"O cannot be tested"]);
          for(const c of r.missing)assertIn(html,[({e:["待测材料","Focal sample"],A:["目标侧","Target arm"],
            C:["姊妹侧","Sister arm"],D:["父组外","Exterior"]})[c][Number(lang==="en")]]);
          continue;
        }
        measured++;
        metrics(html,[row.O_n,row.O_quartets,row.I_n,row.I_quartets]);
        assertIn(html,[pressed("compare",compare)]);
        if(version==="1.1")assertIn(html,[lang==="zh"?"不能测 I":"no shared left reference"]);
        const select=v=>match(v)&&v.window===compare;
        const calls=data.outer_votes.filter(select);
        assert.equal(votes.length,+row.I_available?4:2);
        assert.deepEqual(votes,calls.map(v=>{
          const rate=s=>{const [a,b=1]=s.split("/");return (100*(Number(a)/Number(b))).toFixed(4)+"%";};
          const lower=["all","0","1"].map(half=>data.outer_limits.find(a=>select(a)&&a.question===v.question&&a.source===v.source&&a.half===half));
          return [v.question+" · "+(v.source==="K"?"Kew "+version:label(panel)),fmt(v.n),
            ...[v.vote,v.half0,v.half1,v.direction].map(c=>c?label(c):lang==="zh"?"未过线":"No call"),
            v.question==="O"?lower.map(a=>rate(a.C)).join(" / "):"—"];
        }));
        assert.deepEqual(joints,data.outer_joint.filter(select).map(a=>
          [..."ABCU"].map(x=>[x,...[..."ABCU"].map(y=>fmt(a[x+y]))])));
      }
    }
  }
  assert.deepEqual([measured,absent],[104,48]);
  for(const r of data.pairs){
    const {policy,part,drop}=r;
    const html=await render("63",{policy,part,drop},[pressed("part",part),pressed("policy",policy),selected("drop",drop)]);
    metrics(html,[r.quartets,r.different,r.resolved_changes]);
    const [grades,cells]=matrix(html);
    assert.equal(grades.length,6);
    const source=data.eminium.filter(v=>v.policy===policy&&v.drop===drop);
    const rate=(s,precision)=>{const [a,b=1]=s.split("/");return (100*(Number(a)/Number(b))).toFixed(precision)+"%";};
    assert.deepEqual(grades.map(row=>row.slice(4)),source.map(v=>[
      rate(v.min_A,4),rate(v.min_B,4),rate(v.min_C,4),rate(v.mean_U,5)]));
    assert.deepEqual(cells,[..."ABCU"].map(x=>[x,...[..."ABCU"].map(y=>fmt(r[x+y]))]));
  }
  for(const study of ["61","64","67","70","73","63"])await render(study);
  for(const p of [{study:"61",mask:"8"},{study:"61",mask:"0",window:"base_A"},
    {study:"61",edge:"0"},{study:"64",panel:"g40"},{study:"67",target:"absent"},
    {study:"70",target:"i10-n00496/tbm002004"},{study:"73",version:"1.1",compare:"both"},{study:"73",version:"3.1"},{study:"63",drop:"999"}])
    await assert.rejects(content(lib,p),e=>Boolean(e.record));
}
console.log("Conflicts:",renders,"renders,",routes.size,"routes,",checkedTrees.size,"tree targets");
