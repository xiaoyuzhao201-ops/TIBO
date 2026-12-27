/** Direct tests of rival sets with a controlled change to the fourth region. */
import {$,$$,h,t,s,fold,count,pct,file,studyName,verdictText,link,copyLink,caseLink,
  treeLink,unavailable,filterNotice,replaceRoute,iconButton,textLink,repo,download} from "./lib.js";
import {quartet} from "./cases.js";
import {facets, scopes, selectTest, unpack, members} from "./review-core.js";

const labels = () => ({
  all:t("全部","All"),strict:t("严格层","Strict"),kew:t("严格层中与 Kew 分歧","Strict · Kew"),
  three:t("其中分半与 G11 通过","Also split + G11"),other:t("严格层中与其他研究分歧","Strict · Others"),
  drop:t("工作树新收缩","Removed from working"),turn:t("固定位点后反向","Reversed at fixed loci"),
  loss:t("退出严格层","Left strict"),old:t("原 G24 八组","G24 cohort"),original:t("原 G23 名单","G23 cohort")
});
const name = k => ({
  x:t("X · 共有","X · Shared"),z:t("Z · 仅候选","Z · Candidate only"),y:t("Y · 仅对手","Y · Rival only"),
  base:t("全部 D","Full D"),a:t("候选近邻 Dᴀ","Candidate Dᴀ"),b:t("对手近邻 Dʙ","Rival Dʙ"),
  common:t("近邻交集","Intersection"),fresh_a:t("重新寻找 Dᴀ","Reselected Dᴀ"),fresh_b:t("重新寻找 Dʙ","Reselected Dʙ"),
  base_on_a:t("原 D · 限 Dᴀ 位点","Full D on Dᴀ loci"),base_on_b:t("原 D · 限 Dʙ 位点","Full D on Dʙ loci"),
  base_shared:t("原 D · 共同位点","Full D · shared loci"),a_shared:t("Dᴀ · 共同位点","Dᴀ · shared loci"),
  b_shared:t("Dʙ · 共同位点","Dʙ · shared loci"),only_a:t("仅属 Dᴀ","Dᴀ only"),only_b:t("仅属 Dʙ","Dʙ only"),
  rest:t("其余 D","Remaining D")
}[k]);
const policy = k=>({all:t("Kew 全部取样","All Kew"),same_unit:t("同登记单位","Same units"),
  literal_runs:t("同运行号","Identical runs")}[k]);
const judge = k=>({supports:t("支持候选","Supports candidate"),unavailable:t("缺区","Missing region"),
  insufficient:t("观测不足","Insufficient"),unresolved:t("未分清","Open")}[k] || verdictText(k));
const ribbon = k=>`<span class="verdict v-${k}">${h(judge(k))}</span>`;
const directions=["xz","xy","yz","unresolved"];
const label = k=>({xz:t("候选","Candidate"),xy:t("发表分组","Rival"),yz:t("第三方向","Third"),unresolved:t("未解","Unresolved")}[k]);
const printable = k=>k==="unresolved"?label(k):k.toUpperCase();
const oldStudy = c=>c.origin==="g24"?"kew4":c.peer;
const specs = (db,c)=>[studyName("kew4"),...(c.peer!=="kew4"?[studyName(c.peer)]:[])];
const eligibility = r=>r.strict==="1" ? t("严格层保留","Strict layer") :
  r.working==="1"?t("仅工作层","Working only"):t("已收缩","Contracted");
const code = x=>`<code>${h(x)}</code>`;
const status = (r,work,strict)=>r[strict]==="1"?t("严格层","Strict"):r[work]==="1"?t("工作层","Working only"):t("收缩","Contracted");
function track(r) {
  const editions=[["G23","g23_working","g23_strict","working","challenged"],["G24","g24_working","g24_strict","g24work","g24strict"],["G25","working","strict","g25work","g25strict"]];
  return `<div class="edition-track">${editions.map(([edition,w,z,tree,check])=>{
    const retained=r[w]==="1";
    const target=r[z]==="1"?check:tree;
    return `<a href="${treeLink(target,r.id)}" class="${retained?"kept":"removed"}"><small>${edition}</small>
       <b>${status(r,w,z)} ${s("arrow",14)}</b></a>`;
  }).join(s("right",14))}</div>`;
}
function message(r) {
  if (r.g24_working==="0") return t("此前已有反证，近邻结果单列，不恢复旧版已收缩的分支。",
    "An earlier screen already found counterevidence. This test cannot restore a contracted clade.");
  if (r.working==="0") return t("至少一项近邻检验有稳健反证，本轮从工作树收缩。","A robust rival split in at least one near test removes the clade from the working tree.");
  if (r.strict==="1") return t("历次严格筛选均通过。每项比较的两种近邻范围均支持候选。","All strict screens passed. Both exterior definitions support this candidate in every comparison.");
  if (r.g24_strict==="1") return r.main==="unavailable" ?
    t("原近邻在登记投影中缺失。新找一组材料会改变问题，原检验保留缺口。","The original neighbours were lost under projection. A new search changes the comparison and cannot fill that gap.") :
    t("原先通过严格层。缩小第四区后，至少一次在相同位点上失去稳健多数。","Previously strict. At least one near test lost its robust majority on the same loci.");
  return t("工作树保留，未通过此前所有严格条件。此处另列近邻结果。","Retained in the working tree. Earlier strict requirements were not all met.");
}
function vote(c,db,field,side) {
  const p=unpack(c,db,field,side), actual=scopes.includes(field);
  const n=actual?db.tests[c[field]][1]:null;
  const absent=c.results[field]==="unavailable";
  const text=directions.map(k=>printable(k)+" "+pct(p[k],2)).join(" · ");
  const result=absent?judge("unavailable"):directions.includes(p.vote)?p.vote.toUpperCase():verdictText(p.vote);
  return `<div class="near-row" data-scope="${field}">
    <div><b>${name(field)}</b><small>${n==null?"":count(n)+t(" 份 · "," tips · ")}${count(p.usable)}${t(" 位点"," loci")}</small></div>
    <div class="near-bar">${p.usable?`<div class="stack" role="img" aria-label="${text}">
      ${directions.map(k=>`<span class="fill-${k}" style="width:${100*p[k]}%"></span>`).join("")}<i></i></div>
      <small>${directions.map(k=>`<span><b>${printable(k)}</b> ${pct(p[k],2)}</span>`).join("")}</small>`:
      `<div class="unmeasured">${absent?t("无对应取样","No matching tips"):t("无可测位点","No usable loci")}</div>`}</div>
    <div class="near-result"><b class="${p.vote}">${result}</b>
      <small>${p.vote==="xy" || p.vote==="yz" || p.vote==="xz"?t("撤一最低 ","Min ")+pct(p["min_"+p.vote],2):p.usable?t("未满足条件","Below threshold"):""}</small></div>
  </div>`;
}
function presentation(c,db) {
  const same=c.a===c.b, noA=!db.tests[c.a][1],noB=!db.tests[c.b][1];
  const warning=noA || noB?t("投影后至少一侧没有近邻。重新寻找是另一个检验。","A projected near set is empty. Reselecting neighbours creates a different comparison."):
    same?t("两棵树选出的近邻相同，只计一次。","Both trees select the same neighbours, counted once."):
    t("近邻只按树上首次遇到外部材料的祖先层确定。","Each near set is taken from the first ancestor with eligible exterior tips.");
  return `<div class="trial-tags">${directions.map(k=>`<span><i class="swatch fill-${k}"></i>${k==="unresolved"?label(k):printable(k)+" "+label(k)}</span>`).join("")}</div>
    ${specs(db,c).map((panel,i)=>`<section class="observed"><strong>${panel}</strong>${["base","a","b"].map(k=>vote(c,db,k,i)).join("")}</section>`).join("")}
    <p class="method-note">${warning} ${t("条形表示位点等权平均，白线在一半。需至少两个可测位点，且撤去任一位点仍严格过半。判定用未舍入值。","Bars give equal-locus means with a 50% line. A vote requires two or more loci and a strict majority after removing any one, before rounding.")}</p>`;
}
function details(c,db,r) {
  const opposite=oldStudy(c);
  const scopesList=`<div class="region-chooser">${["x","z","y","base","a","b","common"].map((k,i)=>{
    const n = i<3?null:db.tests[c[k]][1];
    return `<button data-region="${k}" aria-pressed="${i===0}">${name(k)} <b>${count(n??0)}</b></button>`;
  }).join("")}</div>`;
  const panels=specs(db,c);
  return `<section class="paper-section">
    <h3>${t("四区与原始取样","Membership and sources")}</h3>
    <p class="method-note">${t("X 为共有成员，Z 只在候选，Y 只在发表分组。D 在两者之外，各区各取一份。下方按 Kew 端编号列出，位点中未必全部可见。",
    "X is shared, Z is unique to the candidate, Y to the rival. D is outside both. Draw one from each region. The Kew records below need not all be visible at every locus.")}</p>
    <div class="quartets">${quartet("X","Z","Y","D","XZ · "+label("xz"),"xz")}${quartet("X","Y","Z","D","XY · "+label("xy"),"xy")}${quartet("Y","Z","X","D","YZ · "+label("yz"),"yz")}</div>
    ${scopesList}
    <div id="region-items"></div>
    <div class="paper-links">
      <a href="${treeLink("candidate",c.ancestor_a)}">${t("候选近邻所在祖先","Candidate ancestor")}　${code(c.ancestor_a)} ${s("arrow",13)}</a>
      <a href="${treeLink(opposite,c.ancestor_b)}">${t("对手近邻所在祖先","Rival ancestor")}　${code(c.ancestor_b)} ${s("arrow",13)}</a>
    </div>
  </section>
  <section class="paper-section">
    <h3>${t("对照与复算","Controls and replication")}</h3>
    <p class="method-note">${t("分别在各近邻可测的位点上重算全部 D，再把三者限制到共同可测的位点。重新寻找、交集和独有部分只用于诊断。",
      "Re-evaluate full D on the usable loci of each near set, then on the loci all three share. Reselections and disjoint subsets are diagnostics only.")}</p>
    ${[
      [t("固定可测位点","Hold loci fixed"),["base_on_a","a","base_on_b","b","base_shared","a_shared","b_shared"]],
      [t("分开查看两侧独有部分与交集","Disjoint subsets of D"),["common","only_a","only_b","rest"]],
      ...(c.fresh_a!==c.a || c.fresh_b!==c.b?[[t("先投影再找近邻","Reselect after projection"),["fresh_a","fresh_b"]]]:[])
    ].map(([title,fields])=>`<details class="plain-details"><summary>${title} ${s("down",15)}</summary>
      ${panels.map((panel,j)=>`<div class="observed"><strong>${panel}</strong>${fields.map(k=>vote(c,db,k,j)).join("")}</div>`).join("")}
      </details>`).join("")}
    <details class="plain-details"><summary>${t("交替分半与检验编号","Alternating halves and test IDs")} ${s("down",15)}</summary>
      <div class="review-scroll"><table><thead><tr><th>${t("范围","Scope")}</th><th>${t("面板","Panel")}</th>
      <th>${t("第一半","First")}</th><th>${t("第二半","Second")}</th></tr></thead>
      <tbody>${["base","a","b"].map(k=>panels.map((panel,j)=>{
        const p=unpack(c,db,k,j);
        return `<tr><td>${name(k)}</td><td>${panel}</td><td>${verdictText(p.half0)} · ${p.n0}</td><td>${verdictText(p.half1)} · ${p.n1}</td></tr>`;
      }).join("")).join("")}</tbody></table></div>
      <p>${code(c.test)} · ${code(c.context)}</p>
      <p class="method-note">${scopes.map(k=>name(k)+"　"+code(db.tests[c[k]][0])).join("<br>")}</p>
      <p>${t("投影前对手","Original rival edges")}　${c.projected.split(",").map(v=>`<a href="${treeLink(opposite,v)}">${code(v)}</a>`).join(" · ")}</p>
    </details>
    <div class="paper-links">
      <a href="${link("about")}">${t("研究方法","Methods")} ${s("arrow",14)}</a>
      ${textLink(repo+"/tree/main/study/g25",t("G25 详情与表格","G25 study and tables"))}
      ${textLink(repo+"/releases/tag/g20261227.25",t("逐位点计数","Per-locus counts"))}
      ${r.g24_cohort==="1"?textLink(repo+"/tree/main/study/kew-sources",t("跨版原树核查","Source history")):""}
      ${c.origin==="g23"?`<a href="${caseLink(r.node,c.test)}">G23 · ${t("原比较","Original test")} ${s("arrow",14)}</a>`:
         textLink(repo+"/tree/main/study/g24",t("G24 原比较","Original G24 tests"))}
    </div>
  </section>`;
}

function studyHeader(r) {
  const source=r.kew_cross==="1" && r.other_cross==="1"?t("Kew 及其他研究","Kew and others"):r.kew_cross==="1"?"Kew 4.0":t("其他研究","Other studies");
  return `<div class="paper-head">
    <div class="index-meta"><span>G25　/　${r.node}</span><span class="verdict v-${r.strict==="1"?"supports":r.working==="1"?"open":"counter"}">${eligibility(r)}</span>
      ${iconButton("copy","link",t("复制本项链接","Copy comparison link"))}</div>
    <h2 class="sci">${h(r.name)}</h2>
    <div class="small"><a href="${treeLink("candidate",r.id)}">${code(r.id)} ${s("arrow",13)}</a>
    · ${count(+r.members)} ${t("份取样","tips")}${+r.members>3?t("（标题列首末两份）"," (first and last shown)"):""} · ${t("分歧来源","Crosses")} ${source}</div>
    ${track(r)}
    ${r.node==="i10-n28351"?`<p class="small">${t("示例 · 选择同运行号的 z24-10eaced933a7658d，查看 Brachylaena discolor 与两组竞争材料的相对位置。","Example · Choose identical runs for z24-10eaced933a7658d to trace the two placements of Brachylaena discolor.")}</p>`:""}
    <p>${message(r)}</p>
    <div class="small">${r.contexts} ${t("个来源情境","source contexts")} · ${r.distinct} ${t("种对照范围","distinct contrasts")}
       · ${t("分半","Halves")} ${r.halves==="1"?t("通过","pass"):t("未全过","incomplete")}
       · G11 ${r.g11_pass==="1"?t("通过","pass"):r.g11?t("未过","failed"):t("未找回","absent")}</div>
    ${r.kew && +r.kew.projected<+r.kew.rivals?`<p class="notice">${t("Kew 原树 "+r.kew.rivals+" 个对手中，"+r.kew.projected+" 个有完整的外部配对四区。没有完整投影的对手仍可查看 Kew 本身的比较。",
    r.kew.projected+" of "+r.kew.rivals+" Kew rivals have complete four-region projections. Kew-only tests remain available.")}</p>`:""}
    ${r.node==="i10-n14108"?`<p class="notice">${t("两个来源复用材料，同运行比较只有 30 个可测位点。G11 未找回该组。",
      "The sources reuse samples. Identical-run tests have only 30 usable loci. G11 did not recover the clade.")}</p>`:""}
  </div>`;
}

function comparison(r,c,db) {
  const tests=db.comparisons[r.node];
  const old=oldStudy(c);
  return `<section class="paper-section">
    <div class="trial-title"><h3>${t("替换第四区","Changing the exterior")}</h3>
      <label><span>${tests.indexOf(c)+1} / ${tests.length}</span>
      <select id="near-test" aria-label="${t("选择发表树对手与登记范围","Choose rival and sample matching")}">
      ${tests.map((v,i)=>`<option value="${i}" ${v===c?"selected":""}>${h(v.branch)} · ${policy(v.policy)} · ${judge(v.main)}</option>`).join("")}</select></label></div>
    <div class="index-meta"><a href="${treeLink(old,c.branch)}">${studyName(old)} · ${code(c.branch)} ${s("arrow",14)}</a>
      <span>${policy(c.policy)}</span>${ribbon(c.main)}</div>
    ${presentation(c,db)}
    <p class="method-note">${t("Dᴀ 由候选树选取，Dʙ 由对手树选取。XY 是这一次选中的发表分组方向，YZ 是第三种分割。同一材料与位点可以在多项检验中重复使用。",
      "Dᴀ and Dʙ come from the candidate and rival trees. XY favours the selected published split, YZ a third alternative. Multiple tests can reuse the same materials and loci.")}</p>
  </section>${details(c,db,r)}`;
}
export async function render(lib,p,signal) {
  const [db,raw]=await Promise.all([file("review"),file("regions")]);
  if (signal.aborted) return;
  const entries=[...lib.reviews.values()].map(r=>{
    const group=lib.caseLabels(r.node);
    const terms=[r.id,r.node,r.g11];
    for(const c of db.comparisons[r.node]){
      terms.push(c.branch,c.test,c.projected,c.context,studyName(oldStudy(c)),policy(c.policy));
      for(const k of scopes) terms.push(db.tests[c[k]][0]);
    }
    for(const leaf of group){
      const vern=lib.vernacular(leaf.name);
      terms.push(leaf.name,leaf.id,leaf.unit,leaf.accession,leaf.sample,leaf.order,leaf.family,vern.zh,...vern.aliases);
    }
    const name=group.length<4?group.map(x=>x.name).join(" + "):group[0].name+" … "+group.at(-1).name;
    return {...r,name,terms:fold(terms.join(" "))};
  });
  const req=p.id?entries.find(x=>x.node===p.id || x.id===p.id):null;
  if (p.id && !req) return unavailable("review",p.id);
  let current=req||entries.find(x=>x.node==="i10-n28351");
  let chosen=selectTest(current,db.comparisons[current.node],p);
  if (!chosen) return unavailable("review",p.branch||p.policy,{id:current.node});
  let grade=Object.hasOwn(facets,p.grade)?p.grade:"all";
  let area, arm="x";
  const filters=labels();
  $("#main").innerHTML=`<section class="shell series reviews">
    <div class="intro-row"><div class="head-left">
      <h1>${t("争议分支","Competing clades")}</h1>
      <p class="scope">${t("G25 · 469 个候选，3,580 项比较。换用近邻后，遗传证据还能支持相同的分组吗？","G25 · 469 clades, 3,580 comparisons. Does the evidence change when the exterior moves closer?")}</p></div>
      <a class="btn" href="${link("cases")}">G23 · ${t("原比较","Earlier tests")} ${s("arrow",14)}</a></div>
    <div class="cohort">
      ${["all","strict","kew","three","other","drop","turn","loss"].map(k=>`<button data-filter="${k}">${filters[k]} <b>${entries.filter(facets[k]).length}</b></button>`).join("")}
    </div>
    <div class="reading">
      <aside class="index-column">
        <label class="mini-input">${s("search",17)}<input id="near-query" type="search" placeholder="${t("名称、分支号、运行号","Name, clade or run ID")}" aria-label="${t("筛选候选","Filter candidates")}" autocomplete="off"></label>
        <div class="index-controls"><select id="review-filter" aria-label="${t("筛选依据","Choose filter")}">
          ${Object.entries(filters).map(([k,title])=>`<option value="${k}">${title}</option>`).join("")}
        </select><span class="index-count" aria-live="polite"></span></div>
        <div class="index-list" id="review-index"></div>
      </aside>
      <article id="review-body"></article>
    </div></section>`;
  const main=$("#main"), body=$("#review-body"), search=$("#near-query"), list=$("#review-index"), drop=$("#review-filter");
  search.value=p.q||"";
  function region(k) {
    arm=k;
    const data=area[k];
    $$("[data-region]").forEach(el=>{
      el.setAttribute("aria-pressed",k===el.dataset.region);
      $("b",el).textContent=count(area[el.dataset.region].length);
    });
    $("#region-items").innerHTML=data.length?`<div class="review-samples">
      ${data.slice(0,10).map(v=>{
        const r=lib.ord.get(v);
        return `<a href="${treeLink("candidate",r.id)}"><span class="sci">${h(r.name)}</span> ${code(r.sample)} ${s("arrow",14)}</a>`;
      }).join("")}</div>
      <div class="sample-actions">
        <small>${data.length>10?t("显示前 10 份","First 10 shown"):""}</small>
        <button class="text-btn" data-act="export-region">${s("download",15)} ${t("导出本区","Export region")} · ${count(data.length)} TSV</button></div>`:
      `<p class="method-note">${t("该范围没有合格材料。","No eligible samples here.")}</p>`;
  }
  function save() {
    replaceRoute("review",{id:current?.node,branch:chosen?.branch,policy:chosen?.policy,
      grade:grade==="all"?null:grade,q:search.value});
    document.title=(current?current.node+" · ":"")+t("近邻检验","Nearest exterior")+" · TIBO";
  }
  function show() {
    body.innerHTML=studyHeader(current)+comparison(current,chosen,db);
    area=members(chosen,db,raw);
    region("x");
    save();
  }
  function update(centre=false,lock=false) {
    const q=fold(search.value);
    const hits=entries.filter(r=>facets[grade](r) && (!q || r.terms.includes(q)));
    if (lock && !hits.includes(current)){
      grade="all";search.value="";
      update(true);
      filterNotice(body);
      return;
    }
    if (!hits.includes(current)){
      current=hits[0];
      chosen=current?selectTest(current,db.comparisons[current.node]):null;
    }
    drop.value=grade;
    $$("[data-filter]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.filter===grade));
    $(".index-count").textContent=count(hits.length)+t(" 组"," clades");
    const prior=list.scrollTop;
    list.innerHTML=hits.map(r=>`<button class="index-item" data-review="${r.node}" aria-pressed="${current===r}">
      <span><i class="dot v-${r.main}"></i>${code(r.node)} <small>${eligibility(r)}</small></span>
      <b class="sci">${h(r.name)}</b></button>`).join("");
    const picked=$('[aria-pressed="true"]',list);
    list.scrollTop=centre && picked?Math.max(0,picked.offsetTop-(list.clientHeight-picked.offsetHeight)/2):prior;
    if(current) show();
    else {
      body.innerHTML=`<p class="empty-note">${t("未找到匹配的候选。请修改检索词或选择全部。","No matching clades. Try another term or choose All.")}</p>`;
      save();
    }
  }
  search.addEventListener("input",()=>update(true),{signal});
  main.addEventListener("click",e=>{
    const el=e.target.closest("button");
    if(!el) return;
    const a=el.dataset;
    if(a.filter){grade=a.filter;update(true);}
    if(a.review){
      current=entries.find(r=>r.node===a.review);
      chosen=selectTest(current,db.comparisons[current.node]);
      $$("[data-review]").forEach(b=>b.setAttribute("aria-pressed",b===el));
      show();
      if(innerWidth<800 || body.getBoundingClientRect().top<0) body.scrollIntoView({block:"start"});
    }
    if(a.region)region(a.region);
    if(a.act==="copy")copyLink();
    if(a.act==="export-region"){
      const data=["candidate\trival\tpolicy\tscope\tordinal\trecord\tsample\tname\tstudy"];
      for(const v of area[arm]){
        const r=lib.ord.get(v);
        data.push([current.node,chosen.branch,chosen.policy,arm,v,r.id,r.sample,r.name,r.study].join("\t"));
      }
      download("g25-"+current.node+"-"+chosen.branch+"-"+chosen.policy+"-"+arm+".tsv","text/tab-separated-values",data.join("\n")+"\n");
    }
  },{signal});
  main.addEventListener("change",e=>{
    if(e.target===drop) {grade=drop.value;update(true);}
    if(e.target.id==="near-test"){
      chosen=db.comparisons[current.node][Number(e.target.value)];
      show();
      $("#near-test").focus({preventScroll:true});
    }
  },{signal});
  update(true,!!req);
  if(req && innerWidth<800)body.scrollIntoView({block:"start"});
}
