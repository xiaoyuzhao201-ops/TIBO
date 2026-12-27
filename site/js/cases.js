/** Direct quartet comparisons, including contrary and insufficient observations. */
import {$,$$,h,t,s,fold,count,pct,file,studyName,verdictText,link,copyLink,
  treeLink,unavailable,filterNotice,replaceRoute,iconButton,paper,textLink,repo} from "./lib.js";

const focus = "i10-n01605";
const policyName = id => id==="literal_runs" ? t("同运行号","Identical runs") : t("同登记单位","Same units");
const names = items => {
  if (items.length<=2) return items.map(r=>r.name).join(" + ");
  return items[0].name+" … "+items.at(-1).name;
};
const states = ["supports","open","counter"];
const tags = ["xz","xy","yz","unresolved"];
const tagText = key=> ({
  xz:t("候选 XZ","Candidate XZ"), xy:t("发表 XY","Published XY"),
  yz:t("第三种 YZ","Third YZ"), unresolved:t("未解","Unresolved")
}[key]);

function ribbon(key) {
  return `<span class="verdict v-${key}">${verdictText(key)}</span>`;
}
function precise(p) {
  if (p!=null && p!==0.5 && pct(p,2)==="50.00%") return (p>0.5?">":"<")+"50%";
  return pct(p,2);
}
function stack(name,d) {
  return `<div class="vote-panel"><div class="vote-head"><strong>${name}</strong>
      <span>${d.usable} / ${d.loci} ${t("位点可测","usable loci")}</span></div>
      ${d.usable ? `<div class="stack" role="img" aria-label="${tags.map(k=>tagText(k)+" "+pct(d[k],2)).join(", ")}">
      ${tags.map(k=>`<span class="fill-${k}" style="width:${100*d[k]}%"></span>`).join("")}<i></i></div>`:
      `<div class="unmeasured">${t("四区未同时可见","Not all regions observed")}</div>`}
      <div class="vote-caption"><span>${verdictText(d.vote)}</span>
        <span>${t("撤一后 XZ 最低","Lowest XZ after deletion")} <b>${precise(d.min_xz)}</b></span></div></div>`;
}
export function quartet(a,b,c,d,label,css) {
  return `<div class="quartet ${css}">
    <svg viewBox="0 0 150 61" aria-label="${a+b+" | "+c+d}" role="img">
      <path d="M26 12H46L57 30 46 48H26M57 30H93M124 12H104L93 30 104 48H124"/>
      <text x="13" y="17">${a}</text><text x="13" y="53">${b}</text>
      <text x="137" y="17">${c}</text><text x="137" y="53">${d}</text>
    </svg><span>${label}</span></div>`;
}
function decision(r) {
  const detail={
    original_counter:t("原四侧检验已出现反证，工作树暂不保留。","A contrary vote in the original neighbourhood excludes this branch from the working tree."),
    quartet_counter:t("至少一项直接比较出现稳健反向，工作树暂不保留。","At least one robust contrary result excludes it from the working tree."),
    open_challenge:t("工作树保留。至少一项比较尚未分清，未进入严格复核树。","Retained in the working tree. An open comparison precludes strict review."),
    all_supported:r.prior_genetic==="1"?t("原四侧有跨研究支持，所有直接比较均获双方支持，进入严格复核树。","Both panels support every challenge and another study supports the original neighbourhood. Retained under strict review."):
      t("所有直接比较都支持候选。原四侧缺少完整跨研究同向证据，仅在工作树保留。","All challenges support this candidate. Full cross-study support for the original neighbourhood is missing. Retained in the working tree only.")
  };
  return detail[r.reason];
}

class Cases {
  async init(lib,p,signal) {
    this.lib=lib;
    [this.tests,this.g11]=await Promise.all([file("evidence"),file("g11")]);
    if (signal.aborted) return;
    this.entries=lib.anchor.cases.map(r=>{
      const group=lib.caseLabels(r.node);
      const fields=[r.node,r.id,...this.tests[r.node].map(a=>a.branch+" "+a.projected+" "+a.test+" "+studyName(a.peer))];
      for (const a of group) fields.push(a.name,a.sample,a.id,a.family,a.order,lib.vernacular(a.name).zh);
      return {...r,group,name:names(group),terms:fold(fields.join(" "))};
    });
    const requested=p.id ? this.entries.find(r=>r.node===p.id || r.id===p.id) :
      p.test ? this.entries.find(r=>this.tests[r.node].some(v=>v.test===p.test)) : null;
    if ((p.id || p.test) && !requested) return unavailable("cases",p.id || p.test);
    this.item=requested || this.entries.find(r=>r.node===focus);
    if (p.test && !this.tests[this.item.node].some(v=>v.test===p.test))
      return unavailable("cases",p.test,{id:this.item.node});
    this.grade=["all","high","supports","open","counter","stress"].includes(p.grade)?p.grade:
      (this.item.prior_genetic==="1"?"high":"all");
    this.chooseTrial(p.test);
    this.build();
    const main=$("#main");
    main.addEventListener("click",e=>{
      const b=e.target.closest("[data-choice]");
      if (b) {
        this.grade=b.dataset.choice;
        this.update();
      }
      const entry=e.target.closest("[data-case]");
      if (entry) {
        this.item=this.entries.find(r=>r.node===entry.dataset.case);
        this.chooseTrial();
        this.update();
        if (innerWidth<800 || $("#case-body").getBoundingClientRect().top<0) $("#case-body").scrollIntoView({block:"start"});
      }
      if (e.target.closest("[data-act=copy]")) copyLink();
    },{signal});
    $("#case-find").addEventListener("input",()=>this.update(),{signal});
    main.addEventListener("change",e=>{
      if (e.target.id!=="trial") return;
      this.chooseTrial(e.target.value);
      this.details();
      $("#trial").focus({preventScroll:true});
      this.save();
    },{signal});
    $("#case-find").value=p.q || "";
    this.update(true,!!requested);
    if (requested && innerWidth<800) $("#case-body").scrollIntoView({block:"start"});
  }
  chooseTrial(id) {
    const items=this.tests[this.item.node];
    this.trial=items.find(r=>r.test===id) || items.find(r=>r.verdict===this.item.main && r.policy==="literal_runs") ||
      items.find(r=>r.verdict===this.item.main || r.verdict==="unresolved" && this.item.main==="open") ||
      items.find(r=>r.policy==="literal_runs") || items[0];
  }
  build() {
    $("#main").innerHTML=`<section class="shell series cases">
      <div class="intro-row"><div class="head-left">
        <h1>G23 · ${t("争议分支","Competing clades")}</h1>
        <p class="scope">${t("322 个候选与发表树交叉。逐一查看 2,220 项同材料比较。","322 candidate clades cross published groups. Inspect 2,220 direct comparisons.")}</p>
      </div><a class="btn" href="${link("review")}">G25 · ${t("近邻检验","Nearest exterior")}</a><a class="btn" href="${link("about")}">${s("book",16)} ${t("怎样判读","Reading the evidence")}</a></div>
      <div class="cohort">
        <button data-choice="all">${t("全部","All")} <b>322</b></button>
        <button data-choice="high">${t("原四侧有支持","Original support")} <b>94</b></button><span class="within">${s("right",15)} ${t("其中","Of these")}</span>
        <button data-choice="supports"><i class="dot v-supports"></i>${t("全部支持","Supported")} <b>31</b></button>
        <button data-choice="open"><i class="dot v-open"></i>${t("未分清","Open")} <b>13</b></button>
        <button data-choice="counter"><i class="dot v-counter"></i>${t("有反证","Contrary")} <b>50</b></button>
        <button data-choice="stress">${t("分半及 G11 筛选通过","Split + G11 screens")} <b>16</b></button>
      </div>
      <div class="reading">
        <aside class="index-column">
          <label class="mini-input">${s("search",18)}<input id="case-find" type="search" placeholder="${t("植物名、分支号或研究","Plant, clade ID or study")}" aria-label="${t("筛选分支","Filter branches")}" autocomplete="off"></label>
          <div class="index-count"></div><div class="index-list" id="case-index"></div>
        </aside>
        <article id="case-body"></article>
      </div>
    </section>`;
  }
  update(enter=false,lock=false) {
    const q=fold($("#case-find").value);
    const list=this.entries.filter(r=>{
      if (q && !r.terms.includes(q)) return false;
      if (this.grade==="all") return true;
      if (r.prior_genetic!=="1") return false;
      if (this.grade==="stress") return r.main==="supports" && r.halves==="supports" && this.g11.cases[r.node].locus_review==="1";
      return this.grade==="high" || r.main===this.grade;
    });
    if (lock && !list.includes(this.item)) {
      this.grade="all";
      $("#case-find").value="";
      this.update(true);
      filterNotice($("#case-body"));
      return;
    }
    if (!list.includes(this.item) && list.length) {this.item=list[0];this.chooseTrial();}
    $$("[data-choice]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.choice===this.grade));
    $(".index-count").textContent=list.length+t(" 个候选分支"," candidates");
    const area=$("#case-index"), before=area.scrollTop;
    area.innerHTML=list.map(r=>`<button class="index-item" data-case="${r.node}" aria-pressed="${r===this.item}">
      <span><i class="dot v-${r.main}"></i> <code>${r.node}</code> <small>${r.comparisons} ${t("项比较","tests")}</small></span>
      <b class="sci">${h(r.name)}</b>
    </button>`).join("");
    area.scrollTop=before;
    const active=$("[aria-pressed=true]",area);
    if (active && (enter || active.offsetTop-before<0 || active.offsetTop-before>area.clientHeight-active.clientHeight))
      area.scrollTop=active.offsetTop-60;
    if (!list.length) {
      replaceRoute("cases",{grade:this.grade,q:$("#case-find").value});
      document.title=t("无匹配分支","No matching clades")+" · TIBO";
      $("#case-body").innerHTML=`<p class="empty-note">${t("当前范围没有匹配分支。请选择“全部”或修改检索词。","No matches in this group. Choose All or edit the search.")}</p>`;
      return;
    }
    this.details();
    this.save();
  }
  save() {
    replaceRoute("cases",{id:this.item.node,test:this.trial.test,grade:this.grade,q:$("#case-find").value});
  }
  details() {
    const r=this.item, trial=this.trial;
    const yes=r.reason==="all_supported" || r.reason==="open_challenge";
    const view = yes?"working":"candidate";
    const g=this.g11.cases[r.node];
    const c=this.tests[r.node];
    document.title=r.node+" · "+t("争议分支","Conflict")+" · TIBO";
    const nTest=key=>c.filter(v=>v.verdict===key).length;
    const body=$("#case-body");
    const first = c.findIndex(v=>v===trial);
    body.innerHTML=`<div class="paper-head">
      <div class="index-meta"><span>G23　/　${r.node}</span>${ribbon(r.main)}${iconButton("copy","link",t("复制案例链接","Copy case link"))}</div>
      <h2 class="sci">${h(r.name)}</h2>
      <div class="small">${r.group.length} ${t("份取样","samples")}　·　<code>${r.id}</code></div>
      <p>${decision(r)} <a href="${treeLink(view,r.id)}">${yes?t("在工作树定位","Working tree"):t("看未筛选候选","View unfiltered candidate")} ${s("arrow",14)}</a></p>
      <div class="total-votes">${t("比较合计","All tests")}　${nTest("supports")} ${t("支持","support")}　${nTest("unresolved")+nTest("insufficient")} ${t("未分清","open")}　${nTest("counter")} ${t("反向","contrary")}</div>
    </div>
    <div class="paper-section">
      <div class="trial-title"><h3>${t("直接四叶检验","Direct quartet test")}</h3>
        <label><span>${first+1} / ${c.length}</span><select id="trial" aria-label="${t("选择对手与登记条件","Choose a published edge and registry")}">
        ${c.map((v,i)=>`<option value="${v.test}" ${v===trial?"selected":""}>${i+1}. ${policyName(v.policy)} · ${h(studyName(v.peer))} · ${v.branch} · ${verdictText(v.verdict)}</option>`).join("")}
        </select></label></div>
      <div class="index-meta"><a href="${treeLink(trial.peer,trial.branch)}">${h(studyName(trial.peer))} · ${trial.branch} ${s("arrow",14)}</a> ${ribbon(trial.verdict)}</div>
      <p class="method-note">${t("X 为两组共有，Z 只在候选组，Y 只在发表组，D 在两组之外。每区各取一份，比较三种分割。","X is shared, Z occurs only in the candidate and Y only in the published group. D is outside both. Each quartet draws one from every region.")}</p>
      <div class="quartets">${quartet("X","Z","Y","D",tagText("xz"),"xz")}
      ${quartet("X","Y","Z","D",tagText("xy"),"xy")}
      ${quartet("Y","Z","X","D",tagText("yz"),"yz")}</div>
      ${trial.reused?`<p class="notice">${t("这项比较与早先的原四侧检验使用完全相同的四区，逐位点计数也相同。判读时只计一次。","This test uses exactly the same four regions and counts as an earlier neighbourhood test. Count it only once.")}</p>`:""}
      ${this.members(trial)}
      ${stack("Kew 4.0",trial.left)}${stack(studyName(trial.peer),trial.right)}
      <table class="vote-table"><thead><tr><th>${t("位点等权","Loci equally weighted")}</th><th>Kew 4.0</th><th>${studyName(trial.peer)}</th></tr></thead><tbody>
      ${tags.map(k=>`<tr><td><i class="swatch fill-${k}"></i>${tagText(k)}</td>
        <td>${precise(trial.left[k])}</td><td>${precise(trial.right[k])}</td></tr>`).join("")}
      </tbody></table>
      <p class="method-note">${t("至少两个可测位点，且任删一个后仍严格过半才记稳健。未解组合留在分母中。面板可能共用数据，支持率只描述本次四叶检验。",
        "Robustness requires at least two loci and a strict majority after removing any one. Unresolved quartets remain in the denominator. Panels can share data.")}</p>
      <details class="plain-details"><summary>${t("本次比较的分半与投影记录","Split checks and projection")} ${s("down",16)}</summary>
      <p><code>${trial.test}</code> · ${policyName(trial.policy)}</p>
      <p>${t("投影相同的原枝","Original branches sharing this projection")} · ${h(trial.projected.split(",").join(" / "))}</p>
      ${[0,1].map(i=>`<p>${t("第 "+(i+1)+" 半","Half "+(i+1))} · Kew ${verdictText(trial.left["half"+i])} (${trial.left["n"+i]})　${studyName(trial.peer)} ${verdictText(trial.right["half"+i])} (${trial.right["n"+i]})</p>`).join("")}
      </details>
    </div>
    <div class="paper-section"><h3>${t("改动条件后","Sensitivity across all tests")}</h3>
      <dl class="checks">
      ${[["main",t("主分析","Main")],["raw_mask",t("不收缩，固定可见叶","Raw, fixed tips")],
        ["raw",t("不收缩，放开可见叶","Raw, all visible tips")],["halves",t("交替分半，各自复核","Alternating halves")],
        ["fixed_unit",t("固定三份见证 · 同单位","Fixed trio · units")],
        ["fixed_runs",t("固定三份见证 · 同运行","Fixed trio · runs")]].map(([key,label])=>
          `<div><dt>${label}</dt><dd>${key.startsWith("raw") && !c.some(v=>v.peer==="nuclear") ? t("无 Z24 比较","No Z24 tests"):ribbon(r[key])}</dd></div>`).join("")}
      </dl>
      <p class="method-note">${t("以上按候选分支汇总。不收缩处理仅改变 Z24，其余面板沿用主处理。不同条件可复用位点和取样，未测不支持任何一方。",
        "These clade-wide checks vary contractions for Z24 only. Other panels retain their main treatment. Loci and samples can be reused. Untested conditions support neither side.")}</p>
      <h3>G11 · ${t("另行重建","Separate fit")}</h3>
      <p>${this.g11Result(g,r)}</p>
      ${g.kew4?`<h3>Kew 4.0 · ${t("原树核对","Source tree")}</h3>
      <p>${g.kew4==="shared" ? t("在全部 20,475 个末端上，Kew 原树已有完全相同的后代集合。","This exact membership already occurs in the Kew tree across all 20,475 tips."):
        t("在全部 20,475 个末端上，与 Kew 原树的 "+g.kew4_rivals+" 个分支交叉。G23 的主检验对手不含 Kew 原树。",
          "Crosses "+g.kew4_rivals+" groups in Kew across all 20,475 tips. Kew itself was outside the G23 challenge panel.")}</p>
        ${g.node && g.same_neighbourhood!=="1"?`<p>${t("G11 找回的成员组相同，但相邻的四个取样区有变。","G11 recovered the membership with different adjacent regions.")}</p>`:""}`:""}
      ${c.some(a=>a.reused)?`<p>${t("全部比较中，和既往四区及计数相同的有 ","Tests identical to prior quartet counts and regions: ")}${c.filter(a=>a.reused).length} / ${c.length}${t(" 项。其他比较也可能复用材料与位点。"," . Other tests may still share materials or loci.")}</p>`:""}
      <div class="paper-links">${textLink(repo+"/tree/main/study/audits",t("核对表与方法","Independent checks"))}</div>
      <div class="paper-links"><a href="${link("review",{id:r.node})}">G25 · ${t("近邻复核","Recheck with neighbours")} ${s("arrow",14)}</a>${textLink(paper,t("G23 报告与原表","G23 data"))}
        ${textLink(repo+"/tree/main/study/g11",t("G11 稳健性","G11 stress test"))}</div>
    </div>`;
  }
  g11Result(g,r) {
    if (!g.node) return t("全量主解未找回相同取样集合。","The canonical full fit did not recover this membership.");
    const status={pass:t("通过","passes"),weak:t("检验未过","not robust"),
      incomplete:t("仅部分并列解保留","some ties only"),absent:t("该半集未找回","not recovered")};
    const pass=g.locus_review==="1";
    return `<code>${g.node}</code> · ${t("第一半","First half")} ${status[g.train0]} · ${t("第二半","Second half")} ${status[g.train1]}。
       ${pass?`<a href="${treeLink("g11loci",r.id)}">${t("通过 G11 位点复核","Passes G11 locus review")} ${s("arrow",14)}</a>`:
       t("未通过 G11 位点复核前的全部条件。","Did not pass the full set of G11 checks through locus review.")}
       ${pass ? (g.corroborating ? t("另有原四侧全处理同向支持。","All treatments agree in a supporting panel.") :
         t("此处仅未见跨处理一致反向，未取得原四侧全处理同向支持。","No consistent contrary vote. No panel supported the original neighbourhood across all treatments.")) : ""}
       ${t("此处只按完整后代集合核对，两个方案的材料登记和相邻分区可能不同。","Only exact descendant sets are matched. Registration and adjacent groups may differ.")}`;
  }
  members(trial) {
    const totals=["x","z","y"].map(k=>k.toUpperCase()+" "+count(trial[k].length)).join("　·　")+"　·　D "+count(trial.d);
    return `<details class="plain-details"><summary><span>${totals}</span>${s("down",16)}</summary>
      ${["x","z","y"].map(k=>`<h4>${k.toUpperCase()} · ${count(trial[k].length)}</h4><div class="member-list">
        ${trial[k].map(ord=>{
          const r=this.lib.ord.get(ord);
          return `<a href="${treeLink("working",r.id)}"><i>${h(r.name)}</i> <code>${r.sample}</code></a>`;
        }).join("")}</div>`).join("")}
      <p class="method-note">${t("D 为同一配对范围内除 X、Z、Y 之外的记录。完整清单可从投影输入和配对表取回。","D is the remainder of the matched universe. Use the study input and matching tables for complete membership.")}</p>
    </details>`;
  }
}

export async function render(lib,p,signal) {await new Cases().init(lib,p,signal);}
