import {$,$$,t,h,s,link,treeLink,repo,fold,copyLink,unavailable,replaceRoute,textLink} from "./lib.js";
import {ref, href, read} from "./journal.js";

const sections=()=>[
  [66,t("成员复查","Membership"),"members",[66,40,46,49,54,69,72,75]],
  [65,t("海生转变","Marine histories"),"marine",[65,68,71,74,77,80,83,86,89,92,95,98,101,104,107,110,62,29]],
  [61,t("冲突追踪","Conflicts"),"conflicts",[61,64,67,63,70,73,76,79,82,85,88,91,94,97,100,103,106]],
  [37,t("跨版取样","Matched samples"),"screen",[37,33,34,35,36,38,27,28,31,30]],
  ["tel",t("TEL 证据","TEL evidence"),"ledger",["tel"]],
  ["index",t("研究目录","All studies"),"index",["index"]]
];
const titles=()=>[
  [23,"交叉分组的四叶检验","Quartet tests of competing clades"],
  [24,"同材料上的 Kew 原树检验","Kew tree on matched material"],
  [25,"近邻检验与分歧","Challenges with nearest neighbours"],
  [26,"分支与补充材料的归属","Placing additional samples within clades"],
  [27,"蜡梅属的一对取样","Revisiting Chimonanthus samples"],
  [28,"18 棵历史树上的共同成员","Shared membership across 18 trees"],
  [29,"海生转变的多种历史","Alternative histories of marine transitions"],
  [30,"无患子科分歧涉及的取样","Samples behind Sapindaceae conflicts"],
  [31,"共同可见与各自可见","Shared and study-specific sampling windows"],
  [32,"替换两份泽泻目取样","Swapping two Maundia samples"],
  [33,"同一批取样能否重现旧版分歧","Testing earlier conflicts on matched samples"],
  [34,"同一四叶的改向","Direction changes on identical quartets"],
  [35,"禾本科的同材料复查","Rechecking grasses on matched samples"],
  [36,"四版核位点树上的相同四叶","Matched quartets across four releases"],
  [37,"早期核位点树能否反驳候选分支","Challenging clades with earlier gene trees"],
  [38,"切换两份 Hydrolea 的影响","Swapping Hydrolea samples"],
  [39,"泽泻目 301 个锚点的可选成员","Optional members around 301 Alismatales anchors"],
  [40,"整层相容与完整成员","Layer-wide compatibility and full membership"],
  [41,"更换一项研究的树","Replacing a study tree"],
  [42,"位置不确定对海生转变的影响","Placement uncertainty and marine transitions"],
  [43,"同一材料的相反要求","Opposed demands on the same sample"],
  [44,"相容要求下的完整成员","Compatible demands and membership"],
  [45,"改变最简转变的两条内枝","Two branches affecting minimum transitions"],
  [46,"新增组依赖哪些研究","Which studies determine membership"],
  [47,"逐次撤去单个编号","Single-marker removals"],
  [48,"冲突取舍与进入代价","Conflict choices and gain costs"],
  [49,"更换处理与撤号的交互","Treatment and marker interactions"],
  [50,"把已知锚点作为待测材料","Hiding known anchors"],
  [51,"Eminium 的未知值与假设值","Unknown and assumed values in Eminium"],
  [52,"投影根和叶布局","Projected roots and leaf placement"],
  [53,"重复出现的子侧差异","Recurring differences between child clades"],
  [54,"逐份撤参照对成员的影响","Membership after reference removal"],
  [55,"锚点留出检验的其他目标","Further targets for anchor holdouts"],
  [56,"六个处理能否共用同一棵树","Joint feasibility across six treatments"],
  [57,"撤去参照后的海生历史","Marine histories under reference removal"],
  [58,"海生性状分析的参照","References behind two marine trait analyses"],
  [59,"旧版相同四叶的差异","Differences among older quartet trees"],
  [60,"一份 Eminium 标本与两个附号","One Eminium voucher with two numbers"],
  [61,"改变观测范围能否消除冲突","Can a change in coverage remove conflicts?"],
  [62,"未解多叉与并列海生历史","Polytomies and tied marine histories"],
  [63,"旧版能复测哪道 Eminium 问题","Which Eminium comparison can be repeated?"],
  [64,"剩余冲突涉及的记录","Records behind residual conflicts"],
  [65,"质体树限制下的海生历史","Marine histories constrained by plastid trees"],
  [66,"撤研究与撤参照的交互","Joint study and reference withdrawals"],
  [67,"哪些纳入要求依赖单份参照","Inclusion demands sensitive to a reference"],
  [68,"川蔓藻与样本对应条件","Ruppia and matching rules"],
  [69,"三项研究分别撤参照","Study-specific reference withdrawals"],
  [70,"相同运行、编号和四叶的旧版复测","Older releases on matched runs, loci and leaves"],
  [71,"根态与海生转变代价的临界点","Root states and marine transition costs"],
  [72,"一并撤去同一小支的参照","Withholding all references in a small clade"],
  [73,"排除题和纳入题的旧版复测","Exclusion and inclusion in earlier releases"],
  [74,"撤去质体取样与代价区间","Withdrawing plastid matches across cost regimes"],
  [75,"固定可测编号再比较四叶比例","Recounting quartets on matched loci"],
  [76,"外侧取多远才算通过","How far out should we sample?"],
  [77,"从成员变化到海生历史","From membership changes to marine histories"],
  [79,"外侧样本量与层位置","Exterior sample counts and distance"],
  [80,"核对大叶藻材料的登记与采集证据","Voucher and collection evidence for Zostera marina"],
  [82,"同五叶上的纳入和排除","Inclusion and exclusion on the same five leaves"],
  [83,"不借用同名性状时的海生历史","Marine histories without name-based states"],
  [85,"联合证据不足时暂缓哪一侧","Deferring demands without joint support"],
  [86,"恢复同名性状能找回哪些历史","Restoring individual borrowed states"],
  [88,"按记录暂缓判读的附带影响","Consequences of deferring entire records"],
  [89,"两份 Posidonia 取样与性状来源","Two Posidonia samples and their trait sources"],
  [91,"哪些成员组合可以同时实现","Joint membership across 27 targets"],
  [92,"位置放宽后，哪些海生历史再次出现","Marine histories under different placements"],
  [94,"新增的可选位置之间有哪些限制","Constraints among newly optional positions"],
  [95,"换样前后的核树证据","Nuclear evidence for alternative samples"],
  [97,"整层有多少种相容的成员赋值","Counting compatible assignments across a layer"],
  [98,"换样分歧与弱边收缩","Sample swaps and weakly supported branches"],
  [100,"暂缓要求的数量与整层解数","Deferred demands and layer-wide counts"],
  [101,"相同四叶在旧版上是否同向","Matched quartet directions in earlier releases"],
  [103,"哪些位置取决于其他材料的归属","Dependence on other samples’ membership"],
  [104,"能否确认 BYQM 的组装输入","Tracing BYQM assembly inputs"],
  [106,"同组四份兰科材料的换样复查","Swapping four orchid samples within a group"],
  [107,"同步撤参照与两次进入海洋的代价","Paired withdrawals and the cost of two marine gains"],
  [110,"哪些树不允许最优两进","Trees that preclude two optimal gains"]
];
function index(p) {
  const available=sections().flatMap(v=>v[3]);
  const links={23:link("cases"),24:treeLink("g24work"),25:link("review"),27:treeLink("g27strict","i10-n40169"),
    28:treeLink("g28wholestrict","i10-n28663"),31:treeLink("g31nwork"),33:treeLink("g33strict","i10-n01423"),
    37:treeLink("g37work"),40:treeLink("g40wholestrict","i10-n09963")};
  return `<div class="j-directory"><div class="j-bar"><label class="mini-input">${s("search",18)}
      <input type="search" id="study-search" value="${h(p.q)}" placeholder="${t("研究编号、关键词或学名","Study, keyword or name")}" aria-label="${t("筛选研究","Filter studies")}"></label>
      <span id="study-count" role="status"></span>${textLink(repo+"/releases",t("版本与下载","Releases"))}</div>
    <ol class="study-list">${titles().reverse().map(([id,zh,en])=>`<li data-query="${h(fold("g"+id+" "+zh+" "+en))}"><span>G${id}</span>
      <h2>${available.includes(id)?href(ref(id),t(zh,en)):read(id,t(zh,en))}</h2>
      <div>${links[id]?href(links[id],t("查看树与案例","Trees and cases")):""}
        ${read(id,t("研究与复算","Report and data"))}</div></li>`).join("")}</ol></div>`;
}
function bindIndex(p) {
  const input=$("#study-search");
  input.oninput=()=>{
    const q=fold(input.value.trim());
    let n=0;
    for (const el of $$(".study-list li")) {
      el.hidden=!el.dataset.query.includes(q);
      if (!el.hidden) n++;
    }
    $("#study-count").textContent=t(n+" 项研究",n+" studies");
    replaceRoute("research",{study:"index",q:input.value.trim()});
  };
  input.oninput();
}

export async function studyModule(study) {
  study=String(study);
  const section=sections().find(v=>v[3].map(String).includes(study));
  if (!section) throw new Error("Unknown study");
  const key=section[2];
  const moduleKey=["72","75"].includes(study)?"clades":
    ["88","91","94","97","100","103","106"].includes(study)?"plans":
    ["95","98","101","104","107","110"].includes(study)?"samples":key;
  return moduleKey==="index"?null:await import("./journal-"+moduleKey+".js");
}

export async function render(lib,p,signal) {
  const pages=sections();
  const study=p.study || (p.node?"37":"66");
  const section=pages.find(v=>v[3].map(String).includes(study));
  if (!section) return unavailable("research",study,{study:"index"});
  const [,title,key]=section;
  const heading=t("研究索引","Research index");
  document.title=title+" · "+heading+" · TIBO";
  const mod=await studyModule(study);
  if (signal.aborted) return;
  const main=$("#main");
  main.innerHTML=`<section class="shell journal">
    <div class="intro-row"><div class="head-left"><h1>${heading}</h1>
      <p class="scope">${t("沿分支号回查材料、推断条件与未解问题。","Trace clades to samples, assumptions and open questions.")}</p></div>
      <button class="btn" id="study-copy">${s("link",16)} ${t("复制链接","Copy link")}</button></div>
    <nav class="j-nav" aria-label="${heading}">${pages.map(([id,caption,name])=>
      `<a href="${h(ref(id))}"${key===name?' aria-current="page"':""}>${caption}</a>`).join("")}</nav>
    <div id="study-body" aria-live="polite"></div></section>`;
  $("#study-copy").onclick=()=>copyLink();
  const body=$("#study-body");
  let seq=0;
  async function draw(next,focus="") {
    const token=++seq;
    body.setAttribute("aria-busy","true");
    try {
      const html=mod?await mod.content(lib,next):index(next);
      if (signal.aborted || token!==seq) return;
      p=next;
      body.innerHTML=html;
      body.removeAttribute("aria-busy");
      replaceRoute("research",p);
      if (!mod) bindIndex(p);
      else if (mod.bind) await mod.bind(lib,p,body,change);
      if (focus) {
        const inputs=$$("[data-param]",body).filter(el=>el.dataset.param===focus);
        const mark=inputs.find(el=>el.getAttribute("aria-pressed")==="true") || inputs[0];
        mark?.focus({preventScroll:true});
      }
    } catch(err) {
      if (signal.aborted || token!==seq) return;
      if (err.record!=null) return unavailable("research",err.record,{study:section[0]});
      if (!focus) throw err;
      body.removeAttribute("aria-busy");
      const notice=document.createElement("p");
      notice.className="j-note";notice.role="alert";
      notice.textContent=t("读取失败，请重试。","Could not load this selection. Please retry.")+" "+err.message;
      body.prepend(notice);
    }
  }
  function change(el) {
    const k=el.dataset.param;
    const next={...p,[k]:el.value};
    delete next.lang;
    for (const a of mod.clear?.(k,next) || []) delete next[a];
    draw(next,k);
  }
  body.onchange=ev=>{if(ev.target.matches("select[data-param]")) change(ev.target);};
  body.onclick=ev=>{const el=ev.target.closest("button[data-param]"); if (el) change(el);};
  delete p.lang;
  await draw({...p,study});
}
