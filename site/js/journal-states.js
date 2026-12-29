import {t,h,textLink} from "./lib.js";
import {heading,choose,tabs,table,bar,metric,note,rec,sourceList,fmt,pick,material} from "./journal.js";

const ena=id=>textLink("https://www.ebi.ac.uk/ena/browser/view/"+id,id);
function identity(lib,d,p) {
  const studies=["Zuntini 2024","Chen 2022","Kew 4.0"];
  const record=pick(p.record,d.records.map(r=>r.record));
  const i=d.records.findIndex(r=>r.record===record), x=d.records[i];
  const evidence=[
    t("K 的采集号 98/3 与 VS98/3 可以通过同一运行核对。Kew DNA Bank 4968 及法国采地来自补表。未查到可直接判为海草的样本注记。",
      "The same run links collection numbers 98/3 and VS98/3 at K. The supplement lists Kew DNA Bank 4968 and France. No direct seagrass designation was found for this sample."),
    t("作者补表给出这份取样的生活型，来源列指向 Phytozome v2.2。没有找到把它连到法国取样的共同运行号。",
      "The authors give a life form for this entry and cite Phytozome v2.2. No shared run identifier links it to the French sample."),
    t("这份组装的登记样本来自芬兰，与法国取样来源不符。登记表未提供采集号。不能仅按版本号判定它和 Chen 是不是同一份材料。",
      "The assembly sample is from Finland, unlike the French sample. The register lacks a voucher number. Version labels cannot establish whether Chen used this material.")
  ];
  const links=[
    textLink("https://doi.org/10.5281/zenodo.10778207","Z24")+" → "+["ERR4180097","ERX4143521","ERS4591070"].map(ena).join(" → ")+" = "+ena("SAMEA6863493"),
    textLink("https://doi.org/10.1093/molbev/msac079","Chen 2022 · S1"),
    ena("GCA_001185155.1")+" → "+ena("SAMN00991190")
  ];
  return `${heading("G80",t("三个同名记录，哪一份有生活型依据？","Which of three same-name records carries a life-form label?"))}
    <p>${t("大叶藻的物种说明不能替代具体取样记录。选择材料，沿原表核对取样号和状态来源。","A species account for Zostera marina cannot stand in for a sample record. Select a material to trace the identifiers and source of its state.")}</p>
    ${bar(choose("record",t("材料","Material"),d.records.map((r,j)=>[r.record,studies[j]+" · "+r.record]),record))}
    <section class="j-feature">
      <div class="j-kicker">${material(lib,x.record)} · ${h(x.unit)}</div>
      <dl class="j-metrics">${metric(t("样本","Sample"),x.sample)}${metric(t("含表头行号","Row including header"),x.row)}
        ${metric(t("编码对应","State link"),x.match==="author_sample"?t("作者取样","Author sample"):t("同名转用","Name transfer"))}${metric(t("供值记录","Donor"),x.donor)}</dl>
      <p>${evidence[i]}</p><p>${links[i]}</p>
    </section>
    <h3>${t("Kew 各版的同名候选","Name matches across Kew releases")}</h3>
    ${table([t("版本","Version"),t("序列表行","Sequence row"),t("标本表行","Specimen row"),t("来源号","Source ID")],d.registers.map(r=>[h(r.version),r.sequence_row,r.specimen_row,ena(r.source)]))}
    ${note(t("前三版重复同一运行。两表按学名定位，采集号再与运行交叉核对。没有可用的实体标本条码。","The first three releases repeat a run. Names locate candidates in both tables. Collection numbers are checked against the run. No usable specimen barcode was found."))}
    <p>${textLink("https://www.gbif.org/occurrence/4527476640","GBIF 4527476640")} ${t("是同研究的材料引证。另一份法国馆藏缺可匹配的采集号。","is a citation from the same study. A second French record lacks a matching collection number.")} ${textLink("https://www.gbif.org/occurrence/2428981450","GBIF 2428981450")}</p>
    ${note(t("本次 Kew DNA Bank 入口不可用，尚不能核实库内详情。采地也不足以直接判定海草生活型。","The Kew DNA Bank search was unavailable. Its full record remains unchecked. A locality alone does not establish the seagrass life form."))}
    ${rec(83,t("撤去同名赋值后再看","Remove name transfers"))}　${rec(77,t("回查严格层","Revisit the strict layer"),{node:"i10-n09963"})}
    ${sourceList([77,80,83],[d])}`;
}

function share(value,total) {
  const n=BigInt(value),d=BigInt(total);
  const v=(n*10000n+d/2n)/d;
  return n>0n&&v===0n?"&lt;0.01%":v===10000n&&n!==d?"&gt;99.99%":(Number(v)/100).toFixed(2)+"%";
}
const exact=(title,count)=>`<details><summary>${title}</summary><code class="j-number">${count}</code></details>`;
function compare(lib,d,p) {
  const policies=[["no_same_name",t("去同名转用","Drop same-name transfers")],["direct",t("直接对应","Direct matches")],["native",t("原码","Original")]];
  const policy=pick(p.policy,policies.map(v=>v[0])), native=policy==="native";
  const terminal=pick(p.terminal,native?["1"]:["?","0","1"]);
  const profile=pick(p.profile,["d4","d5"],"d5");
  const c=d.census.find(r=>r.policy===policy);
  const r=d.comparisons.find(v=>v.policy===policy&&v.terminal===terminal);
  const f=d.preferences.find(v=>v.policy===policy&&v.profile===profile);
  const select=v=>v.policy===policy&&v.terminal===terminal;
  const old=new Set(d.spectrum.filter(v=>select(v)&&v.profile==="d4").map(v=>v.optima));
  const active=d.spectrum.filter(v=>select(v)&&v.profile===profile);
  const total=active.reduce((s,v)=>s+BigInt(v.count),0n);
  return `${heading("G83",t("撤掉同名赋值后，树能判定这一端吗？","Can trees determine this terminal after name transfers are removed?"))}
    <p>${material(lib,"tbm000134")} · ${t("狭义 1 指海草生活型。耐盐、沉水和采集地都不够。固定严格层、根 0、进退等代价，其他缺测保持未知。","State 1 means a seagrass life form. Salt tolerance, submergence and locality are insufficient. Strict layer, root 0, equal costs. Other missing states remain unknown.")}</p>
    ${bar(tabs("policy",t("编码口径","Coding"),policies,policy))}
    ${note(t("先筛记录再聚合。去同名转用仍保留名称条件判读。直接对应只认作者取样和同运行，不保证有实地观测。","Filter records before grouping. Dropping same-name transfers keeps conditional name rules. Direct matches retain author samples and shared runs, without guaranteeing field observations."))}
    <p>${t("设定端点前","Before fixing the tip")} · ${c.records} ${t("条有值记录","coded records")} · 362 ${t("单位","units")} · 0 × ${c.zero} · 1 × ${c.one} · ? × ${c.unknown}</p>
    ${native?note(t("原码按同名借用 1。","Original coding borrows 1 by name.")):bar(tabs("terminal",t("目标端点","Focal tip"),[["?",t("未知","Unknown")],["0",t("假设 0","Force 0")],["1",t("假设 1","Force 1")]],terminal))}
    <section class="j-feature"><dl class="j-metrics">${metric(t("原面板 d4","Original d4"),r.d4,t("类","sets"))}${metric(t("撤 Z24 要求 d5","Drop Z24 constraints d5"),r.d5,t("类","sets"))}
    ${metric(t("d5 新增","New in d5"),r.extra)}${metric(t("其中属原新增 23 类","Of these, also new in G77"),r.original_extra)}</dl>
    <p>${t("同一棵树的全部并列最优向量合成一类。原新增 23 类中已有","A class comprises all tied optimum vectors on a tree. Of the original 23 additions,")} ${r.original_d4} ${t("类在当前 d4 出现。","already occur in this d4.")}</p></section>
    ${bar(tabs("profile",t("查看树数","Tree counts"),[["d4",t("原面板 d4","Original d4")],["d5",t("撤 Z24 要求 d5","Drop Z24 constraints d5")]],profile))}
    ${exact(t("去重二叉树总数","Total distinct binary trees"),total)}
    ${f?`<h3>${t("另把该端留为未知时","Separate check with the tip unknown")}</h3>
    ${note(t("此处固定未知，不随上方强置选项改变。树数比不是实测状态的概率。展开比例查看精确树数。","This comparison always leaves the tip unknown, regardless of the forced state above. Tree shares are not state probabilities. Expand for exact counts."))}
    ${table([t("达到最优的端点","Optimal terminal states"),t("树数占比","Tree share")],["only0","only1","either"].map((k,i)=>[[t("仅 0","Only 0"),t("仅 1","Only 1"),t("两端同优","Either")][i],exact(share(f[k],total),f[k])]))}`:""}
    <h3>${profile} · ${t("所选条件下的完整并列解","All optimum sets for this selection")} · ${terminal}</h3>
    ${note(t("三元组依次为根、进、退。斜杠隔开同一棵树的并列解。星号表示相对当前 d4 新增。点击比例可查精确树数。","Triples give root, gains and exits. Slashes separate ties on one tree. A star marks additions relative to this d4. Expand a share for exact counts."))}
    ${table([t("代价","Cost"),t("并列向量","Tied optima"),t("树数占比","Tree share")],active.map(v=>[fmt(v.score),h(v.optima.replaceAll("|"," / "))+(old.has(v.optima)?"":" *"),exact(share(v.count,total),v.count)]))}
    ${rec(86,t("检验缺失的同优集","Test the missing set"))}　${rec(80,t("核查取样","Trace material"))}　${rec(77,t("回查联合撤除","Review joint withdrawals"),{node:"i10-n09963"})}
    ${sourceList([77,80,83],[d])}`;
}
export const states=(lib,d,p)=>["89","92"].includes(p.study)?donors(lib,d,p):p.study==="80"?identity(lib,d,p):p.study==="86"?recover(lib,d,p):compare(lib,d,p);

function recover(lib,d,p) {
  const policy=pick(p.policy,["no_same_name","direct"]);
  const rows=d.changes.filter(v=>v.policy===policy);
  const choices=d.candidates.filter(c=>rows.some(v=>v.unit===c.unit));
  const label=c=>c.records.split(",").map(id=>(lib.records.get(id)?.name||"")+" · "+id).join(" / ");
  choices.sort((a,b)=>label(a).localeCompare(label(b),"en"));
  const unit=pick(p.unit,choices.map(c=>c.unit),"tbu5e59939b3b621540a4e7");
  const x=choices.find(c=>c.unit===unit);
  const trial=rows.filter(r=>r.unit===unit);
  const actions={restore:t("恢复原值","Restore"),reverse:t("设为相反值","Reverse"),mask_native:t("从原码遮去","Mask in original")};
  const yn=v=>v==="1"?t("是","Yes"):t("否","No");
  const hits=key=>rows.filter(r=>r.action===key&&r.hit==="1").length;
  return `${heading("G86",t("缺少的那一类，能靠一个单位补齐吗？","Can one unit restore the missing class?"))}
    <p>${t("固定严格层、根 0、进退等代价，先假设 tbm000134 为海草。将原面板 d4 与撤去 Z24 要求的 d5 对照。目标是以下三组向量恰好构成一棵树的全部最优解，只在 d5 出现才算命中。","Fix the strict layer, root 0 and equal costs. Assume tbm000134 is a seagrass. Compare d4 with d5, where Z24 constraints are withdrawn. A hit requires exactly these three optima on a tree, with this class present only in d5.")}</p>
    <p><b>(0, 2, 4)　(0, 3, 3)　(0, 5, 1)</b> · ${t("根、进、退","Root, gains, exits")}</p>
    ${bar(tabs("policy",t("编码口径","Coding"),[["no_same_name",t("去同名转用","Drop same-name transfers")],["direct",t("直接对应","Direct matches")]],policy))}
    <section class="j-feature"><dl class="j-metrics">${metric(t("候选单位","Candidate units"),choices.length)}${metric(t("恢复命中","Restore hits"),hits("restore"))}${metric(t("反向命中","Reversal hits"),hits("reverse"))}</dl>
    <p>${policy==="direct"?t("没有一个候选按原值单独恢复能补齐目标。反向对照却有四项能恢复两域全部类别，因此不能据此反推材料状态。","No single restored state brings back the target. Four opposite states recover every class in both domains, so matching classes cannot establish a sample’s state."):t("只有 Posidonia australis 和 P. oceanica 分别恢复时可以命中。它们同在 i10-n00092，交换标签得到相同计数。两者都未恢复原码的逐类树数。","Only Posidonia australis and P. oceanica hit on individual restoration. Both are anchored at i10-n00092. Swapping their labels yields identical counts. Neither restores the original counts by class.")}</p></section>
    ${bar(choose("unit",t("逐一检验","Test one unit"),choices.map(c=>[c.unit,label(c)]),unit))}
    <p>${h(x.unit)} · ${x.records.split(",").map(id=>material(lib,id)).join(" / ")}</p>
    <p>${t("对应方式与供值记录","Match and donor")} · ${x.methods.split(",").map((k,i)=>h(k)+" · "+h(x.donors.split(",")[i])).join(" / ")}</p>
    ${table([t("动作","Action"),"d4","d5",t("新增","Added"),t("含原新增","Shared additions"),t("命中","Hit"),t("两域类别复原","Both sets match"),t("树数也复原","Counts match")],trial.map(r=>[actions[r.action],r.d4,r.d5,r.added,r.common,yn(r.hit),yn(r.exact_sets),yn(r.exact_counts)]))}
    ${note(t("类别按完整同优集合计。含原新增指与 G77 原新增 23 类的交集。只有命中单位才另从完整原码遮去该项。供值记录为短横线表示用的是名称条件判读。","Classes are complete sets of tied optima. Shared additions overlap the 23 original G77 additions. Only units with hits are also masked in the original coding. A dash denotes a conditional name rule."))}
    <h3>${t("目标类的去重树数","Distinct trees in the target class")}</h3>
    ${trial.map(r=>["d4","d5"].map(tag=>exact(actions[r.action]+" · "+tag,r["target_"+tag])).join("")).join("")}
    ${rec(89,t("核查供值材料","Trace donors"))}　${rec(83,t("回查端点假设","Check the tip assumption"),{policy,terminal:"1"})}
    ${sourceList([77,83,86],[d])}`;
}

function donors(lib,d,p) {
  const record=pick(p.record,d.links.map(r=>r.record));
  const link=d.links.find(v=>v.record===record);
  const tissue=d.links.filter(v=>v.sample===link.sample);
  const anchor=d.links.find(v=>v.role==="anchor"&&(v.record===record||v.donor===tissue.find(x=>x.role==="donor")?.record));
  const donor=d.links.find(v=>v.record===anchor.donor);
  const roles={anchor:t("受值锚点","Receiving anchor"),donor:t("供值材料","Donor"),shared:t("同运行","Shared run"),alias:t("样本号对应","Sample match")};
  const evidence=`${heading("G89",t("四个样本登记，哪些材料传递了性状？","Four sample registrations. Where did each label come from?"))}
    ${bar(choose("record",t("取样记录","Record"),d.links.map(v=>[v.record,(lib.records.get(v.record)?.name||"")+" · "+v.record+" · "+roles[v.role]]),record))}
    <section class="j-feature"><p>${material(lib,record)} · ${h(link.unit)}</p>
    <p>${[...new Set([link.source,link.experiment,link.alias,link.sample].filter(Boolean))].map(ena).join(" → ")}</p>
    <p>${t("同一样本登记","Same sample registration")} · ${tissue.map(x=>h(x.record)).join(" / ")}</p>
    <p>${t("同名赋值方向","Name transfer")} · ${material(lib,donor.record)} → ${material(lib,anchor.record)}</p>
    ${note(anchor.record==="tbm014956"?t("供值样本在 2017 年已公开，受值样本到 2020 年才采集。三条同样本记录只对应一个供值单位。OneKP 没有性状矩阵。","The donor sample was public in 2017. The receiving sample was collected in 2020. Three records share one donor unit. OneKP lacks a trait matrix."):t("供值样本登记在法国，受值组装的样本登记在意大利。两份记录不能按同名认作同份材料。","The donor sample is registered in France. The sample for the receiving assembly is from Italy. A shared name cannot establish sample identity."))}
    </section>`;
  const panels=d.domains.map(r=>[r.domain,r.g77==="1"?"G77 · "+r.background:r.domain==="d4-080.092"?t("G69 · 同时撤参照","G69 · Both references withdrawn"):t("手工对照 · ","Manual · ")+r.background+" · "+r.owners.split(",").map(v=>v.slice(-5)).join(" / ")]);
  const domain=pick(p.domain,panels.map(v=>v[0]),"d4-080.092");
  const scenarios=d.donors.filter(v=>v.domain===domain);
  const key=x=>[x.policy,x.terminal,x.restore].join(".");
  const titles={native:t("原码","Original"),no_same_name:t("去同名","Drop name transfers"),direct:t("直接对应","Direct matches")};
  const opts=scenarios.map(v=>[key(v),v.policy==="native"?titles.native:titles[v.policy]+" · 134 "+(v.terminal==="?"?t("未知","unknown"):t("假设 1","forced 1"))+" · "+v.restore]);
  const scenario=pick(p.scenario,opts.map(v=>v[0]));
  const x=scenarios.find(v=>key(v)===scenario);
  const selected=d.domains.find(v=>v.domain===domain);
  const actual=d.cases.some(v=>v.domain===domain);
  const test=`${heading("G92",t("供值单位能挂在哪里？","Where can the donor units attach?"))}
    <p>${t("G69 撤的是参照作用。两份供值单位同块移动，受值锚点仍留在 00092。撤 Z24 的 tbm014955 角色，同时撤 Chen 的 tbm014950 或 tbm014955 角色，才允许 32 或 34 个成员。单撤仍是 34。","G69 withdraws reference roles. Both donor units move as a block. Receiving anchors stay at 00092. Withdrawing tbm014955 in Z24 together with tbm014950 or tbm014955 in Chen permits 32 or 34 members. Either withdrawal alone leaves 34.")}</p>
    <p>${t("原码下，两种放宽均从 18 类增至 41 类。共有 33 类，各有 8 类独有。去同名、三个端点都未知时，G69 仍出现目标同优集，G77 d5 没有。","With original states, both relaxations increase 18 classes to 41. They share 33 classes, leaving eight exclusive to each. After dropping name transfers with all three tips unknown, G69 still allows the target set. G77 d5 does not.")}</p>
    ${bar(choose("domain",t("位置域","Placement domain"),panels,domain),choose("scenario",t("编码条件","Coding"),opts,scenario))}
    ${note(t("134 指 tbm000134。末两位依次对应 tbm014956 与 tbm014957。1 是补回借值，0 是仍未知。原码三者均借值。","134 means tbm000134. The two final digits denote tbm014956 and tbm014957. A 1 restores a borrowed label. A 0 leaves it unknown. Original coding borrows all three."))}
    <section class="j-feature"><div class="j-kicker">${actual?"G69":selected.g77==="1"?"G77":t("手工改变供值块","Manual change to the donor block")} · ${h(selected.owners.replaceAll(","," / "))}</div>
    <dl class="j-metrics">${metric(t("同优集","Optimum sets"),x.classes)}${metric(t("相对 d4 新增","Added vs d4"),x.added)}${metric(t("相对 d4 失去","Lost vs d4"),x.lost)}${metric(t("新增中属原 23 类","Also among the original 23"),x.overlap)}</dl>
    <p>${t("目标同优集","Target set")} (0,2,4) / (0,3,3) / (0,5,1) · <b>${x.target==="0"?t("未出现","Absent"):t("出现","Present")}</b></p>
    ${exact(t("出现目标的树数","Trees with the target"),x.target)}${exact(t("去重树总数","All distinct trees"),x.total)}</section>
    ${note(t("固定严格层、根 0、等代价。新增和失去都与相同编码下的 d4 比。手工对照仅改所列背景的供值块，不能视作研究撤除的真实投影。树数不是概率。","Strict layer, root 0, equal costs. Additions and losses compare with d4 under the same coding. Manual controls change only the donor block on the named background. They are not actual projections of study withdrawals. Tree counts are not probabilities."))}
    ${table([t("同编码比较","Same coding"),t("同优集","Sets"),t("目标树占比","Target share")],d.donors.filter(v=>key(v)===scenario&&["d4-092","d4-080.092","d5-092.101"].includes(v.domain)).map(v=>[v.domain==="d4-092"?"G77 d4 / G69":v.domain==="d4-080.092"?t("G69 同时撤参照","G69 paired withdrawal"):"G77 d5",v.classes,share(v.target,v.total)]))}
    ${rec(86,t("回查缺失同优集","Review the missing set"))}　${rec(77,t("对照 G77","Compare G77"),{node:"i10-n09963"})}`;
  return (p.study==="89"?evidence+test:test+evidence)+sourceList([69,77,83,86,89,92],[d]);
}
