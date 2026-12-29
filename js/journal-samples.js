import {file,h,t,textLink} from "./lib.js";
import {bar,choose,e,heading,href,material,metric,note,pick,rec,ref,sourceList,table,tabs} from "./journal.js";

const modes=["base","change_L","change_e","both"];
const labels=()=>[t("原取样","Original"),t("换 L","Swap L"),t("换 e","Swap e"),t("两者都换","Swap both")];
const halves=()=>[t("全体","All"),t("偶半","Even"),t("奇半","Odd")];
const parts=["all","even","odd"];
const labelPart=k=>halves()[parts.indexOf(k)];
const arms=()=>["L","R","e",t("姐妹侧","Sister")];
const yn=x=>x?t("是","Yes"):t("否","No");
const ena=id=>id?textLink("https://www.ebi.ac.uk/ena/browser/view/"+id,id):"—";
const missing=()=>t("无票","No vote");
const keyName=()=>t("核编号","Nuclear locus");

const modeTabs=v=>tabs("mode",t("换样","Swap"),modes.map((x,i)=>[x,labels()[i]]),v);
const sections=()=>[["95",t("换样","Swaps")],["98",t("边标签","Edge labels")],["101",t("跨版四叶","Matched quartets")],["104",t("来源代码","Source codes")],["107",t("代价区间","Cost intervals")],["110",t("同树反例","Shared counterexamples")]];
export const clear=k=>["mode","root","policy","case"].includes(k)?["window"]:[];
const refKey=()=>note(t("四叶依次取 L、R、e 与姐妹侧。A、B、C 依次表示 L 与 R、e、姐妹侧同对。U 是未解，计入分母。缺一端就没有票。","Quartets use L, R, e and a sister tip. A, B and C pair L with R, e and the sister respectively. U is unresolved and stays in the denominator. A missing tip gives no vote."));
const info=(...values)=>'<dl class="j-metrics">'+values.join("")+'</dl>';
const pct=x=>(100*Number(x)).toFixed(3)+"%";
function grades(rows) {
  return table([t("分组","Group"),t("编号数","Loci"),t("C 均值","Mean C"),t("撤一最低 C","Lowest C after one omission"),t("所撤编号","Omitted locus"),t("方向","Vote")],
    rows.map(r=>[(r.version?r.version+" · ":"")+labelPart(r.half||r.part),r.n,pct(r.mean_C),pct(r.min_C),e(r.withdraw_C),e(r.vote)]));
}
function refs(all,p,selected){
  const d=all[95],id=pick(p.k3,d.references.map(r=>r.k3),selected);
  const r=d.references.find(x=>x.k3===id), m=d.materials.find(x=>x.k3===id);
  const extra=id==="2825"?d.materials.find(x=>!x.k3):null;
  const list=all[101].references.filter(x=>x.k3===id);
  return heading("Kew",t("按 3.0 端号查登记","Look up a 3.0 tip"))+
    bar(choose("k3",t("端号与来源","Tip and source"),d.references.map(x=>[x.k3,[x.arm,x.k3,x.source].join(" · ")]),id))+
    table([t("3.0 端号","3.0 tip"),"G10","Z24","Chen",...list.map(x=>"Kew "+x.version)],[[id,e(r.g10),e(r.z24),e(r.chen),...list.map(x=>e(x.row))]])+
    note(t("G10、Z24、Chen 列为对应端号，末四列为各版登记行号。空白表示未建立对应。","G10, Z24 and Chen show matched tips. The last four columns give release row numbers. A dash indicates no established match."))+
    (m?table([t("运行","Run"),t("实验","Experiment"),t("样本","Sample"),t("采集日期","Collection date"),t("凭证","Voucher")], [m,...(extra?[extra]:[])].map(x=>[ena(x.run),ena(x.experiment),ena(x.sample),e(x.date),x.voucher==="no voucher"?t("注明无凭证","No voucher stated"):e(x.voucher)]))+
      (extra?note(t("第二行为 Chen 同名取样。未核实共同凭证。","The second row is a same-name Chen sample. No shared voucher was confirmed.")):""):
      id==="8086"?rec(104,t("核查 BYQM","Check BYQM")):note(t("本表没有该端的另行凭证核查。","No separate voucher check for this tip in this table.")));
}
function swaps(all,p){
  const d=all[95],batch=pick(p.batch,["full","without_chen_links"]),mode=pick(p.mode,modes),scope=pick(p.scope,["joint","own"]);
  const loci=d.ledger.filter(r=>r.batch===batch&&r.mode===mode);
  const locus=pick(p.locus,loci.map(r=>r.locus),"6544");
  const r=loci.find(x=>x.locus===locus), rows=d.ledger.filter(v=>v.batch===batch&&v.locus===locus);
  const sets=d.patterns.filter(x=>x.batch===batch&&x.locus===locus);
  const counts=x=>[x.nL,x.nR,x.ne,x.nC];
  return heading("G95",t("换一份取样，四叶方向会变吗","Does a sample swap change a quartet?"))+
    note(t("Kew 3.0 共同 53 号的 1,241 对参照中，换 Posidonia 改变 83 对，换 Maundia 改变 0 对。R 与姐妹侧的 13 份运行均与 Z24 重合。各对共用树和材料，不能作为独立重复。","Across 53 common Kew 3.0 loci, swapping Posidonia changes 83 of 1,241 reference pairs. Swapping Maundia changes none. All 13 R and sister runs overlap Z24. These quartets share trees and samples."))+
    bar(tabs("batch",t("参照","References"),[["full",t("全参照","All")],["without_chen_links",t("R 和姐妹侧去 Chen 联系","Exclude Chen links on R and sister")]],batch),modeTabs(mode),tabs("scope",t("汇总范围","Summary scope"),[["joint",t("四种共同","Shared across swaps")],["own",t("各自可测","Available per swap")]],scope))+
    note(t("L 为 Maundia 6174 或 6175，e 为 Posidonia 8086 或 8085，先列原取样。每号等权，按原顺序从 0 交替分半。方向须在任撤一号后仍严格过半。","L is Maundia 6174 or 6175 and e is Posidonia 8086 or 8085, originals first. Loci have equal weight and alternate from position 0. A vote requires a strict majority after any one locus is dropped."))+
    grades(d.details.filter(v=>v.batch===batch&&v.scope===scope&&v.mode===mode))+
    bar(choose("locus",keyName(),loci.map(x=>[x.locus,x.position==="-1"?t("总树","Species tree"):x.locus]),locus))+
    note(r.position==="-1"?t("总树不计入汇总。","The species tree is excluded from summaries."):t("所选编号计入上方汇总","Included in the summary above")+" · "+yn(scope==="joint"?r.joint==="1":counts(r).every(Number)))+
    table([t("模式","Mode"),...arms(),"A","B","C","U"],rows.map(x=>[(x.mode===mode?"● ":"")+labels()[modes.indexOf(x.mode)],...counts(x),...(counts(x).every(Number)?[x.A,x.B,x.C,x.U]:[missing(),"—","—","—"])]))+
    refKey()+note(t("四臂列是实见端数。下列模式按上表四行顺序逐对合并。","Arm columns count observed tips. Patterns follow the four rows above for each reference pair."))+
    (sets.length?table([t("模式","Pattern"),t("参照对","Pairs")],sets.map(v=>[v.pattern,v.count])):"")+
    (all[98].paths.some(v=>v.locus===locus)?rec(98,t("全参照逐对核对","Check all reference pairs"),{locus,mode}):"")+
    refs(all,p,mode==="change_e"||mode==="both"?"8085":"8086");
}
function edges(all,p) {
  const d=all[98],locus=pick(p.locus,d.paths.map(x=>x.locus),"6544"),mode=pick(p.mode,modes);
  const path=d.paths.find(x=>x.locus===locus),qs=d.quartets.filter(x=>x.locus===locus);
  const cells=d.thresholds.filter(x=>x.mode===mode);
  const cell=pick(p.window,cells.map(x=>x.hi_closed),cells.filter(x=>x.pass_C==="1").at(-1).hi_closed);
  const c=cells.find(x=>x.hi_closed===cell);
  return heading("G98",t("换样分歧能保留到哪个边标签","How far do the swap differences persist?"))+
    note(t("四个分歧编号都不能只撤一个参照、保留可测性又消除全部分歧。阈值 0.990 时仍有 10 对保留四种判读，均来自 6544。这里没有重新估树。","No discordant locus loses every difference after dropping one reference while remaining testable. At 0.990, ten discordant pairs retain all four calls, all at locus 6544. Trees were held fixed."))+
    note(t("只看 53 个共同核编号。L 从 Maundia 6174 换到 6175，e 从 Posidonia 8086 换到 8085。","Only the 53 shared nuclear loci enter. Swap L from Maundia 6174 to 6175 and e from Posidonia 8086 to 8085."))+
    bar(choose("locus",keyName(),d.paths.map(x=>[x.locus,x.locus+" · "+x.changed+"/"+x.pairs]),locus))+
    info(metric(t("分歧对","Discordant"),path.changed+" / "+path.pairs),metric(t("挂点数","Attachments"),path.attachments),metric(t("两份 e 独占一支","Exclusive e split"),yn(path.isolated==="1")),metric(t("投影后独占","Exclusive after pruning"),yn(path.projected_pair==="1")))+
    note(t("从 8086 沿两份 e 间路径到各端挂点前经过的有效内边数","Internal splits from 8086 to each attachment along the e path")+" · "+h(path.rank.replaceAll(",",", ")))+
    refKey()+note(t("每格为方向、分辨内边数、最高标签。末列是原有分歧同时保留四向判读的最高阈值，等号保留。收缩后丢失分辨力记 U。","Cells show direction, informative edges and highest label. The last column gives the inclusive threshold retaining all four calls for an original difference. Loss of resolution gives U."))+
    table(["R",t("姐妹侧","Sister"),...labels(),t("上界","Ceiling")],qs.map(x=>[x.R,x.C,...modes.map(k=>[x[k],x[k+"_edges"],e(x[k+"_max"])].join(" · ")),e(x.ceiling)]))+
    rec(101,t("同号跨版对照","Compare releases"),{locus})+
    heading("53",t("全部共同编号的 C 方向检验","C test across all common loci"))+
    note(t("保留 C 方向判据的最高阈值，原 e 为 0.897，换 e 后为 0.884。两种 L 都是偶半先不通过。","The highest threshold passing the C test is 0.897 with the original e and 0.884 after swapping e. For both L samples the even half fails first."))+
    bar(modeTabs(mode),choose("window",t("收缩阈值","Contraction threshold"),cells.map(x=>[x.hi_closed,x.lo_open===null?"0":"("+x.lo_open+", "+x.hi_closed+"]"]),cell))+
    table([t("范围","Group"),t("C 均值","Mean C"),t("撤一最低 C","Minimum C after one omission")],parts.map(k=>[labelPart(k),c["mean_"+k],c["min_"+k]]))+
    note(t("全体、偶半和奇半均在任撤一号后严格过半","Strict majority after dropping any locus in all three groups")+" · "+yn(c.pass_C==="1")+
      t("。只列影响 C 的临界值和 0、1。FastTree 标签不表示四叶正确的概率。",". Only C breakpoints plus 0 and 1 are listed. FastTree labels are not probabilities of quartet correctness."))+
    rec(95,t("回查换样","Inspect swaps"),{locus,mode});
}
function versions(all,p) {
  const d=all[101],locus=pick(p.locus,d.ledger.map(v=>v.locus),"6498");
  const row=d.ledger.find(v=>v.locus===locus),calls=d.calls.filter(v=>v.locus===locus);
  const kind=pick(p.scope,["runs","transcript","paired_runs","paired_transcript"]);
  const kinds=[["runs",t("四运行","Four runs")],["transcript","BYQM"],["paired_runs",t("配对 · 四运行","Paired · Four runs")],["paired_transcript",t("配对 · BYQM","Paired · BYQM")]];
  const selected=kind.endsWith("runs")?"8085":"8086";
  const paired=new Set(d.pairs.map(x=>x.locus+"/"+x.R));
  const subset=d.calls.filter(v=>v.e===selected&&v.old&&v.new&&(!kind.startsWith("paired")||paired.has(v.locus+"/"+v.R)));
  const pairs=d.pairs.filter(x=>x.locus===locus);
  return heading("G101",t("同一四叶在两个版本中方向相同吗","Do matched quartets agree across releases?"))+
    note(t("固定 L 6175、姐妹侧 10115 和同一 R。8085 按四个完整运行号，8086 只能按 BYQM 来源代码。1.1 缺 R，4.0 缺两份指定 e。重复处理同一材料不增加独立支持。","L 6175, sister 10115 and the same R are fixed. Tip 8085 matches four runs. Tip 8086 matches BYQM only by source code. Release 1.1 lacks R and 4.0 lacks both specified e tips. Reprocessing shared samples adds no independent support."))+
    bar(tabs("scope",t("汇总范围","Summary scope"),kinds,kind))+
    info(metric(t("共同四叶","Shared quartets"),subset.length),metric(t("改变方向","Direction changes"),subset.filter(v=>v.old!==v.new).length),metric(t("共同编号","Shared loci"),new Set(subset.map(v=>v.locus)).size))+
    note(t("配对只保留两份 e 在两版都可测的同一参照对。逐号等权，按原顺序从 0 交替分半。","Paired comparisons require both e samples with the same references in both releases. Loci have equal weight and alternate from position 0."))+
    grades(d.grades.filter(x=>x.kind===kind))+
    bar(choose("locus",keyName(),d.ledger.map(x=>x.locus),locus))+
    note(t("下表展示所选编号的全部参照，不限上方汇总。实见端号统一按 3.0 标识。","All references at this locus appear below regardless of summary scope. Observed tips use 3.0 identifiers."))+
    table(["Kew",t("实见端","Observed tips")],[["2.1",row.has_file==="0"?t("原件缺档","File unavailable"):e(row.old)],["3.0",e(row.new)]])+
    table(["R","e","2.1","3.0",t("计入汇总","In summary")],calls.map(v=>[v.R,v.e,v.old||missing(),v.new||missing(),yn(subset.includes(v))]))+
    refKey()+(pairs.length?table(["R","2.1 · BYQM","2.1 · 8085","3.0 · BYQM","3.0 · 8085"],pairs.map(v=>[v.R,...v.pattern])):note(t("此编号没有两版都可换 e 的共同四叶。","No shared quartet supports both e samples in both releases here.")))+
    rec(104,t("核查输入记录","Inspect source records"))+refs(all,p,selected);
}
function records(lib,d,p) {
  const id=pick(p.record,d.samples.map(x=>x.record)),r=d.samples.find(x=>x.record===id);
  return heading("G104",t("BYQM 能否定位到组装输入","Can BYQM identify the assembly input?"))+
    note(t("OneKP 第 498 行把 BYQM 连到 ERS1829767。公开检索命中一个运行 ERR2040705。两版清单均未核实具体组装文件、版本或完整运行列表，仍按来源代码对照。","OneKP row 498 links BYQM to ERS1829767. One public run was found, ERR2040705. The exact assembly file, version and complete run list remain unconfirmed across releases, so this stays a source-code match."))+
    bar(choose("record",t("材料","Material"),d.samples.map(x=>[x.record,x.alias+" · "+x.record]),id))+
    table([t("材料","Material"),t("补表行","Sheet row"),t("别名","Alias"),t("样本","Sample"),t("运行","Run")],[[material(lib,id),r.row,h(r.alias),ena(r.sample),ena(r.run)]])+
    note(t("以下检索均指 BYQM，不随材料选择改变。未命中只针对该查询。","All searches below concern BYQM regardless of the selected material. A zero applies only to its query."))+
    table([t("检索项","Query"),t("记录","Records"),t("命中","Matches")],d.reports.map(x=>[x.query==="alias"?"BYQM":ena(x.query),x.records,x.hits]))+
    note(t("G101 的 BYQM 对照与 G59 共用 37 号的 135 道四叶及其中 4 道变化。四运行口径另有 41 号 148 道。两者的配对子集是 36 号 131 对，不能累加。","The 135 BYQM quartets across 37 loci in G101 repeat G59, including four changes. The four-run comparison covers 148 quartets at 41 loci. Their paired subset has 131 pairs at 36 loci. These counts cannot be added."))+
    rec(101,t("查看 BYQM 对照","View BYQM comparison"),{scope:"transcript",k3:"8086"});
}
const cases=()=>[["both",t("两角色同撤","Joint withdrawal")],["base",t("原面或单撤","Original or single withdrawal")],["outside",t("只挂 00080","Only at 00080")]];
const policyList=()=>[["native",t("原码","Original")],["no_same_name",t("去同名","Drop same-name transfers")],["direct",t("直接对应","Direct matches")]];
const domain=x=>tabs("case",t("树域","Tree domain"),cases(),x);
const ratio=v=>v==="inf"?"∞":v;
const interval=r=>r.hi===r.lo?"{"+r.lo+"}":"("+r.lo+", "+ratio(r.hi)+")";
const span=x=>x==="-"?"∅":h(x).replaceAll("inf","∞");
const exact=(label,n)=>'<details><summary>'+label+'</summary><code class="j-number">'+h(n)+'</code></details>';
function weight(n,total) {
  const a=BigInt(n),b=BigInt(total),u=(a*1000000n+b/2n)/b;
  const label=a&&u===0n?"&lt;0.0001%":a!==b&&u===1000000n?"&gt;99.9999%":(Number(u)/10000).toFixed(4)+"%";
  return exact(label,n);
}
const domainsNote=()=>note(t("严格层 362 端。原面和单撤只允许供值块在 00092，G69 两角色同撤后还允许 00080。单置 00080 是手工对照。两个单置域重叠占并集 3/155。每棵去重带名有根二叉树计一次，比例不表示概率。展开比例可查精确树数。","Strict layer, 362 tips. The original and single withdrawals allow donors at 00092. Joint withdrawal in G69 adds 00080. Forcing 00080 is a manual check. The overlap is 3/155 of the union. Each distinct rooted, labelled binary tree counts once. Shares are not probabilities. Expand shares for exact counts."));
function costs(d,p) {
  const policy=pick(p.policy,policyList().map(x=>x[0])),which=pick(p.case,cases().map(x=>x[0])),root=pick(p.root,["1","0","free"]);
  const filter=x=>x.policy===policy&&x.case===which;
  const group=d.windows.filter(x=>filter(x)&&x.root===root);
  const joint=d.joint.find(filter),s=d.summary.find(x=>filter(x)&&x.root===root);
  const val=x=>{const [a,b=1]=x.split("/");return x==="inf"?Infinity:Number(a)/Number(b);};
  const target=policy==="direct"?2.5:3;
  const active=group.find(x=>x.lo===x.hi?val(x.lo)===target:val(x.lo)<target&&val(x.hi)>target);
  const key=pick(p.window,group.map((x,i)=>String(i)),String(group.indexOf(active)));
  const r=group[Number(key)];
  return heading("G107",t("哪些代价能让每棵树都容许两进","Which costs permit two gains on every tree?"))+
    note(t("两角色同撤后，原码与去同名两种口径的三根共同区间为空。直接对应还剩 r=2，仍有并列。r 是进入代价除以退出代价。根 1 为海生，0 为非海生。去除的编码保留为未知。","After joint withdrawal no rate works across all root settings for the original coding or after dropping same-name transfers. Direct matches leave r=2 with ties. r is gain cost divided by exit cost. Root 1 is marine, 0 non-marine. Removed codes stay unknown."))+
    bar(domain(which),tabs("policy",t("编码","Coding"),policyList(),policy),tabs("root",t("根态","Root"),[["1","1"],["0","0"],["free",t("自由","Free")]],root))+
    table([t("进入次数","Gains"),t("至少一树容许","Possible on some tree"),t("每树容许","Possible on each tree")],
      ["0","1","2"].map(i=>[i,span(s["some_allows_"+i]),span(s["all_allows_"+i])]).concat([[t("只能两进","Only two"),span(s.some_only_2),span(s.all_only_2)]]))+
    table([t("范围","Scope"),t("每树容许两进","Two possible on each tree"),t("每树只能两进","Only two on each tree")],[[t("三根交集","All three roots"),span(joint.allows_2),span(joint.only_2)]])+
    note(t("容许指至少一种最优解释，只有指所有最优解释。圆括号不含端点，方括号含端点，花括号为单点，∅ 为空集。","Possible means at least one optimum. Only means every optimum. Parentheses exclude endpoints, square brackets include them, braces mark singletons and ∅ is empty."))+
    bar(choose("window",t("查看 r 区间","Inspect r interval"),group.map((v,i)=>[String(i),interval(v)]),key))+
    info(metric(t("最优进入数范围","Optimal gain range"),r.min_gain+"–"+r.max_gain))+
    exact(t("树数分母","Total trees"),r.trees)+
    table([t("进数","Gains"),t("容许","Possible"),t("只有","Only")],["0","1","2"].map(i=>[i,weight(r["allows_"+i],r.trees),weight(r["only_"+i],r.trees)]))+
    note(t("表内只列 0、1、2 进，容许列的树可重复出现。","Only 0, 1 and 2 gains are tabulated. A tree may appear in several possible rows."))+domainsNote()+
    rec(110,t("固定根 1 核对三套反例","Compare three root-1 counterexamples"),{case:which})+"　"+rec(92,t("查看供值块","Review donor block"));
}
function failures(d,p) {
  const which=pick(p.case,cases().map(x=>x[0]));
  const totals=d.results.filter(x=>x.case===which),rows=d.joint.filter(x=>x.case===which);
  const r=totals.find(x=>x.fail==="111");
  const scaled=(BigInt(r.count)*1000000n+BigInt(r.total)/2n)/BigInt(r.total);
  return heading("G110",t("三套条件下的反例是同一批树吗","Are the counterexamples the same trees?"))+
    note(t("完全相同。固定根 1，依次取原码 r=3、去同名 r=3、直接对应 r=5/2。失败位 1 表示没有任何最优两进，0 表示至少容许两进。六种混合模式均无树。","Yes. Fix root 1 and compare original r=3, no same-name transfers r=3 and direct matches r=5/2, in that order. Bit 1 means no two-gain optimum. Bit 0 means one exists. None of the six mixed patterns occurs."))+
    bar(domain(which))+
    info(metric(t("共同失败占比","Shared failure share"),(Number(scaled)/10000).toFixed(4)+"%"))+
    exact(t("树数分母","Total trees"),r.total)+
    note(t("失败当且仅当同时满足两项。原 34 端不再成支。原根将 00067 与它以外全部直接编码端分到两侧。若原根一侧全未知，第二项不成立，不能删掉该侧后更换根。","A tree fails exactly when both tests hold. The original 34 tips no longer form a clade. The original root separates 00067 from every directly coded tip outside it. A wholly unknown root side fails the second test. Do not promote the next split to root."))+
    note(t("单置 00080 时，四个孩子有 15 种带名二叉细化，其中 12 种使原 34 端不再成支。","With donors forced to 00080, 12 of the 15 labelled binary refinements of its four children break the original 34-tip clade."))+
    table([t("结构","Structure"),t("占整域","Domain share")],[[t("满足第二项","Meets second test"),weight(r.isolated,r.total)],[t("同时满足两项","Meets both"),weight(r.count,r.total)]])+
    table([t("失败位","Failure bits"),t("占整域","Domain share")],totals.map(x=>[x.fail,weight(x.count,x.total)]))+
    heading("∩",t("同树上的全部最优进数","All optimal gain counts on the same tree"))+
    note(t("每格列出该编码下此类树所有可取的最优进数。每路分别优化内部赋值。右列分母始终为当前整域。","Each cell lists all optimal gain counts for this class under one coding. Internal states are optimized separately. Shares use the entire selected domain."))+
    table([t("失败位","Failure bits"),...policyList().map(x=>x[1]),t("占整域","Domain share")],rows.map(x=>[x.fail,x.native,x.no_same_name,x.direct,weight(x.count,r.total)]))+
    domainsNote()+policyList().map(([policy,name])=>rec(107,name,{root:"1",case:which,policy})).join("　");
}
export async function content(lib,p) {
  const pages={"95":()=>swaps(d,p),"98":()=>edges(d,p),"101":()=>versions(d,p),"104":()=>records(lib,d[104],p),"107":()=>costs(d[107],p),"110":()=>failures(d[110],p)};
  const id=pick(p.study,Object.keys(pages)),d=await file("samples");
  const ids={"95":[95,101],"98":[95,98],"101":[95,101],"104":[101,104],"107":[107],"110":[107,110]}[id];
  const sources=Object.fromEntries(Object.entries(d.sources).filter(([k])=>ids.some(i=>k.startsWith("study/g"+i+"/"))));
  return '<article class="j-paper"><div class="j-sub">'+sections().map(([k,x])=>href(ref(k),x,k===id?"active":"")).join("")+'</div>'+pages[id]()+sourceList(ids,[{sources}])+'</article>';
}
