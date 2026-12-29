/** The explanation examples are pinned to their own document, even after later additions. */
import {file,t,h,repo,textLink,count} from "./lib.js";
import {heading,bar,choose,pick,note,metric,rec,ref,href} from "./journal.js";

const titles=()=>({
  no_observations:t("没有可比较的四叶","No comparable quartets"),
  measured_zero:t("可比较，双通过为零","Observed, no joint passes"),
  two_memberships:t("整层有解，两种成员集","Feasible layer, two memberships"),
  infeasible:t("整层无解，暂缓后另计","Infeasible layer before deferral"),
  control:t("未撤除的对照","Unchanged control"),
  missing_arms:t("四叶缺少必要的一侧","Missing quartet arms"),
  original_failed:t("原范围未过门槛","Failed on original coverage"),
  retest_failed:t("换成共同范围后未通过","Failed on matched coverage"),
  missing_file:t("缺少编号对应的树文件","No tree file for this marker"),
  missing_tip:t("树中缺少末端","Missing tips in a tree"),
  unresolved:t("末端齐全，四叶未解","Complete but unresolved quartet"),
  root_tie:t("根态并列","Tied root states"),
  empty_intersection:t("算得的共同区间为空","Empty intersection of intervals"),
  untestable:t("对应不足，区间不可测","Insufficient matches to test"),
  counterfactual:t("川蔓藻的假设对应","Hypothetical Ruppia match"),
  open_interval:t("进入代价的开区间","Open interval for gain costs")
});
const raw=v=>h(typeof v==="string"?v:JSON.stringify(v));
const source=(path,title=path)=>textLink(repo+"/blob/main/"+path,title);
const argument=x=>/^[A-Za-z0-9_.:+,/-]+$/.test(x)?String(x):"'"+String(x).replaceAll("'","'\\''")+"'";
const command=args=>`<pre><code>python3 -B -m tibo.${h(args.map(argument).join(" "))}</code></pre>`;
const guideStudy=argv=>({joint:66,panel:70,quartet:70,site:70,root:71,rate:74})[argv[0]];

function compare(guide) {
  return `<div class="j-ledger-pair">${["no_observations","measured_zero"].map(slug=>{
    const {argv,facts}=guide.examples[slug];
    const valid=facts.both.code==="measured_zero";
    return `<section><span class="j-kicker">Kew ${h(argv[1])} · ${h(argv[2])}</span>
      <h3>${valid?t("测得 0 组","Zero joint passes"):t("无法计算","No comparison")}</h3>
      <p>${t(facts.complete.zh,facts.complete.en)} ${t(facts.both.zh,facts.both.en)}</p>
      ${href(ref("tel",{example:slug}),t("查看原值与证据","Inspect evidence"),"j-more")}</section>`;
  }).join("")}</div>`;
}
function example(guide,p) {
  const items=titles(),slug=pick(p.example,Object.keys(guide.examples),"no_observations");
  const {argv,facts,basis}=guide.examples[slug];
  return `${bar(choose("example",t("判读案例","Example"),Object.entries(items),slug),
      rec(guideStudy(argv),t("进入对应研究","Open related study")))}
    <div class="j-facts">${Object.entries(facts).map(([key,v])=>`<section>
      <div><code>${h(key)}</code> <b>${raw(v.value)}</b></div>
      <div>${t(h(v.zh),h(v.en))} <small>${h(v.code)}</small></div>
    </section>`).join("")}</div>
    ${command(["study_explain",...argv,"--sources"])}
    <details><summary>${t("对照原表的行键和摘要","Source table keys and digests")} · ${basis.length}</summary>
      ${note(t("下列命令用每张表的第一条相关记录举例。展开行键可查同一结论用到的全部记录。","Each command uses the first relevant row. Expand the key lists to see every row used here."))}
      ${basis.map(b=>{
        const keys=b.rows.map(r=>b.keys.map(k=>r[k]));
        const refs=b.evidence.map(k=>guide.evidence[k]).join(" · ");
        return `<section class="j-evidence"><h4>${source(b.file)}</h4>
          <div>${h(refs)} · ${t("解压后 SHA-256","Uncompressed SHA-256")}</div>
          <code class="j-number">${h(b.sha256)}</code>
          ${command(["ledger","--release",guide.release,b.role,"--row",...keys[0]])}
          <details><summary>${t("行键","Row keys")} × ${keys.length}</summary>
            <pre>${h(b.keys.join("   "))}\n${h(keys.map(r=>r.join("   ")).join("\n"))}</pre></details></section>`;
      }).join("")}</details>
    ${note(t("案例固定使用","Examples use")+" "+h(guide.release)+" · "+
      source("study/tel_explanations/examples.json",t("案例原件","Examples"))+" · "+
      source("study/tel_explanations/audit.json",t("逐项核查","Validation")))}`;
}
function inventory(d,p) {
  const editions=d.releases.map(v=>v.release), release=pick(p.release,editions,editions.at(-1));
  const doc=d.releases[editions.indexOf(release)];
  const included=new Set(editions.slice(0,editions.indexOf(release)+1));
  const roles=Object.keys(d.bindings).filter(k=>included.has(d.bindings[k].release));
  const plans=[...new Set(roles.map(k=>d.bindings[k].plans))];
  const suggested=roles.includes(p.role)?d.bindings[p.role].plans:plans.at(-1);
  const plan=pick(p.plan,plans,suggested);
  const files=roles.filter(k=>d.bindings[k].plans===plan);
  const role=pick(p.role,files), item=d.bindings[role];
  const c=doc.counts;
  const target=Number(/^plan\.g(\d+)$/.exec(plan)?.[1]);
  return `<h3>${t("按资料版查证据表","Evidence tables by edition")}</h3>
    ${bar(choose("release",t("研究资料版","Research edition"),[...editions].reverse().map(id=>[id,id]),release),
      choose("plan",t("研究计划","Study plan"),plans.map(v=>[v,v.replaceAll("plan.g","G")]),plan),
      choose("role",t("证据表","Evidence table"),files.map(v=>[v,v]),role))}
    <div class="j-answer"><h4>${source(item.file)}</h4>
      <p>${t("首次登记","Introduced in")} ${h(item.release)} · ${t("行键顺序","Key order")} <code>${h(item.keys)}</code></p>
      ${command(["ledger","--release",release,"file."+role])}
      ${[72,85,88,89,91,92,94].includes(target)?rec(target,t("查看对应研究","Open related study")+" G"+target):""}</div>
    <p>${h(release)} · TEL ${h(doc.tel)} · ${t("该版累计","Edition totals")}</p>
    <dl class="j-metrics">${metric(t("研究计划","Study plans"),count(c.studyPlans))}
      ${metric(t("证据附件","Attachments"),count(c.evidenceFiles))}
      ${metric(t("表行","Table rows"),count(doc.tableRows))}
      ${metric(t("登记对象","Objects"),count(doc.objects))}</dl>
    ${note(t("表行可能重复引用相同材料。登记一项分析不会自动将其结论写入分类树。","Rows may refer to the same materials. Registering an analysis does not insert its conclusions into a classification."))}
    <details><summary>${t("核对该版的内容和父版","Check this edition and its parent")}</summary>
      <p>${source(doc.folder+"/manifest.json",t("版本清单","Manifest"))} · ${source(doc.folder+"/bindings.tsv",t("本次登记表","New bindings"))}</p>
      <p>${t("规范 JSON 摘要","Canonical JSON digest")}<br><code class="j-number">${h(doc.sha256)}</code></p>
      ${doc.parent?`<p>${t("父版","Parent")} ${h(doc.parent.release)}<br><code class="j-number">${h(doc.parent.digest)}</code></p>`:""}
      ${command(["ledger","--release",release,"--check"])}
    </details>`;
}
export const clear=k=>k==="release"?["plan","role"]:k==="plan"?["role"]:[];
export async function content(lib,p) {
  const d=await file("ledger");
  return `<article class="j-paper">
    ${heading("TEL",t("没能比较，还是比较后没有通过？","Untested or tested with no passes?"))}
    <p>${t("G70 要求两份研究能比较同一批四叶。两棵树都过门槛的组合数，只有在至少存在一组可比材料时才有定义。","G70 compares two studies on the same quartets. A joint pass count is defined only when at least one comparison is possible.")}</p>
    ${compare(d.guide)}${example(d.guide,p)}
    ${inventory(d,p)}
  </article>`;
}
