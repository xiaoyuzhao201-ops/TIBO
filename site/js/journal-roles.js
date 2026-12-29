import {t,h,count,file,fold} from "./lib.js";
import {bar,choose,tabs,table,level,levels,pick,heading,invalid,metric,fmt,note,rec,tree,ref,material,sourceList} from "./journal.js";

const panels=["z24","onekp","chen"],names=["Z24","OneKP","Chen"];
const sourceName=m=>names.filter((_,j)=>Number(m)&(1<<j)).join(" + ") || t("零撤","Control");
const axes=new WeakMap();
function maps(d,lib,layer) {
  if (!axes.has(d)) axes.set(d,new Map());
  const all=axes.get(d);
  if (!all.has(layer)) {
    const tables=panels.map(k=>{
      const byId=new Map(),matches=[];
      for (const [kew,peer,index] of d.refs[layer][k]) {
        if(!kew)continue;
        const r=lib.records.get(kew),v=lib.records.get(peer);
        const caption=kew+" · "+r.name+" · "+peer;
        const q=fold([kew,peer,r.name,v?.name,r.sample,v?.sample,r.accession,v?.accession,lib.vernacular(r.name).zh].join(" "));
        const row={kew,peer,index,q,caption};
        byId.set(kew,row);byId.set(peer,row);
        matches.push(row);
      }
      return {byId,matches};
    });
    all.set(layer,tables);
  }
  return all.get(layer);
}
export function inspectRoles(d,layer,node,z,o,c) {
  const cells=d.exceptions[layer][node], item=cells[o]?.[c] || cells[0][0];
  const selected=mask=>Boolean(BigInt("0x"+mask) & (1n<<BigInt(z)));
  const hard=selected(d.hard[layer][o][c].hard_mask);
  const state=selected(item.loss_mask)?"lost":selected(item.change_mask)?"changed":"same";
  return {hard,state};
}
function proof(lib,d,states) {
  const focal=states.at(-1);
  const matching=r=>["layer","node",...panels].every(k=>r[k]===focal[k]);
  const terms=d.effects.filter(matching), votes=d.votes.filter(matching);
  return `<div class="j-feature">
      <h3>${t("分别撤还有唯一解，合在一起呢？","Unique under either withdrawal. What about both?")}</h3>
      <p>${panels.flatMap((k,i)=>focal[k]?[names[i]+" · "+material(lib,focal[k])]:[]).join("　/　")}</p>
      ${table([t("撤去参照的研究","Withdrawal"),t("冲突对","Conflicts"),t("可行成员集","Member sets"),t("最少单位","Min. units"),t("最多单位","Max. units")],
        states.map(r=>[sourceName(r.step),r.conflicts,r.ways,r.min_units,r.max_units]))}
      ${note(focal.layer==="working"?t("四行均在暂缓冲突端点后计算。","All four rows defer conflicting demands."):t("四行都能满足整层要求。单位数只列可达边界。","All four rows satisfy the entire layer. Only attainable bounds are shown."))}
      <p>${focal.node==="i10-n00092"?t("原来的 34 个单位中有两个必须共同进退。因此只有 32 和 34 两种大小。","Two of the original 34 units must move together. Only 32 and 34 are attainable."):
        t("联合撤去后，原有的排除要求失去可测证据，成员不再唯一。","After both withdrawals, the exclusion demands lose measurable support and membership becomes ambiguous.")}</p>
      <details><summary>${t("失去哪些支撑","Which observations are lost?")}</summary>
        ${terms.map(b=>`<h4>${h(b.block)} · ${b.was==="in"?t("原须纳入","Required"):t("原须排除","Excluded")}</h4>
          ${table([t("研究","Study"),t("记录","Record"),t("问题","Question"),t("原可测编号","Original markers"),t("撤后可测编号","Remaining")],
            votes.filter(v=>v.block===b.block).map(v=>[sourceName(1<<panels.indexOf(v.panel.split("-")[0])),material(lib,v.record),v.question,v.n,v.after_n]))}`).join("")}
        ${note(t("撤去参照后，组成问题所需的一侧已无材料。没有反方向的票。","One arm has no remaining sample. The vote disappears without reversing."))}
      </details>
    </div>`;
}
function search(tables,selected) {
  return `<form id="role-query">
    <fieldset><legend>${t("按研究选择要撤的参照","Choose a reference to withdraw in each study")}</legend>
      <div class="j-role-inputs">${panels.map((k,i)=>`<label>${names[i]} · ${count(tables[i].matches.length)}
        <input name="${k}" list="choices-${k}" type="search" autocomplete="off" placeholder="${t("不撤","None")}" value="${h(selected[i]?.kew)}">
        <datalist id="choices-${k}"></datalist>
        <small>${selected[i]?h(selected[i].caption):t("保留全部","All retained")}</small></label>`).join("")}</div>
      <div class="j-bar"><button type="submit" class="btn">${t("检查组合","Check selection")}</button>
        <button type="button" class="text-btn" id="role-reset">${t("全部保留","Keep all")}</button></div>
    </fieldset>
  </form>`;
}
export async function content(lib,p) {
  const d=await file("roles");
  const layer=pick(p.layer,["strict","working"],"strict");
  const groups=d.groups[layer], keys=Object.keys(groups);
  const node=pick(p.node,keys,layer==="strict"?"i10-n00092":"i10-n00156"),item=groups[node];
  const tables=maps(d,lib,layer);
  const examples=d.states.filter(r=>r.step===r.mask), here=examples.filter(r=>r.layer===layer&&r.node===node);
  const given=panels.some(k=>p[k]!=null);
  const selected=panels.map((k,j)=>{
    const id=given?p[k]:here[0]?.[k];
    if(!id||id==="control")return null;
    return tables[j].byId.get(id) || invalid(id);
  });
  const states=d.states.filter(r=>r.layer===layer&&r.node===node&&panels.every((k,i)=>r[k]===(selected[i]?.kew||null)));
  const {hard,state}=inspectRoles(d,layer,node,...selected.map(v=>v?.index||0));
  const caption={same:t("仍为原成员集","Original membership retained"),lost:t("不再唯一","No longer unique"),changed:t("另一唯一集合","Different unique set")}[state];
  const total=Object.values(d.summary[layer]).reduce((n,r)=>n+Number(r.cases),0);
  const ok=Object.values(d.summary[layer]).reduce((n,r)=>n+Number(r.hard),0);
  const flags=selected.flatMap((v,j)=>v?["--"+panels[j],v.kew]:[]).join(" ");
  const cases=examples.map(r=>[r.layer,r.node,r.z24,r.onekp,r.chen]);
  return `<article class="j-paper">
    ${heading("G69",t("三项研究各撤一份参照，成员还唯一吗？","What if each study loses one reference?"),
      tree(layer==="strict"?"g40wholestrict":"g40wholework",node,t("在树上定位","Locate in tree")))}
    <p>${t("三项研究始终参与。每项最多撤去一份已登记材料的参照资格，允许各自撤去不同材料。原树上的叶全部保留。","All three studies remain active. Each may withdraw one registered reference. They may choose different samples. All original tips remain.")}</p>
    ${bar(tabs("layer",t("层","Layer"),levels(),layer),choose("node",t("G40 新增唯一组","New G40 group"),
      keys.map(n=>[n,n+(groups[n].min_axes==="2"?t(" · 双撤反例"," · paired loss"):"")]),node))}
    ${states.length?proof(lib,d,states):""}
    <dl class="j-metrics">${metric(t("登记组合","Settings"),count(total))}${metric(t("全部要求有解","Fully feasible"),count(ok))}
      ${metric(t("原成员始终唯一","Always retained"),Object.values(groups).filter(v=>v.same==="1").length," / "+keys.length)}</dl>
    ${note(layer==="strict"?t("21,888 个组合无法满足全部要求。暂缓冲突后，122 组仍保持原成员，其中 121 组也通过 G49。这里没有同时撤去编号。","21,888 settings are infeasible. With deferral when needed, 122 groups always retain their members. Of these, 121 also passed the separate G49 test. No markers were withdrawn here."):
      t("工作层每个组合都有冲突。成员结论均依赖暂缓当前冲突两端。","Every working-layer setting has conflicts. All membership outcomes here defer both endpoints."))}
    ${search(tables,selected)}
    <section class="j-answer" id="role-answer"><span class="j-kicker">${h(node)} · ${level(layer)}</span>
      <h4>${hard?t("全部要求有解","Fully feasible"):t("全部要求同时无解","Layer infeasible")}</h4>
      <p>${hard?t("完整成员","Membership"):t("暂缓冲突后","After deferral")} · <strong>${caption}</strong></p>
      <details><summary>${t("离线复查","Check offline")}</summary><pre>python3 -SB -m tibo.role_query ${layer} ${node} ${flags}</pre></details>
    </section>
    <h3>${t("逐一核查八种撤项范围","Eight withdrawal settings")}</h3>
    ${table([t("撤项来源","Withdraw from"),t("组合","Settings"),t("全层可行","Fully feasible"),t("该组不唯一","Non-unique"),t("变为另一组","Changed"),t("可行时失效","Failures if feasible")],
      Object.values(item.masks).map(v=>{
        const k=Object.keys(item.masks).find(i=>item.masks[i]===v),r=d.summary[layer][k];
        return [sourceName(k),fmt(r.cases),fmt(r.hard),fmt(v.lost),fmt(v.changed),+r.hard?fmt(v.hard_failed):"—"];
      }))}
    ${note(t("每行只在所列来源实际撤项。前两项成员计数包含暂缓诊断，最后一项限于全层可行。登记组合会复用材料，不能当作独立样本。","Each listed study withdraws one reference. Membership counts include deferral. The last column counts only fully feasible settings. The same samples occur in many settings."))}
    <h3>${t("只有双撤才失效的四组","Four groups needing two withdrawals")}</h3>
    ${cases.map(([l,n,z24,onekp,chen])=>`<a class="j-index-link" href="${h(ref(69,{layer:l,node:n,z24,onekp,chen}))}">
        <span>${level(l)} · ${n}　Z24 ${z24} + ${onekp?"OneKP "+onekp:"Chen "+chen}</span></a>`).join("")}
    <p>${rec(66,t("比较撤研究与撤参照","Compare study and reference withdrawals"),{layer,node})}</p>
    ${sourceList([40,49,54,66,69],[d])}
  </article>`;
}
export async function bind(lib,p,body) {
  const d=await file("roles"),layer=p.layer||"strict",tables=maps(d,lib,layer);
  const form=body.querySelector("#role-query");
  if(!form)return;
  const node=body.querySelector('select[name="node"]').value;
  const fields=panels.map(k=>form.elements.namedItem(k));
  fields.forEach((field,j)=>{
    field.oninput=()=>{
      field.setCustomValidity("");
      const q=fold(field.value.trim());
      field.list.innerHTML=q?tables[j].matches.filter(v=>v.q.includes(q)).slice(0,12)
        .map(v=>`<option value="${v.kew}">${h(v.caption)}</option>`).join(""):"";
      field.parentNode.querySelector("small").textContent=field.value?t("选择登记记录或输入准确编号","Choose a record or enter its ID"):t("保留全部","All retained");
    };
  });
  form.onsubmit=ev=>{
    ev.preventDefault();
    const params={layer,node};
    for(const [j,field] of fields.entries()) {
      const id=field.value.trim();
      const v=tables[j].byId.get(id);
      if(id&&!v){
        field.setCustomValidity(t("请从提示中选择该研究登记的编号。","Choose an identifier registered for this study."));
        field.reportValidity();return;
      }
      params[panels[j]]=v?.kew||"control";
    }
    location.hash=ref(69,params);
  };
  form.querySelector("#role-reset").onclick=()=>{
    for(const field of fields){field.value="";field.oninput();}
    form.requestSubmit();
  };
}
