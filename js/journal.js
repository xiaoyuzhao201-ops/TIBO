/** Shared, bilingual controls for immutable research tables. */
import {$,h,t,link,s,repo,textLink,treeLink,count,pct} from "./lib.js";

export const ref = (study, params={}) => link("research",{study,...params});
export const href = (url,text,cls="") => `<a class="${cls}" href="${h(url)}">${h(text)}</a>`;
export const read = (id, text="G"+id) => textLink(repo+"/tree/main/study/g"+id,text);
export const e = k => k==null || k==="" ? "—" : h(k);
export const fmt = v => v==null || v==="" ? "—" : /^\d+$/.test(v) ? count(BigInt(v)) : h(v);
export const fraction = v => {const [a,b=1]=String(v).split("/"); return Number(a)/Number(b);};
export const rate = (v,n=2) => v==null || v==="" ? "—" : pct(fraction(v),n);
export const range = (a,b) => a===b?fmt(a):fmt(a)+"–"+fmt(b);
export const level = key=>key==="working"?t("工作层","Working"):t("严格层","Strict");
export const levels = () => ["strict","working"].map(k=>[k,level(k)]);
export const label = v=>({g40:t("原面板","Original"),"z24-loci":t("Z24 原处理","Original Z24"),
  "onekp-loci":"OneKP","chen-loci":"Chen","z24-retained":"Z24 retained","z24-contracted":"Z24 contracted",
  "z24-raw":"Z24 raw","onekp-uncontracted":"OneKP uncontracted","chen-contracted":"Chen contracted",
  free:t("根态自由","Free root"),native:t("原范围","Native"),paired:t("共同编号","Paired loci"),
  balanced:t("左右等权","Balanced sides"),base_A:t("基准为 A","Baseline A"),omit:t("撤回要求","Omit requests"),
  xz:"XZ",xy:"XY",yz:"YZ",missing:t("无票","Missing"),mixed:t("未决","Mixed"),single:t("单号","Single"),
  untested:t("未测","Untested"),counter:t("反证","Counter"),supports:t("支持","Supports"),
  uncovered:t("无覆盖","No coverage"),partial:t("部分覆盖","Partial"),insufficient:t("证据不足","Insufficient"),
  one_scope:t("一面反向","One window reversed"),not_challenged:t("无对手题","No challenge"),
  not_tested:t("未测","Untested"),opposite:t("方向不同","Opposed"),native_only:t("仅原范围","Native only")
}[v] || v || "—");
export const heading = (number,title,more="") => `<div class="j-heading"><span>${h(number)}</span><h2>${h(title)}</h2>${more}</div>`;
export const note = message => `<p class="j-note">${message}</p>`;
export const tree = (view,id,text) => href(treeLink(view,id), text || id,"j-tree");
export const tip = (lib,id)=>lib.records.get(id)?.name || id;
export const material = (lib,id) => id?tree("g37wholework",id,tip(lib,id)+" · "+id):"—";
export const sourceList = (ids, data=[],more="")=>`<footer class="j-sources"><div><b>${t("研究记录","Study reports")}</b> ${ids.map(id=>read(id)).join("　")} ${more}</div>
  ${data.length?`<details><summary>${t("原表与解压后 SHA-256","Source tables and uncompressed SHA-256")}</summary>${Object.entries(Object.assign({},...data.map(d=>d.sources?.tables || d.sources))).map(([k,v])=>`<div>${textLink(repo+"/blob/main/"+k,k)}<code>${h(v)}</code></div>`).join("")}</details>`:""}
  </footer>`;
export function choose(key, title, options, selected) {
  return `<label class="j-select"><span>${h(title)}</span><select name="${h(key)}" data-param="${h(key)}">${options.map(v=>{
    const [id,name]=Array.isArray(v)?v:[v,label(v)];
    return `<option value="${h(id)}"${String(id)===String(selected)?" selected":""}>${h(name)}</option>`;
  }).join("")}</select></label>`;
}
export const bar = (...fields)=>`<div class="j-bar">${fields.join("")}</div>`;
export const tabs = (key, title, options, selected) => `<div class="j-tabs" role="group" aria-label="${h(title)}">${options.map(([id,v])=>
  `<button data-param="${h(key)}" value="${h(id)}" aria-pressed="${id===selected}">${h(v)}</button>`).join("")}</div>`;
export function table(headers, rows, name="", cls="") {
  return `<div class="j-scroll" role="region" aria-label="${h(name||headers[0])}" tabindex="0"><table class="j-table ${cls}">
    <thead><tr>${headers.map(v=>`<th scope="col">${h(v)}</th>`).join("")}</tr></thead>
    <tbody>${rows.map(row=>`<tr><th scope="row">${row[0]}</th>${row.slice(1).map(v=>`<td>${v??"—"}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
}
export function metric(title,value,unit="") {
  return `<div><dt>${h(title)}</dt><dd>${h(value)}<small>${h(unit)}</small></dd></div>`;
}
export function invalid(value) {
  const error=new Error("Missing study record");
  error.record=String(value);
  throw error;
}
export function pick(value, keys, fallback) {
  if (value==null || value==="") return fallback ?? keys[0];
  if (!keys.includes(value)) invalid(value);
  return value;
}
export const bullets = vs => `<ul class="j-list">${vs.map(v=>`<li>${v}</li>`).join("")}</ul>`;
export const rec = (id, title,p={}) => `<a href="${h(ref(id,p))}" class="j-more">${h(title)} ${s("arrow",15)}</a>`;
