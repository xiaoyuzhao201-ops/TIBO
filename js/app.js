import {$,t,s,lang,setLang,h,repo,route,link,textLink,unavailable} from "./lib.js";
import {Library,isView} from "./models.js";
import {Explorer} from "./explorer.js";

let library, current;
const pages = () => ({
  tree:t("系统树","Tree"), review:t("争议分支","Conflicts"),
  events:t("演化事件","Events"), research:t("研究","Research"), about:t("方法与资料","Methods")
});

function shell(page) {
  const names=pages(), home=link("tree");
  const prev=$("nav [aria-current]")?.getBoundingClientRect();
  $("#header").innerHTML=`<div class="shell head-row">
    <a class="brand" href="${home}" aria-label="TIBO · ${t("首页","Home")}">
      <img src="assets/tibo.svg" width="43" height="45" alt="">
      <span class="brand-type">TIBO</span>
      <span class="brand-sub">${t("演化分类系统","Tree of Innovations<br>and Biological Origins")}</span>
    </a>
    <nav aria-label="${t("主导航","Main navigation")}">
      ${Object.entries(names).map(([id,name])=>`<a href="${link(id)}" ${id===(page==="cases"?"review":page)?'aria-current="page"':""}>${name}<span aria-hidden="true"></span></a>`).join("")}
    </nav>
    <div class="top-links">
      <button id="language" lang="${t("en","zh-Hans")}" aria-label="${t("Switch to English","切换至简体中文")}">
        ${s("language",17)} ${t("EN","中文")}</button>
      <a href="${repo}" target="_blank" rel="noopener noreferrer" aria-label="GitHub">${s("github",19)}<span>GitHub</span> ${s("out",13)}</a>
    </div></div>`;
  const mark=$("nav [aria-current] span"), rect=mark.getBoundingClientRect();
  if (prev && rect.width && !matchMedia("(prefers-reduced-motion: reduce)").matches) {
    mark.animate([{transform:`translateX(${prev.left-rect.left}px) scaleX(${prev.width/rect.width})`},
      {transform:"none"}],{duration:360,easing:"cubic-bezier(.2,.8,.2,1)"});
  }
  $("#language").onclick=()=>{
    const {page,p}=route();
    delete p.lang;
    setLang(lang==="en"?"zh":"en");
    location.hash=link(page,p);
  };
  $("#skip").textContent=t("跳至正文","Skip to content");
  $("#footer").innerHTML=`<div class="shell foot">
    <span>TIBO <i></i> Tree of Innovations and Biological Origins</span>
    <span>G37 · TEL 0.16　<a href="${link("about")}">${t("资料与许可","Data and licenses")}</a>　${textLink(repo+"/issues",t("反馈","Feedback"))}</span></div>`;
  document.title=(names[page] || names.review)+" · TIBO";
}
async function showPage() {
  current?.abort();
  current=new AbortController();
  const {signal}=current, {page,p}=route();
  $("#modal").close();
  setLang(p.lang);
  shell(page);
  if (!$(".loading")) $("#main").innerHTML=`<div class="loading"><img src="assets/tibo.svg" height="48" alt="">${t("正在读取研究资料…","Opening research data…")}</div>`;
  window.scrollTo(0,0);
  try {
    library ??= new Library().load().catch(err=>{library=null;throw err;});
    const lib=await library;
    if (signal.aborted) return;
    if (page==="tree") {
      if (p.view && !isView(p.view)) return unavailable("tree",p.view);
      const tree=await lib.tree(p.view || (p.id || p.root || p.compare ? "g25work" : "g37work"));
      if (!signal.aborted) new Explorer(lib,tree,p,signal).setup();
    } else {
      const module = page==="review" ? await import("./review.js") :
        page==="cases" ? await import("./cases.js") :
        page==="events" ? await import("./events.js") :
        page==="research" ? await import("./study-index.js") : await import("./about.js");
      if (!signal.aborted) await module.render(lib,p,signal);
    }
  } catch (e) {
    if (signal.aborted) return;
    console.error(e);
    $("#main").innerHTML=`<div class="simple-dialog shell load-error"><h2>${t("暂时无法载入","Unable to load this view")}</h2>
      <p>${h(e.message)}</p>
      <p>${t("请通过网站或本地 HTTP 服务打开。也可在 GitHub 查看原表。","Use the website or a local HTTP server. Raw tables are available on GitHub.")}</p>
      <button id="retry" class="btn primary">${t("重试","Retry")}</button>　${textLink(repo,"GitHub")}</div>`;
    $("#retry").onclick=showPage;
  }
}
$("#skip").addEventListener("click",e=>{e.preventDefault();$("#main").focus();});
$("#modal").addEventListener("click",e=>{
  if (e.target!==e.currentTarget) return;
  const b=e.target.getBoundingClientRect();
  if (e.clientX<b.left || e.clientX>b.right || e.clientY<b.top || e.clientY>b.bottom) e.target.close();
});
window.addEventListener("hashchange",showPage);
showPage();
