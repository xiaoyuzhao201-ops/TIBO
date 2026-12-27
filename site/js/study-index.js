// A document index, independent from the version of the trees in the explorer.
import {$,t,s,link,repo,textLink,treeLink} from "./lib.js";

export function render() {
  const studies = [
    [32, t("替换两份泽泻目取样","Swapping two Maundia samples"), "155-maundia"],
    [31, t("共同可见与各自可见的取样范围","Shared and study-specific sampling windows"), "154-observation-windows"],
    [30, t("无患子科分歧涉及的取样","Samples behind Sapindaceae conflicts"), "153-sapindaceae"],
    [29, t("海生转变的多种历史","Alternative histories of marine transitions"), "152-marine-histories"],
    [28, t("18 棵历史树上的共同成员","Shared membership across 18 trees"), "151-common-members"],
    [27, t("蜡梅属的取样修订","Revisiting Chimonanthus samples"), "150-voucher-scope"],
    [26, t("分支与补充材料的归属","Placing additional samples within clades"), "149-anchor-extensions"],
    [25, t("近邻检验与分歧","Testing conflicts with nearest neighbours"), "148-local-exterior",
      link("review"),t("查看分歧","View conflicts")],
    [24, t("同材料上的 Kew 原树检验","Testing the Kew tree on matched material"), "147-kew-protocol",
      treeLink("g24work"),t("浏览工作树","Working tree")],
    [23, t("交叉分组的四叶检验","Quartet tests of competing clades"), "146-challenge-protocol",
      link("cases"), t("比较案例","Compare cases")]
  ];
  $("#main").innerHTML=`<section class="shell studies">
    <div class="intro-row"><div class="head-left">
      <h1>${t("研究索引","Research index")}</h1>
      <p class="scope">${t("按研究编号查阅方案、结果与复算资料。","Browse protocols, results and reproducible analyses by study.")}</p>
    </div>${textLink(repo+"/releases",t("版本与下载","Releases"),"btn")}</div>
    <ol class="study-list">${studies.map(([id,name,protocol,view,label])=>`<li>
      <span>G${id}</span><h2>${textLink(repo+"/tree/main/study/g"+id,name)}</h2>
      <div>${view?`<a href="${view}">${label} ${s("arrow",15)}</a>`:""}
      ${textLink(repo+"/blob/main/docs/research/"+protocol+".md",t("研究方案","Protocol"))}</div>
    </li>`).join("")}</ol></section>`;
}
