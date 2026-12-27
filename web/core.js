const $ = (s,el=document)=>el.querySelector(s);
const $$ = (s,el=document)=>Array.from(el.querySelectorAll(s));
const {doc:D, experiments, checksum}=JSON.parse($("#payload").textContent);
const records=Object.values(D).filter(Array.isArray).flat();
const byId=new Map(records.map(o=>[o.id,o]));
const get=k=>byId.get(k);
const nodesOf=t=>D.nodes.filter(x=>x.tree===t);
const kids=k=>D.nodes.filter(n=>n.parent===k);
const root=t=>nodesOf(t).find(n=>!n.parent);
const tipIds=k=>get(k).taxon?[get(k).taxon]:kids(k).flatMap(c=>tipIds(c.id));
const path=k=>k?[...path(get(k).parent),k]:[];
const tip=(t,taxon)=>nodesOf(t).find(n=>n.taxon===taxon);
const tips=t=>nodesOf(t).filter(n=>n.taxon);
const mrca=ks=>path(ks[0]).reverse().find(k=>ks.every(id=>path(id).includes(k)));
const obs=(k,trait)=>D.observations.find(o=>o.taxon===k && o.trait===trait && (trait!=="habitat"||o.evidence.includes("ma.habitat")));
const metrics=k=>D.metrics.filter(m=>m.target===k);
const uniq=a=>Array.from(new Set(a));
const ix=(s)=>String(s).padStart(2,"0");
const esc=x=>String(x??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const S={lang:"zh",page:"tree",tid:"ma10",node:"ma10.s04",tab:"node",event:null,source:null,
    filter:"all",zoom:1,collapsed:new Set(),compare:[],axis:"tree",model:0,slice:null,
    labExtra:["s05","s07","s08"],labRoot:0,labCost:"11",caseIndex:0,category:"all",eFocus:null};
const zh=()=>S.lang==="zh";
const t=(a,b)=>zh()?a:b;
const tr=x=>esc(x?.[S.lang]??x?.en??x);
const name=k=>tr(get(k).label);
const sci=k=>'<i lang="la">'+esc(get(k).latin)+'</i>';
const tree=()=>get(S.tid);
const node=()=>get(S.node);
const age=n=>n.times?.[S.model]||n.times?.[0];
const fixed=(x,p=1)=>Number(x).toFixed(p);
const rank=k=>({clade:t("类群","Clade"),species:t("物种","Species"),family:t("科","Family"),order:t("目","Order")})[get(k).rank];
const withZh=k=>zh() && get(k).label.zh!==get(k).latin;
const caption=k=>withZh(k)?name(k):sci(k);
const sName=n=>n.taxon?caption(n.taxon):tr(n.label);
const EID=n=>n.taxon?n.taxon:n.id;
const plate=()=>$("#art").innerHTML;
const colors=["#746789","#b07731","#9a573c","#657937","#187770"];
const levelText=l=>[t("序列差分","Sequence"),t("基因组","Genome"),t("分子功能","Function"),t("形态生理","Morphology"),t("生态生活史","Ecology")][l];
const knowledge=e=>e.knowledge==="C"?t("C · 待解释现象","C · Phenomenon"):e.knowledge==="B"?t("B · 部分遗传证据","B · Partial genetic evidence"):t("A · 序列事件","A · Sequence event");
const level=e=>'<span class="level" style="--ink:'+colors[e.level]+'">L'+e.level+'</span>';
const relName=k=>({includes:t("组成","Components"),part:t("属于","Part of"),independent:t("独立起源","Independent"),precedes:t("在此之后","Subsequent"),prior:t("在此之前","Preceding"),context:t("相关背景","Context"),unordered:t("顺序未定","Order unresolved"),possible_match:t("可能对应","Possible match")})[k]||esc(k);
const basis=k=>({observation:t("观察记录","Observation"),computation:t("计算推断","Computation"),interpretation:t("作者解释","Interpretation"),synthesis:t("文献综合","Synthesis"),metadata:t("资料核对","Metadata")})[k];
const stance=k=>({support:t("支持","Support"),challenge:t("反对","Challenge"),context:t("背景","Context"),inconclusive:t("无定论","Inconclusive")})[k];
const shortSource=k=>({ma:"Ma et al.",lee:"Lee et al.",chen:"Chen et al.",les:"Les et al.",apg:"APG V",zenodo:"Zuntini & Carruthers",zuntini:"Zuntini et al.",liu:t("刘冰等","Liu et al."),kew:"POWO",tio:t("海草床生态修复手册","Seagrass manual"),figshare:"Chen et al. · Figshare",lindman:"Lindman"})[k]||"iPlant";
const pathIcon={
 search:'<circle cx="10" cy="10" r="6.8"/><path d="m15 15 6 6"/>',
 compare:'<path d="M4 5h6c3 0 3 14 6 14h5M4 19h5c2 0 2-3 3-5m2-6c.7-2 1-3 3-3h4M17 1l4 4-4 4m0 6 4 4-4 4"/>',
 arrow:'<path d="M4 12h16m-6-6 6 6-6 6"/>',
 back:'<path d="M20 12H4m6-6-6 6 6 6"/>',
 down:'<path d="m6 9 6 6 6-6"/>',next:'<path d="m9 6 6 6-6 6"/>',
 external:'<path d="M14 4h6v6M10 14 20 4M10 5H4v15h15v-6"/>',
 plus:'<path d="M5 12h14M12 5v14"/>',minus:'<path d="M5 12h14"/>',
 close:'<path d="M5 5l14 14M19 5 5 19"/>',
 fit:'<path d="M3 9V3h6m6 0h6v6M3 15v6h6m6 0h6v-6"/>',
 book:'<path d="M12 6C8 3 6 4 2 4v15c4 0 6-1 10 2 4-3 6-2 10-2V4c-4 0-6-1-10 2v15"/>',
 tree:'<path d="M2 12h5M7 6v12m0-12h10M7 18h6m0-4v7m0-7h6m-6 7h6"/><circle cx="19" cy="6" r="2"/>',
 clock:'<circle cx="12" cy="12" r="9"/><path d="M12 6v6l5 3"/>',
 globe:'<circle cx="12" cy="12" r="9"/><ellipse cx="12" cy="12" rx="4" ry="9"/><path d="M3 12h18"/>',
 info:'<circle cx="12" cy="12" r="9"/><path d="M12 11v5m0-9v.4"/>',
 filter:'<path d="M3 6h18M6 12h12m-9 6h6"/>',
 save:'<path d="M12 3v12m-5-5 5 5 5-5M4 16v5h16v-5"/>',
 check:'<path d="m4 12 5 5L20 6"/>',
 link:'<path d="M10 8l3-3a4.25 4.25 0 1 1 6 6l-3 3M14 16l-3 3a4.25 4.25 0 1 1-6-6l3-3m1 4 6-6"/>',
 layers:'<path d="m2 8 10-5 10 5-10 5zM2 12l10 5 10-5M2 16l10 5 10-5"/>',
 focus:'<circle cx="12" cy="12" r="7"/><path d="M12 2v5m0 10v5M2 12h5m10 0h5"/>',
 water:'<path d="M2 8q2.5-3 5 0t5 0 5 0 5 0M2 13q2.5-3 5 0t5 0 5 0 5 0M2 18q2.5-3 5 0t5 0 5 0 5 0"/>'
};
const ico=(i,size=16)=>'<svg class="icon" width="'+size+'" height="'+size+'" viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round">'+pathIcon[i]+'</svg>';
const btn=(act,key,content,cl="",extra="")=>'<button type="button" class="'+cl+'" data-act="'+act+'" data-key="'+esc(key)+'" '+extra+'>'+content+'</button>';
const a11y=title=>'aria-label="'+esc(title)+'" title="'+esc(title)+'"';
const iconBtn=(act,key,i,label,cl="")=>btn(act,key,ico(i),"iconButton "+cl,a11y(label));
const opt=(v,n,current)=>'<option value="'+esc(v)+'" '+(String(v)===String(current)?"selected":"")+'>'+n+'</option>';
const select=(id,title,options,cl="")=>'<label class="select '+cl+'"><select id="'+id+'" '+a11y(title)+'>'+options+'</select>'+ico("down",14)+'</label>';
const tag=(title,text)=>'<div class="metaLine"><span>'+title+'</span><div>'+text+'</div></div>';
const head=(title,end="")=>'<div class="sectionHead"><h3>'+title+'</h3>'+end+'</div>';
const empty=(s)=>'<p class="empty">'+s+'</p>';
const href=(p,label)=>'<a target="_blank" rel="noopener noreferrer" href="'+esc(p.url)+'">'+label+' '+ico("external",13)+'</a>';
const sourceBtn=k=>btn("source",k,shortSource(k)+" "+get(k).year,"cite");
const severity=e=>e.knowledge==="C"?"openQuestion":"hypothesis";
const eventBtn=e=>btn("event",e.id,level(e)+'<span>'+tr(e.title)+'</span>'+ico("next",14),"eventRow");
function scopedEvents(k){
  return D.events.filter(e=>e.taxa.includes(k));
}
const placements=(k,tid=S.tid)=>D.placements.filter(p=>p.tree===tid && p.nodes.includes(k));
const activeEvents=()=>D.events.filter(e=>S.filter==="all"||e.level===Number(S.filter));
const shownP=k=>placements(k).filter(p=>activeEvents().some(e=>e.id===p.event));
function leg(shape,txt){return '<span class="legend"><b class="'+shape+'"></b>'+txt+'</span>'}
function note(text){return '<div class="note">'+ico("info",15)+'<span>'+text+'</span></div>'}
function notice(msg){$("#notice").textContent=msg;clearTimeout(notice.timer);notice.timer=setTimeout(()=>$("#notice").textContent="",2700)}
function trailText(n){
  let ts=tipIds(n.id);
  return ts.length<=1?sName(n):caption(ts[0])+" + "+caption(ts[ts.length-1])+(ts.length>2?t(" 等 "+ts.length+" 项"," · "+ts.length+" tips"):"");
}
function experimentalName(id){
  const n=get(id);
  if(n.rank)return sci(id);
  const shown=tipIds(id).filter(k=>!get("ma10."+k).extra||S.labExtra.includes(k));
  return shown.map(sci).join(" + ");
}
function titleBlock(title,latin,nav=""){
  return '<div class="titleBlock"><div><div class="crumb">'+nav+'</div><div class="titleLine"><h1>'+title+'</h1><em>'+latin+'</em></div></div></div>';
}
function evidenceHTML(keys){
 return uniq(keys).map(k=>{
    const e=get(k),src=get(e.source);
    return '<article class="evidence"><div>'+sourceBtn(src.id)+'<small class="'+esc(e.stance)+'">'+stance(e.stance)+' · '+basis(e.basis)+'</small></div><p>'+tr(e.note)+'</p><div class="locator">'+esc(e.where)+'</div></article>';
 }).join("");
}
