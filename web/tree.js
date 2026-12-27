/* SVG branches use parent–child edges, including a separate hit area per edge.
   Time calculations never infer ages from the ordering of taxa on screen. */
function treeBar(){
 const n=tips(S.tid).length,dated=!!root(S.tid).times,ma=S.tid.startsWith("ma");
 const toggle=dated?'<div class="segments">'+[["tree","tree",t("拓扑","Topology")],["time","clock",t("年代","Time")]].map(([v,ic,tx])=>btn("axis",v,ico(ic)+tx,S.axis===v?"active":"")).join("")+'</div>':"";
 const filters= ma?'<div class="filter">'+ico("filter")+select("eventFilter",t("筛选树上事件","Filter events"),opt("all",t("全部事件","All events"),S.filter)+[1,2,3,4].map(v=>opt(v,"L"+v+" · "+levelText(v),S.filter)).join(""))+'</div>':"";
 const extra=S.axis==="time"?'<div class="timebar">'+(root(S.tid).times.length>1?select("model",t("校准模型","Calibration"),root(S.tid).times.map((a,i)=>opt(i,a.model,S.model)).join("")):'<strong>BEAST</strong>')+
  '<label>'+t("距今","Age")+' <output id="ago">'+(S.slice===null?"—":S.slice)+'</output> Ma</label><input '+a11y(t("地质时间切片","Time slice"))+' id="slice" type="range" min="0" step="0.1" max="'+fixed(age(root(S.tid)).estimate)+'" value="'+(S.slice??0)+'">'+btn("sliceOff","",t("清除","Clear"),"textlink")+'</div>':"";
 return '<div class="treeHeader"><div class="treeSelect">'+ico("tree",19)+select("treeSelect",t("选择研究树","Study tree"),D.trees.map(x=>opt(x.id,tr(x.title)+" · "+tips(x.id).length,S.tid)).join(""))+'</div><div class="treeTools">'+toggle+filters+btn("versions","",ico("layers",16)+t("版本比较","Versions"),"minor")+'</div></div>'+extra;
}
function treeFoot(){
 const ma=S.tid.startsWith("ma");
 let legends=ma?leg("sea",t("海生","Marine"))+leg("fresh",t("淡水","Freshwater"))+
    leg("wgd",t("基因组事件","Genome event"))+leg("origin",t("海生谱系","Marine lineage"))+
    (S.tid==="ma10"?leg("dash",t("补绘支","Illustrative")):""):
    leg("joint",t("祖先节点","Ancestor"))+(nodesOf(S.tid).some(n=>n.disputed)?leg("dispute",t("有争议","Disputed")):"");
 if(D.reticulations.some(r=>r.tree===S.tid))legends+=leg("minorEdge",t("次要继承","Minor inheritance"));
 return '<div class="treeFoot"><div class="legends">'+legends+'</div><div class="zoom">'+iconBtn("zoom","out","minus",t("缩小","Zoom out"))+'<output id="zoomValue">'+Math.round(S.zoom*100)+'%</output>'+iconBtn("zoom","in","plus",t("放大","Zoom in"))+iconBtn("zoom","reset","fit",t("还原视图","Reset view"))+'</div></div>';
}
function treeSection(){
 return '<section class="canvas" id="canvas">'+treeBar()+'<div id="viewport" tabindex="0" '+a11y(t("系统树，可拖动","Pan the tree"))+'></div>'+treeFoot()+'</section>';
}
function treePage(){
 const panelTitle=tree().scope==="order"?t("被子植物","Angiosperms"):t("泽泻目","Alismatales");
 const title=S.tid.startsWith("ma")?t("海草的多次起源","Multiple origins of seagrasses"):tr(tree().title);
 const crumb=btn("tree","pa70",t("被子植物","Angiosperms"))+ico("next",12)+btn("tree","pa14",t("泽泻目","Alismatales"))+ico("next",12)+esc(tree().short);
 return '<div class="intro">'+titleBlock(title,zh()?(tree().scope==="order"?"Angiosperms":"Alismatales"):"",crumb)+
    '<div class="actions">'+searchBox()+btn("compare","",ico("compare",18)+t("类群比较","Compare")+(S.compare.length?' ('+S.compare.length+')':''),"primary")+'</div></div>'+
    '<div class="workarea">'+treeSection()+'<aside id="inspector"></aside></div>'+
    '<div class="below"><div>'+sourceBtn(get(tree().evidence[0]).source)+' <span>'+tr(tree().description)+'</span></div>'+btn("guide","",ico("info")+t("读图说明","Guide"),"textlink")+'</div>';
}
function geometry(){
 const box=$("#viewport"), r=root(S.tid),points=[], terminals=[];
 const collect=(n,depth)=>{
    let p={id:n.id,n,depth};points.push(p);
    p.kids=S.collapsed.has(n.id)?[]:kids(n.id).map(x=>collect(x,depth+1));
    if(!p.kids.length) terminals.push(p);
    return p;
 };
 const rp=collect(r,0);
 const time=S.axis==="time", scale=S.zoom, width=Math.max(box.clientWidth,300), compact=width<540;
 const w=Math.floor(width*scale), textWidth=(compact?Math.min(205,width*.51):width<700?224:284)*scale, left=(compact?15:32)*scale,right=w-textWidth;
 const top=(time?52:maHeight())*scale, bottom=(S.tid.startsWith("ma")?26:19)*scale;
 function maHeight(){return S.tid.startsWith("ma")?28:21}
 const minimum=({ma10:42,ma07:46,pa14:26,pa70:31,ch18:24})[S.tid]||52;
 const h=Math.ceil(Math.max(box.clientHeight*scale,minimum*(terminals.length-1)*scale+top+bottom));
 const gap=Math.min(115*scale,(h-top-bottom)/Math.max(1,terminals.length-1));
 const offset=top+(h-top-bottom-gap*(terminals.length-1))/2;
 terminals.forEach((p,i)=>p.y=offset+i*gap);
 function position(p){
   p.kids.forEach(position);
   p.height=p.kids.length?1+Math.max(...p.kids.map(c=>c.height)):0;
   if(p.kids.length)p.y=(p.kids[0].y+p.kids.at(-1).y)/2;
 }
 position(rp);
 let fullAge=age(r)?.estimate||0;
 for(let p of points){
    let f=time?1-age(p.n).estimate/fullAge:1-p.height/Math.max(1,rp.height);
    p.x=left+f*(right-left);
 }
 return {rp,points,w,h,left,right,top,bottom,gap,fullAge,scale};
}
const svgtext=(x,y,str,cl,attrs="")=>'<text x="'+x+'" y="'+y+'" class="'+cl+'" '+attrs+'>'+str+'</text>';
function svgButton(action,key,label,body,cl=""){
 return '<g class="hit '+cl+'" data-act="'+action+'" data-key="'+esc(key)+'" tabindex="0" role="button" aria-label="'+esc(label)+'"><title>'+esc(label)+'</title>'+body+'</g>';
}
function drawTree(){
 const box=$("#viewport");if(!box)return;
 const {points,w,h,left,right,fullAge,scale,gap}=geometry();
 const time=S.axis==="time", ma=S.tid.startsWith("ma"), related=new Set(path(S.node));
 const selected=S.compare.map(k=>tip(S.tid,k)?.id);
 let bg="",edges="",interactive="",marks="",labels="",ncut=0, axis="",compact=w/scale<540;
 const cut=time && S.slice!==null?left+(1-S.slice/fullAge)*(right-left):null;
 if(time){
    const step=Math.ceil(fullAge/(Math.max(3,Math.floor((right-left)/(72*scale)))*10))*10;
    for(let a=0;a<=fullAge;a+=step){
        const x=right-(right-left)*a/fullAge;
        bg+='<path class="grid" d="M'+x+' '+(34*scale)+'V'+(h-8)+'"/>';axis+=svgtext(x,22*scale,a+(compact?"":" Ma"),"tick",'text-anchor="middle"');
    }
 }
 const pBy=new Map(points.map(p=>[p.id,p]));
 const focused=pBy.get(S.node);
 if(focused&&!focused.kids.length){
    bg+='<rect class="focusRow" x="'+(right-12*scale)+'" y="'+(focused.y-Math.min(gap*.47,23*scale))+'" width="'+(w-right-2*scale)+'" height="'+Math.min(gap*.94,46*scale)+'" rx="'+(4*scale)+'"/>';
 }
 for(let p of points){
    const {id,n,x,y}=p,parent=pBy.get(n.parent), isFocus=id===S.node;
    const leaf=n.taxon?get(n.taxon):null, matched=leaf&&scopedEvents(n.taxon).some(e=>String(e.level)===S.filter);
    const muted=S.filter!=="all" && leaf && !matched;
    const sty=related.has(id)?" accent":"";
    if(parent){
        let d="M"+parent.x+" "+parent.y+"V"+y+"H"+x;
        let cls=(n.extra?" extra":"")+(n.disputed?" disputed":"")+sty;
        edges+='<path class="edge'+sty+'" d="M'+parent.x+" "+parent.y+"V"+y+'"/><path class="edge'+cls+'" d="M'+parent.x+" "+y+"H"+x+'"/>';
        const hit='<rect class="edgeHit" x="'+parent.x+'" y="'+(y-8)+'" width="'+(x-parent.x)+'" height="16" fill="transparent"/>';
        interactive+=svgButton("branch",id,t("查看分支","Branch")+" · "+n.label[S.lang],hit+'<path class="wideHit" d="M'+parent.x+" "+y+"H"+x+'"/>',"branch");
        if(cut!==null && age(parent.n).estimate>S.slice && age(n).estimate<=S.slice){
           ncut++;marks+='<circle class="cutNode" cx="'+cut+'" cy="'+y+'" r="'+(4*scale)+'"/>';
        }
        const positions=shownP(id);
        positions.forEach((p,i)=>{
            const e=get(p.event),mx=parent.x+(x-parent.x)*(i+1)/(positions.length+1), tag=e.kind==="wgt"?"WGT":e.kind==="wgd"?"WGD":"";
            const symbol=p.mode==="lineage"?'<path d="M-5 -5L5 0 -5 5Z" fill="'+colors[4]+'"/>':'<path d="M0 -6 6 0 0 6 -6 0Z" fill="'+colors[1]+'"/>';
            marks+=svgButton("event",e.id,e.title[S.lang],'<g transform="translate('+mx+','+y+') scale('+scale+')"><circle r="10" fill="transparent"/>'+symbol+(tag&&(!compact||w/scale>330)?svgtext(0,-11,tag,"markText",'text-anchor="middle"'):"")+'</g>',"mark");
        });
    }
    if(!p.kids.length){
        const info=leaf&&obs(n.taxon,"habitat"), isCollapsed=!leaf;
        const selectedTip=selected.includes(id), hasLabel=ma && leaf;
        let sub="";
        if(hasLabel){
          let fam=get(leaf.family);
          sub=(withZh(n.taxon)?name(n.taxon)+" · ":"")+tr(fam.label);
        }
        const latin=isCollapsed?t("收起的类群","Collapsed clade")+" · "+tipIds(id).length:esc(leaf.latin);
        const bud=info?(info.value==="marine"?"marineBud":"freshBud"):"plainBud";
        const maxLabel=(w-right)/scale-(compact?26:46);
        const font=Math.min(compact?14:leaf?.rank==="species"?17:15, maxLabel/(Math.max(1,latin.length)*.46));
        const shift=hasLabel?-3.5:5;
        let stem=!time||x>=right?"":'<path class="leader" d="M'+x+" "+y+"H"+right+'"/>';
        const shape=isCollapsed?'<path d="M-6 -6L6 0 -6 6Z" fill="#336347"/>':'<circle r="5" class="'+bud+'"/>';
        let fragment='<rect y="-'+Math.min(23,gap/2/scale)+'" x="-10" rx="4" width="'+((w-right)/scale-3)+'" height="'+Math.min(46,gap/scale)+'" fill="transparent"/>'+
           (isFocus?'<circle r="9" class="ring"/>':"")+shape+
           svgtext(compact?11:16,shift,latin,"tipName"+(leaf?.rank==="species"?" italic":""),'style="font-size:'+font+'px"')+
           (sub?svgtext(compact?11:16,14,sub,"tipMeta"):"")+
           (selectedTip?svgtext((w-right)/scale-(compact?15:28),5,"✓","checked"):"");
        labels+=stem+svgButton(isCollapsed?"toggleNode":"node",id,isCollapsed?t("展开","Expand"):leaf.latin,
               '<g transform="translate('+right+','+y+') scale('+scale+')">'+fragment+'</g>',
               "terminal"+(isFocus?" chosen":"")+(muted?" muted":""));
    }else{
        const cls="junction"+(isFocus?" chosen":"")+(n.disputed?" disputed":"")+sty;
        labels+=svgButton("node",id,n.label[S.lang]+t(" · 双击折叠"," · double-click to collapse"),'<g transform="translate('+x+','+y+') scale('+scale+')"><circle r="9" fill="transparent"/>'+
         (isFocus?'<circle r="10" class="ring"/>':"")+'<circle r="4.4" class="point"/>'+(n.disputed?svgtext(0,-11,"?","query",'text-anchor="middle"'):"")+'</g>',cls);
    }
 }
 for(const r of D.reticulations.filter(r=>r.tree===S.tid)){
    const a=pBy.get(r.donor),b=pBy.get(r.recipient);
    if(!a||!b)continue;
    const u=pBy.get(a.n.parent),v=pBy.get(b.n.parent);
    const start=u.x+.34*(a.x-u.x),end=v.x+.6*(b.x-v.x),mid=(a.y+b.y)/2;
    const curve="M"+start+" "+a.y+" C"+start+" "+mid+" "+end+" "+mid+" "+end+" "+b.y;
    const shape='<path class="netHit" d="'+curve+'"/><path class="netLine" d="'+curve+'"/>'+
       '<path class="netTip" d="M-5 -9L0 0 5 -9Z" transform="translate('+end+','+b.y+') scale('+scale+')"/>'+
       svgtext((start+end)/2+12*scale,mid-10*scale,"γ = "+r.gamma,"gamma");
    marks+=svgButton("network",r.id,r.note[S.lang],shape,"network");
 }
 if(cut!==null)edges+='<path class="cut" d="M'+cut+' '+(30*scale)+'V'+(h-6)+'"/>';
 
 const svg='<svg id="treeSvg" width="'+w+'" height="'+h+'" viewBox="0 0 '+w+' '+h+'" role="group" aria-label="'+tr(tree().title)+'"><g>'+bg+'</g><g>'+edges+'</g><g>'+interactive+'</g><g>'+marks+'</g><g>'+labels+'</g></svg>';
 box.innerHTML=(time?'<svg class="axisTop" width="'+w+'" height="'+(30*scale)+'" style="margin-bottom:-'+(30*scale)+'px" aria-hidden="true">'+axis+'</svg>':"")+svg;
 if($("#zoomValue"))$("#zoomValue").textContent=Math.round(S.zoom*100)+"%";
 if(cut!==null && $("#sliceResult"))$("#sliceResult").textContent=(S.slice>=fullAge?1:ncut)+t(" 条取样谱系"," sampled lineages");
}
function revealNode(){
 const viewport=$("#viewport"),pick=$('#treeSvg [data-key="'+S.node+'"].terminal, #treeSvg [data-key="'+S.node+'"].junction');
 if(!viewport||!pick)return;
 const b=viewport.getBoundingClientRect(),v=pick.getBoundingClientRect();
 if(v.top<b.top+(S.axis==="time"?30*S.zoom:0)||v.bottom>b.bottom||v.left<b.left||v.right>b.right){
    viewport.scrollBy({left:v.x-b.x-(b.width-v.width)*.5,top:v.y-b.y-(b.height-v.height)*.5,behavior:"instant"});
 }
}
function zoomTo(z,point){
 let b=$("#viewport");if(!b)return;
 const old=S.zoom,r=b.getBoundingClientRect(),a=point?point.clientX-r.x:r.width/2,c=point?point.clientY-r.y:r.height/2;
 const x=b.scrollLeft+a,y=b.scrollTop+c;
 S.zoom=Math.max(.72,Math.min(3,Math.round(z*100)/100));
 drawTree();b.scrollLeft=x*S.zoom/old-a;b.scrollTop=y*S.zoom/old-c;
}
function panTree(){
 const box=$("#viewport");if(!box)return;
 let drag=null;
 box.addEventListener("pointerdown",e=>{
    if(e.button!==0||e.pointerType!=="mouse")return;
    drag={x:e.clientX,y:e.clientY,sx:box.scrollLeft,sy:box.scrollTop};
 });
 box.addEventListener("pointermove",e=>{
   if(!drag||!(e.buttons&1))return;
   const dx=drag.x-e.clientX,dy=drag.y-e.clientY;
   if(Math.hypot(dx,dy)>5){
     drag.moved=true;box.setPointerCapture(e.pointerId);
     box.scrollTo({left:drag.sx+dx,top:drag.sy+dy,behavior:"instant"});
   }
 });
 box.addEventListener("pointerup",()=>{drag=null});
 box.addEventListener("pointercancel",()=>{drag=null});
 box.addEventListener("wheel",e=>{
    if(e.ctrlKey||e.metaKey){e.preventDefault();zoomTo(S.zoom*Math.exp(-e.deltaY*.008),e)}
 },{passive:false});
}
