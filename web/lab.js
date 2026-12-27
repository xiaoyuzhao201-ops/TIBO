function smallTree(tid,keep,witness=null){
 const r=root(tid), leafLabels=tid.startsWith("h"), full=!!witness;
 const all=[],ends=[];
 function visit(n){
    let children=kids(n.id).map(visit).filter(Boolean);
    if(n.taxon&&!keep.includes(n.taxon))return null;
    if(!n.taxon&&children.length<2)return children[0]||null;
    const item={n,children,key:EID(n),depth:children.length?1+Math.max(...children.map(k=>k.depth)):0};
    if(!children.length)ends.push(item);
    all.push(item);return item;
 }
 const top=visit(r);
 if(!top)return "";
 const mobile=full&&innerWidth<=600;
 const width=mobile?425:full?650:398, end=mobile?205:full?365:196, gap=full?39:Math.min(38,Math.max(19,300/ends.length)), h=gap*ends.length+20;
 let svg="",dots="",labels="";
 const isMarine=p=>p.n.taxon?obs(p.n.taxon,"habitat")?.value==="marine":witness?.marine.includes(p.key);
 ends.forEach((p,i)=>p.y=10+gap*(i+.5));
 for(let p of all){
    const {n,children,key}=p;
    if(children.length)p.y=(children[0].y+children.at(-1).y)/2;
    p.x=17+(end-17)*(1-p.depth/Math.max(top.depth,1));
    const shade=full?(isMarine(p)?"#137268":"#7c8fa0"):"#456856";
    for(let c of children){
        const turn=isMarine(c)?"#137268":"#7c8fa0";
        svg+='<path d="M'+p.x+' '+p.y+'V'+c.y+'H'+c.x+'" fill="none" stroke="'+shade+'" stroke-width="2" '+(c.n.extra?'stroke-dasharray="4 4"':"")+'/>';
        if(full&&Boolean(isMarine(c))!==Boolean(isMarine(p))){
          const x=(p.x+c.x)/2, gain=!!isMarine(c);
          svg+='<path d="M'+x+' '+c.y+'H'+c.x+'" fill="none" stroke="'+turn+'" stroke-width="2"/>';
          dots+='<circle cx="'+x+'" cy="'+c.y+'" r="10" fill="'+(gain?"#14675d":"#a6612c")+'"/>'+svgtext(x,c.y+5,gain?"+":"−","direction",'text-anchor="middle"');
        }
    }
    dots+='<circle cx="'+p.x+'" cy="'+p.y+'" r="'+(children.length?3.7:4.6)+'" stroke="'+shade+'" stroke-width="1.8" fill="'+(children.length?"#fffef9":shade)+'"/>';
    if(n.taxon)labels+=svgtext(end+14,p.y+5,leafLabels?name(n.taxon):esc(get(n.taxon).latin),"mini"+(get(n.taxon).rank==="species"?" italic":""),'style="font-size:'+(mobile?16:full?17:13.5)+'px"');
 }
 return '<svg class="miniTree" role="img" aria-label="'+tr(get(tid).title)+'" viewBox="0 0 '+width+' '+h+'">'+svg+dots+labels+'</svg>';
}
function versionPanel(other){
 const id=S.tid, roll=id.startsWith("h")?["h0","h1","h2"]:id.startsWith("ma")?["ma10","ma07","ch18"]:id==="ch18"?["ch18","ma10","ma07"]:[id];
 let text=sectionTitle(t("研究树","Study trees"),t("比较树版本","Compare trees"));
 if(roll.length===1){
    const r=root(id);
    text+=note(t("此视图有两套定年情景，拓扑一致。下表比较同一节点在两种最大年龄约束下的估计。","The two calibrations share the same topology. Compare the same nodes under different crown constraints."))+
      head(t("冠节点","Crown node"))+timeHTML(r)+'<div class="tableWrap"><table><thead><tr><th>'+t("共同祖先的后代范围","Descendants")+'</th><th>154 Ma</th><th>247 Ma</th></tr></thead><tbody>'+
       nodesOf(id).filter(n=>n.parent&&!n.taxon).map(n=>'<tr><td>'+btn("node",n.id,trailText(n),"textlink")+'</td>'+n.times.map(a=>'<td>'+fixed(a.estimate,2)+' Ma</td>').join("")+'</tr>').join("")+'</tbody></table></div>'+
       sourceBtn("zenodo")+btn("tree","h0",t("另看三种竞争拓扑","Explore the three hypotheses")+ico("arrow"),"jumplink");
    return panel(text,true);
 }
 const options=roll.filter(s=>s!==id), otherId=options.includes(other)?other:options[0];
 const common=tipIds(root(id).id).filter(x=>tip(otherId,x));
 text+='<div class="twoFigures">'+[id,otherId].map((k,i)=>'<div><b>'+(i?select("versionChoice",t("对照版本","Compare with"),options.map(x=>opt(x,tr(get(x).title),otherId)).join("")):tr(get(k).title))+'</b>'+
       smallTree(k,common)+'<p>'+tr(get(k).description)+'</p>'+sourceBtn(get(get(k).evidence[0]).source)+'</div>').join("")+'</div>';
 const inCommon=n=>tipIds(n.id).filter(k=>common.includes(k)).sort();
 const clades=k=>uniq(nodesOf(k).map(inCommon).filter(g=>g.length>1 && g.length<common.length).map(g=>g.join(",")));
 const delta=clades(id).filter(k=>!clades(otherId).includes(k)).length+clades(otherId).filter(k=>!clades(id).includes(k)).length;
 text+=head(t("共同取样下的差异","Differences on common tips"))+
   '<p>'+t("仅显示 "+common.length+" 个共有末端。两树独有的非平凡有根支系合计 "+delta+" 个。","Showing "+common.length+" shared tips. "+delta+" nontrivial rooted clades occur in one tree only.")+'</p>';
 if(id.startsWith("h"))text+=evidenceHTML(["chen.au"])+metricHTML("h0.pair").replace('<div class="scores">','<h3>H0 · Araceae + Core</h3><div class="scores">');
 else text+=note(t("修剪后对应同一组后代，不保证原分支或事件相同。这里只对照拓扑。","Matching tips after pruning do not establish identical original branches or events. Only topology is compared."));
 text+=btn("tree",otherId,t("浏览对照树","Open other tree")+ico("arrow"),"primary");
 panel(text,true);
}
function labPage(){
 const optTip=["s05","s07","s08"];
 const q=experiments.find(r=>r.extra.join()==S.labExtra.join()&&String(r.root)===String(S.labRoot)&&""+r.gain+r.loss===S.labCost);
 const witness=q.witnesses[S.caseIndex]||q.witnesses[0];
 const group=(title,content)=>'<fieldset><legend>'+title+'</legend>'+content+'</fieldset>';
 const extras=optTip.map(k=>'<label class="checkbox"><input type="checkbox" class="labExtra" value="'+k+'" '+(S.labExtra.includes(k)?"checked":"")+'>'+sci(k)+'</label>').join("");
 const intro=titleBlock(t("几次回到海洋？","How many returns to the sea?"),"Fig. 02",t("取样实验  /  离散祖态","Sampling experiment  /  Ancestral states"));
 return intro+'<div class="lab"><div class="controls"><h2>'+t("改变模型假设","Change the assumptions")+'</h2>'+
     '<p>'+t("以图 2 的七个样本为起点，加入作者补绘的淡水支。固定拓扑，仅比较海生与非海生。","Start with seven samples in Fig. 2. Add the authors’ freshwater tips. The topology is fixed and habitat is binary.")+'</p>'+
     group(t("淡水补样","Extra freshwater tips"),extras+btn("labSet","none",t("仅看主树","Backbone only"),"textlink")+btn("labSet","all",t("全部加入","Add all"),"textlink"))+
     group(t("取样根的状态","Root state"),select("labRoot",t("根状态","Root"),[[0,t("非海生","Non-marine")],[1,t("海生","Marine")],["null",t("不固定","Free")]].map(([k,v])=>opt(k,v,S.labRoot)).join("")))+
     group(t("入海与退出的代价","Cost of gain versus loss"),select("labCost",t("代价","Cost"),["11","21","12"].map(k=>opt(k,k[0]+" ∶ "+k[1]+"   "+(k==="11"?t("等代价","Equal costs"):k==="21"?t("入海更难","Costlier gains"):t("退出更难","Costlier losses")),S.labCost)).join("")))+
     btn("labSet","reset",t("恢复默认设置","Reset"),"outline")+'</div>'+
     '<div class="experiment"><div class="resultBar">'+[[7+q.extra.length,t("末端","Tips")],[q.enumerated,t("状态组合","Assignments")],[q.cost,t("最小代价","Min. cost")],[q.witnesses.length,t("并列最优解","Optima")]].map(([a,b])=>'<div><strong>'+a+'</strong><small>'+b+'</small></div>').join("")+'</div>'+
     '<div class="variants">'+q.witnesses.map((w,i)=>btn("witness",i,t("解 ","History ")+(i+1)+"  ·  "+w.gains.length+t(" 次入海 / "," gains / ")+w.losses.length+t(" 次退出"," losses"),w===witness?"active":"")).join("")+'</div>'+
     smallTree("ma10",[...tipIds("ma07.root"),...q.extra],witness)+
     '<div class="labLegend">'+leg("sea",t("海生","Marine"))+leg("fresh",t("非海生","Non-marine"))+'<span>＋ '+t("入海","Gain")+'</span><span>− '+t("退出","Loss")+'</span></div>'+
     '<div class="traceBox">'+[["gains",t("入海","Gains")],["losses",t("退出","Losses")]].map(([a,b])=>tag(b,witness[a].map(k=>experimentalName(k)).join("  ·  ")||t("无","None"))).join("")+'</div>'+
     note(t("这些是条件最简解。解的个数没有概率意义，不能用它判定真实的起源次数。","These are conditional optima. Counts are not probabilities and cannot establish the historical number of origins."))+'</div></div>'+
     '<div class="labFoot"><div><h3>'+t("为什么会有多个解？","Why can histories tie?")+'</h3><p>'+t("固定根为非海生且代价相等，七个样本的最简解有一次入海和一次退出。补入三条淡水支后，三进零退与二进一退都需要三步。论文的三支解释还参考了更广的谱系背景。","With a non-marine root and equal costs, the seven-tip optimum has one gain and one loss. With ten tips, three gains tie with two gains and one loss. The published interpretation uses broader evidence.")+'</p>'+sourceBtn("ma")+'</div><div><h3>'+t("如何复核","Reproducibility")+'</h3><p>'+t("枚举所有内部节点的二元状态，再用动态规划独立核对最小代价和解数。72 个情景共检查 10,368 个赋值。","Exhaustive enumeration and a separate dynamic program agreed on cost and counts across 72 settings and 10,368 assignments.")+'</p>'+btn("download","experiments",ico("save")+t("导出实验结果","Export results"),"outline")+'</div></div>';
}
