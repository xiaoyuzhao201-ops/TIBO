/** Circular overview of the retained topology. No sampling, regrouping or ordering by name. */
import {t,h,s,$,count,iconButton} from "./lib.js";
import {contains,viewName} from "./models.js";

const turn = Math.PI*2;
export function positions(root,outer=.917) {
  const nodes = [], step=turn/root.size;
  let max=1;
  function walk(n) {
    const depth=n.depth-root.depth;
    max=Math.max(max,depth);
    const item={n,depth,a:((n.first+n.last+1)/2-root.first)*step-Math.PI/2};
    nodes.push(item);
    for (const child of n.children) walk(child);
  }
  walk(root);
  const points=new Map();
  for (const p of nodes) {
    const r=.115+(outer-.115)*p.depth/max;
    points.set(p.n,Object.assign(p,{r,x:r*Math.cos(p.a),y:r*Math.sin(p.a)}));
  }
  return points;
}

export function overview(app) {
  const {tree,modal}=app;
  let root=tree.root, node=app.selected, points, frame=0, hover, labelRadius;
  const choices=app.root===tree.root?[tree.root]:[tree.root,app.root];
  app.showModal(`<div class="overview">
    <div class="radial-map">
      <canvas tabindex="0" aria-label="${t("环形系统树，左右键选择相邻末端，上键选父分支，下键选子分支","Circular tree. Left or right selects adjacent tips. Up selects parent, down selects first child.")}"></canvas>
      <span class="radial-hint" hidden></span>
    </div>
    <section class="radial-info">
      <div class="radial-head"><h2>${t("环形总览","Tree overview")}</h2>
        ${iconButton("dismiss","close",t("关闭","Close"))}</div>
      <p>${h(viewName(tree.key))}</p>
      <div class="radial-scope">${choices.map((r,i)=>`<button data-scope-id="${i}" aria-pressed="${i===0}">${i?t("当前子树","Subtree"):t("全树","All tips")} · ${count(r.size)}</button>`).join("")}</div>
      <div class="radial-selection" aria-live="polite"></div>
      <div class="radial-step">
        ${iconButton("prev-tip","left",t("上一末端","Previous tip"))}
        ${iconButton("next-tip","right",t("下一末端","Next tip"))}
        ${iconButton("clade-up","up",t("父分支","Parent clade"))}
        ${iconButton("clade-down","down",t("首个子支","First child"))}
      </div>
      <p class="radial-guide">${t("点选节点，沿金色路径回看祖先。末端等角排列，半径表示分支层数，枝长不表示时间。分歧与证据见系统树。","Select a node to trace its ancestors in gold. Tips are evenly spaced by angle. Radius shows depth, not time. See the tree for conflicts and evidence.")}</p>
      <button class="btn primary" data-act="locate">${t("在系统树中定位","Locate on tree")} ${s("arrow",16)}</button>
    </section></div>`,"radial-dialog");
  const canvas=$("canvas",modal), hint=$(".radial-hint",modal);
  const base=document.createElement("canvas");
  const ctx=canvas.getContext("2d"), ink=base.getContext("2d");
  const session=new AbortController(), opts={signal:session.signal};
  function edge(context,p) {
    const parent=points.get(p.n.parent);
    if (parent) {
      context.moveTo(parent.r*Math.cos(p.a),parent.r*Math.sin(p.a));
      context.lineTo(p.x,p.y);
    }
    if (!p.n.leaf) {
      const start=points.get(p.n.children[0]).a, end=points.get(p.n.children.at(-1)).a;
      context.moveTo(p.r*Math.cos(start),p.r*Math.sin(start));
      context.arc(0,0,p.r,start,end);
    }
  }
  function draw() {
    const size=canvas.width/2;
    ctx.setTransform(1,0,0,1,0,0);
    ctx.drawImage(base,0,0);
    ctx.setTransform(size,0,0,size,size,size);
    const current=hover || node;
    const point=points.get(current);
    const start=(current.first-root.first)/root.size*turn-Math.PI/2;
    const stop=start+current.size/root.size*turn;
    ctx.beginPath();
    ctx.arc(0,0,.968,start,stop);
    ctx.strokeStyle="#ffd69a";
    ctx.lineWidth=.012;
    ctx.stroke();
    if (current!==root && !current.leaf) {
      ctx.beginPath();
      function subtree(n) {
        edge(ctx,points.get(n));
        for (const c of n.children) subtree(c);
      }
      subtree(current);
      ctx.strokeStyle="#ffcf8e";
      ctx.lineWidth=current.size>600 ? .0023 : .004;
      ctx.stroke();
    }
    let p=point;
    ctx.beginPath();
    ctx.moveTo(p.x,p.y);
    while (p.n!==root) {
      const a=p.a;
      p=points.get(p.n.parent);
      ctx.lineTo(p.r*Math.cos(a),p.r*Math.sin(a));
      ctx.arc(0,0,p.r,a,p.a,a>p.a);
    }
    ctx.lineWidth=.009;
    ctx.strokeStyle="#ffcd83";
    ctx.stroke();
    if (current.leaf && !labelRadius) {
      ctx.save();
      ctx.setLineDash([.009,.014]);
      ctx.lineWidth=.003;
      ctx.beginPath();
      ctx.moveTo(point.x,point.y);
      ctx.lineTo(.968*Math.cos(point.a),.968*Math.sin(point.a));
      ctx.stroke();
      ctx.restore();
    }
    ctx.beginPath();
    ctx.arc(point.x,point.y,.018,0,turn);
    ctx.fillStyle="#ffce88";ctx.fill();
    ctx.lineWidth=.004;ctx.strokeStyle="#183b46";ctx.stroke();
  }
  // The dotted leaders point to labels. The actual branches end at their markers.
  function tipNames() {
    const fontSize=Math.max(12,canvas.clientWidth*.024)*2/canvas.clientWidth;
    for (const p of points.values()) {
      if (!p.n.leaf) continue;
      ink.save();
      ink.rotate(p.a);
      ink.beginPath();ink.moveTo(p.r+.02,0);ink.lineTo(labelRadius-.028,0);
      ink.setLineDash([.006,.015]);ink.strokeStyle="#71939c";ink.lineWidth=.003;ink.stroke();
      ink.translate(labelRadius,0);
      const flip=Math.cos(p.a)<0;
      if (flip) ink.rotate(Math.PI);
      ink.textAlign=flip?"right":"left";ink.textBaseline="middle";
      const name=tree.label(p.n);
      const latin=name===p.n.name;
      ink.font=latin ? `italic ${fontSize}px Georgia,serif` : `${fontSize}px system-ui,sans-serif`;
      const short=latin ? name.replace(/^([A-Z])[a-z]+ (?=[a-z])/,"$1. ") : name;
      let label=short;
      while (label.length && ink.measureText(label+(label===short?"":"…")).width>.94-labelRadius)
        label=label.slice(0,-1);
      ink.fillStyle="#edf2f3";
      ink.fillText(label+(label===short?"":"…"),0,0);
      ink.restore();
    }
  }
  function render() {
    const size=Math.ceil(canvas.clientWidth*Math.min(3,Math.max(devicePixelRatio,2)));
    if (!size) return;
    labelRadius=root.size<=24 && canvas.clientWidth>245 ? (canvas.clientWidth<440 ? .53 : .606) : 0;
    points=positions(root,labelRadius ? labelRadius-.07 : .917);
    canvas.width=canvas.height=base.width=base.height=size;
    const r=size/2;
    ink.setTransform(r,0,0,r,r,r);
    ink.fillStyle="#204955";ink.fillRect(-1,-1,2,2);
    ink.beginPath();ink.arc(0,0,.968,0,turn);
    ink.strokeStyle="#87aab2";ink.lineWidth=.002;ink.stroke();
    ink.beginPath();
    for (const p of points.values()) edge(ink,p);
    ink.strokeStyle="#d6eef0";
    ink.lineWidth=root.size>1800 ? .0018 : root.size>120 ? .003 : .005;
    ink.stroke();
    if (root.size<=120) {
      for (const p of points.values()) {
        ink.beginPath();ink.arc(p.x,p.y,p.n.leaf ? .011 : .009,0,turn);
        ink.fillStyle=p.n.leaf?"#edf2f3":"#204955";ink.fill();
        ink.lineWidth=.004;ink.stroke();
      }
    }
    if (labelRadius) tipNames();
    draw();
  }
  function select(n) {
    if (!points.has(n)) return;
    hover=null;node=n;hint.hidden=true;
    const name=tree.label(n,true);
    $(".radial-selection",modal).innerHTML=`<code>${h(n.id)}</code><h3>${h(name)}</h3>
      ${n.leaf && name!==n.name?`<i>${h(n.name)}</i>`:""}
      <p>${count(n.size)} ${t("个取样末端","sampled tips")}</p>`;
    $('[data-act="locate"]',modal).dataset.id=n.id;
    $('[data-act="clade-up"]',modal).disabled=n===root;
    $('[data-act="clade-down"]',modal).disabled=n.leaf;
    draw();
  }
  function scope(i) {
    root=choices[i];
    for (const b of modal.querySelectorAll("[data-scope-id]")) b.setAttribute("aria-pressed",+b.dataset.scopeId===i);
    hover=null;
    if (!contains(root,node)) node=app.selected;
    render();select(node);
    if (app.plot.motion.matches && modal.open && modal.querySelector(".radial-scope :focus")) {
      canvas.animate([{opacity:.35,transform:"scale(.975)"},{opacity:1,transform:"none"}],
        {duration:310,easing:"ease-out"});
    }
  }
  function step(action) {
    const adjacent=i=>tree.leaves[root.first+((i-root.first+root.size)%root.size)];
    const next={"prev-tip":adjacent(node.first-1),"next-tip":adjacent(node.last+1),
      "clade-up":node.parent,"clade-down":node.children[0]};
    select(next[action]);
  }
  function nearest(e) {
    const rect=canvas.getBoundingClientRect(), x=(e.clientX-rect.left)/rect.width*2-1, y=(e.clientY-rect.top)/rect.height*2-1;
    const radius=Math.hypot(x,y);
    if (labelRadius && radius>=labelRadius-.02 && radius<.945) {
      const angle=(Math.atan2(y,x)+Math.PI/2+turn)%turn;
      const i=Math.floor(angle*root.size/turn);
      const offset=angle-(i+.5)*turn/root.size;
      if (Math.abs(offset*radius)*rect.width<34) return tree.leaves[root.first+i];
    }
    // Hit nodes, never the blank background. Allow a larger contact area for touch.
    let best=((e.pointerType==="touch"?18:11)*2/rect.width)**2, hit;
    for (const p of points.values()) {
      const d=(p.x-x)**2+(p.y-y)**2;
      if (d<best) {hit=p.n;best=d;}
    }
    return hit;
  }
  canvas.addEventListener("pointermove",e=>{
    if (frame || e.pointerType==="touch") return;
    frame=requestAnimationFrame(()=>{
      frame=0;
      const n=nearest(e);
      if (n===hover) return;
      hover=n;
      hint.hidden=!hover;
      if (hover) hint.textContent=tree.label(hover,true)+" · "+count(hover.size);
      draw();
    });
  },opts);
  canvas.addEventListener("pointerleave",()=>{
    cancelAnimationFrame(frame);frame=0;hover=null;hint.hidden=true;draw();
  },opts);
  canvas.addEventListener("click",e=>select(nearest(e)),opts);
  canvas.addEventListener("keydown",e=>{
    const action={ArrowLeft:"prev-tip",ArrowRight:"next-tip",ArrowUp:"clade-up",ArrowDown:"clade-down"}[e.key];
    if (action) {e.preventDefault();step(action);}
  },opts);
  $(".radial-info",modal).addEventListener("click",e=>{
    const button=e.target.closest("button");
    if (!button) return;
    if (button.dataset.scopeId!=null) scope(+button.dataset.scopeId);
    if (button.closest(".radial-step")) {e.stopPropagation();step(button.dataset.act);}
  },opts);
  scope(0);
  const resize=new ResizeObserver(render);
  resize.observe(canvas);
  modal.addEventListener("close",()=>{
    session.abort();resize.disconnect();cancelAnimationFrame(frame);
  },{once:true});
}
