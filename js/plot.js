/** A focusable rectangular cladogram with a virtualized viewport. */
import {t, tx, lang, s, h, count, pct, clamp, dec, $, iconButton} from "./lib.js";
import {ancestors, contains} from "./models.js";

export function initiallyOpen(root, current, budget=17) {
  const open = new Set([root]);
  let tips = root.children.length;
  if (root.size <= budget) {
    const stack = [...root.children];
    while (stack.length) {
      const n = stack.pop();
      if (!n.leaf) {open.add(n); stack.push(...n.children);}
    }
    return open;
  }
  for (const n of ancestors(current)) {
    if (n!==root && contains(root,n) && !n.leaf && (n!==current || n.children.length<=budget)) {
      open.add(n); tips += n.children.length-1;
    }
  }
  const waiting = [...root.children];
  while (waiting.length && tips < budget) {
    const n = waiting.shift();
    if (n.leaf) continue;
    if (!open.has(n) && (tips+n.children.length-1>budget || n.children.length > 8)) continue;
    if (!open.has(n)) tips += n.children.length-1;
    open.add(n);
    waiting.push(...n.children);
  }
  return open;
}

export function legend(tree) {
  const dot = (cls,label) => `<span class="key"><i class="key-dot ${cls}"></i>${label}</span>`;
  const cap = tree.anchor ?
    dot("deep", t("严格复核","Strict review")) + dot("empty",t("其他分支","Other clade")) +
      dot("cross",t("发表树分歧","Conflict")) :
    tree.dated ? dot("deep",t("分化节点","Divergence")) +
      dot("cut",t("穿越切面","At cut")) :
    tree.layer?.whole ? dot("deep",t("严格层保留","Also strict"))+dot("empty",t("其他分支","Other clade"))+
      dot("cross",t("锚点有分歧","Anchor conflict")) :
    tree.joint ? dot("deep",t("跨版稳定","Stable"))+dot("empty",t("其他分支","Other clade")) :
    tree.g11 ? dot("deep",t("留出稳定","Held-out")) + dot("cross",t("发表树分歧","Conflict")) :
    dot("deep",t("分支节点","Clade")) + (tree.root.eventCount ? dot("event",t("关联事件","Event")) : "");
  const reticulation = tree.network.length ? `<span class="key network-key">⇢ ${t("次要继承","Minor inheritance")}</span>`:"";
  return cap + reticulation + `<span class="key last">${tree.dated ? t("距今百万年","Ma ago") : t("枝长不表示时间","Topology only")}</span>`;
}
export function chartButtons() {
  return `<div class="zoom-tools">${iconButton("minus","minus",t("缩小","Zoom out"))}<button class="readout" data-act="fit" title="${t("适合视窗","Fit to view")}">100%</button>${iconButton("plus","plus",t("放大","Zoom in"))}${iconButton("reset","fit",t("恢复展开与比例","Reset layout"))}</div>`;
}

export class Plot {
  constructor(app,area) {
    this.app = app;
    this.tree = app.tree;
    this.area = area;
    this.surface = $(".plot-surface",area);
    this.board = $(".board",area);
    this.tip = $(".plot-tip",area);
    this.scale = 1;
    this.frame = 0;
    this.motion=matchMedia("(prefers-reduced-motion: no-preference)");
    this.resize = new ResizeObserver(()=>{
      if (this.resized()) {this.layout();this.reveal();}
    });
    this.resize.observe(this.surface);
    this.bind();
    app.signal.addEventListener("abort",() => {
      this.resize.disconnect();
      cancelAnimationFrame(this.frame);
      cancelAnimationFrame(this.tween);
    },{once:true});
  }

  resized() {
    return this.viewport!==this.surface.clientWidth+"x"+this.surface.clientHeight;
  }

  bind() {
    const surface = this.surface, opts = {signal:this.app.signal};
    surface.addEventListener("scroll",()=>{
      this.tip.hidden = true;
      if (!this.frame) this.frame = requestAnimationFrame(()=>{this.frame=0;this.paint();});
    },opts);
    surface.addEventListener("wheel",e => {
      if (e.ctrlKey || e.metaKey) {
        e.preventDefault();
        const b = surface.getBoundingClientRect();
        this.zoom(Math.exp(-e.deltaY*0.009),e.clientX-b.left,e.clientY-b.top,false);
      }
    },{...opts,passive:false});
    let drag;
    surface.addEventListener("pointerdown",e=>{
      if (e.pointerType !== "mouse" || e.button!==0) return;
      this.swallow = false;
      drag = [e.clientX,e.clientY,surface.scrollLeft,surface.scrollTop];
    },opts);
    window.addEventListener("pointerup",()=>{
      drag = null;
      surface.classList.remove("dragging");
    },opts);
    window.addEventListener("pointermove",e=>{
      if (!drag) return;
      const [x,y,left,top] = drag;
      if (!this.swallow && Math.abs(e.clientX-x)+Math.abs(e.clientY-y)<5) return;
      this.swallow = true;
      surface.classList.add("dragging");
      surface.scrollTo(left+x-e.clientX,top+y-e.clientY);
    },opts);
    surface.addEventListener("click",e=>{
      if (this.swallow) {this.swallow=false;return;}
      const el = e.target.closest("[data-node]");
      if (!el) return;
      const node = this.tree.get(el.dataset.node);
      if (el.dataset.toggle || !node.leaf && !this.app.open.has(node)) this.app.toggle(node);
      else if (node===this.app.selected && !node.leaf && node!==this.app.root) this.app.toggle(node);
      else this.app.select(node);
    },opts);
    surface.addEventListener("pointerover",e=>{
      if (e.pointerType==="touch" || drag || this.tween) return;
      const hit = e.target.closest("[data-node]");
      if (!hit || hit.contains(e.relatedTarget)) return;
      const node = this.tree.get(hit.dataset.node);
      this.preview(node);
      if (!hit.matches(".node-point,.fold-mark")) return;
      const box = this.area.getBoundingClientRect();
      const tx = clamp(e.clientX-box.left+14,8,box.width-250);
      this.tip.style.left = tx+"px";
      this.tip.style.top = clamp(e.clientY-box.top+12,10,box.height-108)+"px";
      this.tip.innerHTML = `<strong>${h(this.tree.label(node,true))}</strong>
        <span>${count(node.size)} ${t("个末端","tips")}${node.q1!=null ? " · q₁ " + pct(node.q1) : ""}
        ${node.times ? " · "+dec(this.age(node))+" Ma" : ""}</span>`;
      this.tip.hidden = false;
    },opts);
    surface.addEventListener("pointerout",e=>{
      if (e.target.closest("[data-node]")?.contains(e.relatedTarget)) return;
      this.tip.hidden=true;
      $(".preview",this.board)?.removeAttribute("d");
    },opts);
    surface.addEventListener("keydown",e=>{
      if (!this.current) return;
      const sel = this.app.selected;
      let next;
      if (e.key==="ArrowDown" || e.key==="ArrowUp") {
        next = this.tips[clamp(this.current.begin+(e.key==="ArrowDown" ? 1 : -1),0,this.tips.length-1)].node;
      } else if (e.key==="ArrowLeft") this.app.follow(sel.parent);
      else if (e.key==="ArrowRight") this.app.follow(sel.children[0]);
      else if (e.key==="Enter" || e.key===" ") this.app.toggle(sel);
      else if (e.key==="+" || e.key==="=") this.zoom(1.2);
      else if (e.key==="-") this.zoom(1/1.2);
      else if (e.key==="0") this.zoom(1/this.scale);
      else return;
      e.preventDefault();
      if (next) this.app.select(next,false);
    },opts);
  }

  age(node) {
    return node.times?.[this.app.model]?.estimate ?? node.times?.[0]?.estimate ?? 0;
  }

  zoom(factor, x=this.surface.clientWidth/2, y=this.surface.clientHeight/2, smooth=true) {
    const old = this.scale;
    const {scrollLeft,scrollTop}=this.surface;
    this.scale = clamp(old*factor,0.65,3);
    const left = (scrollLeft+x)*this.scale/old-x;
    const top = (scrollTop+y)*this.scale/old-y;
    // Scaling does not change the topology. Reuse the layout even on a fully open tree.
    this.sizeBoard();
    this.surface.scrollTo(left,top);
    this.paint();
    this.zoomMotion?.cancel();
    if (smooth && this.motion.matches && old!==this.scale) {
      const dx=this.surface.scrollLeft-scrollLeft,dy=this.surface.scrollTop-scrollTop;
      this.zoomMotion=this.board.animate([{transform:`translate(${dx}px,${dy}px) scale(${old/this.scale})`},
        {transform:"none"}],{duration:240,easing:"cubic-bezier(.2,.75,.22,1)"});
    }
  }

  reveal(center=false) {
    if (!this.current) return;
    const y = this.current.y*this.scale, x=this.current.x*this.scale;
    const {scrollTop,clientHeight,scrollLeft,clientWidth} = this.surface;
    if (center || y<scrollTop+16 || y>scrollTop+clientHeight-16)
      this.surface.scrollTop = y - clientHeight/2;
    if (x<scrollLeft+12 || x>scrollLeft+clientWidth-24)
      this.surface.scrollLeft = x - clientWidth*.36;
    if (scrollTop!==this.surface.scrollTop) this.paint();
  }

  sizeBoard() {
    this.board.style.width = this.width*this.scale+"px";
    this.board.style.height = this.height*this.scale+"px";
    $(".readout",this.area).textContent = Math.round(100*this.scale)+"%";
  }

  // Hover is a temporary reading aid. It never changes the selection, URL or panel.
  preview(n) {
    const path=$(".preview",this.board);
    if (!path || n===this.app.selected) return;
    const points=ancestors(n).map(a=>this.entries.get(a)).filter(Boolean);
    path.setAttribute("d",points.map(({x,y,node},i)=>i && !node.special ? `V${y}H${x}`:`M${x} ${y}`).join(""));
    if (this.motion.matches) path.animate([{opacity:.12},{opacity:1}],{duration:140});
  }

  traceSelection() {
    if (!this.motion.matches) return;
    const edges=[...this.board.querySelectorAll(".chosen:not(.extra)")];
    const totals=edges.map(e=>e.getTotalLength());
    const length=totals.reduce((a,b)=>a+b,0)||1;
    const speed=Math.min(1.1,420/length);
    let delay=0;
    edges.forEach((edge,i)=>{
      const d=totals[i],duration=d*speed;
      if (d) edge.animate([{strokeDasharray:String(d),strokeDashoffset:String(d)},
        {strokeDasharray:String(d),strokeDashoffset:"0"}],{duration,delay,fill:"backwards"});
      delay+=duration;
    });
    $(".row-band.current",this.board)?.animate([{opacity:.2},{opacity:1}],{duration:280});
    $(".focus-ring",this.board)?.animate([{transform:"scale(1.85)",opacity:0},
      {transform:"scale(1)",opacity:1}],{duration:350,delay:delay*.55,fill:"backwards",easing:"ease-out"});
  }

  // Interpolate the retained node positions only for local folds. Large trees stay virtualized.
  unfold(previous) {
    if (!this.motion.matches || this.tree.dated || this.tree.network.length ||
        this.entries.size>90 || previous.size>90 || this.height>this.surface.clientHeight+1) return;
    const changes=[];
    for (const point of this.entries.values()) {
      let n=point.node;
      while (n && !previous.has(n)) n=n.parent;
      if (!n) continue;
      const old=previous.get(n);
      changes.push({point,x:point.x,y:point.y,dx:point.children.length ? old.x-point.x : 0,dy:old.y-point.y});
    }
    const start=performance.now();
    const tick=now=>{
      const u=Math.min(1,Math.max(0,(now-start)/280));
      const remaining=(1-u)**3;
      for (const {point,x,y,dx,dy} of changes) {
        point.x=x+dx*remaining;
        point.y=y+dy*remaining;
      }
      this.paint();
      this.tween=u===1?0:requestAnimationFrame(tick);
    };
    this.tween=requestAnimationFrame(tick);
  }

  layout() {
    const {surface,tree,app} = this;
    if (!surface.clientWidth || !surface.clientHeight || app.signal.aborted) return;
    this.viewport=surface.clientWidth+"x"+surface.clientHeight;
    cancelAnimationFrame(this.tween);
    this.tween=0;
    this.tip.hidden = true;
    this.entries = new Map();
    this.tips = [];
    const traverse = (node,depth=0) => {
      const e = {node,depth,begin:this.tips.length,children:[]};
      this.entries.set(node,e);
      if (app.open.has(node) && node.children.length) {
        e.children = node.children.map(c=>traverse(c,depth+1));
      } else this.tips.push(e);
      e.end = this.tips.length - 1;
      return e;
    };
    this.top = traverse(app.root);
    this.mobile = surface.clientWidth<590;
    // CSS pixels can be fractional. Rounding the board up can alternate both scrollbars.
    this.width = Math.max(252,surface.clientWidth-1);
    const count = this.tips.length;
    const avail = surface.clientHeight-1;
    const pad = this.mobile ? 12 : clamp((avail-29*count)/2,10,22);
    const head = tree.dated ? 41 : pad;
    const margin = head+pad;
    const minRow = count>17 ? 32 : this.mobile ? 30 : 29;
    const step = clamp((avail-margin)/count, minRow, count<=7?90:54);
    this.height = Math.max(avail,Math.round(step*count+margin));
    const top = head + (this.height-margin-step*count)/2;
    this.row = step;
    const maxDepth = Math.max(1, ...this.tips.map(e=>e.depth));
    const w = this.width;
    const start = w<309?14:this.mobile?22:Math.min(52,w*0.059);
    const end = this.mobile ? Math.max(w<309?71:88,Math.min(w*.406,w-(lang==="zh"?244:204))) :
      Math.max(w*.41,w-Math.min(386,251+w*.136));
    this.start = start;
    this.end = end;
    const align = e => {
      if (e.children.length) {
        e.children.forEach(align);
        e.y = (e.children[0].y+e.children.at(-1).y)/2;
        e.x = start+(end-start)*e.depth/maxDepth;
      } else {
        e.y = top+(e.begin+.5)*step;
        e.x = end;
      }
      if (tree.dated && this.age(app.root)>0) e.x = start+(end-start)*(1-this.age(e.node)/this.age(app.root));
    };
    align(this.top);
    this.sizeBoard();
    this.paint();
  }

  paint() {
    if (!this.entries || this.app.signal.aborted) return;
    this.current = this.entries.get(this.app.selected);
    const {surface,tree,app,scale,width:w,height:ht} = this;
    const from = Math.max(0,Math.floor(surface.scrollTop/scale)-90);
    const to = Math.min(ht,Math.ceil((surface.scrollTop+surface.clientHeight)/scale)+90);
    const links=[], markers=[], labels=[], highlights=[];
    const marked = new Set(ancestors(app.selected));
    const visible = y => y>=from-20 && y<=to+20;
    const cut = tree.dated && app.cut != null && app.cut<=this.age(app.root) && this.age(app.root)>0 ?
      this.start+(this.end-this.start)*(1-app.cut/this.age(app.root)) : null;
    const emphasize = (x,y) => `<circle cx="${x}" cy="${y}" r="4.1" class="at-cut"/>`;
    const line = (d,cls="") => `<path class="edge ${cls}" d="${d}"/>`;
    const walk = e => {
      const {node:n,x,y,children} = e;
      if (this.tips[e.end].y<from-20 || this.tips[e.begin].y>to+20) return;
      const sel = n===app.selected;
      const joint = children.length>0;
      if (joint) {
        const start = children[0].y, end = children.at(-1).y;
        links.push(line(`M${x} ${start}V${end}`));
        for (const c of children) {
          if (visible(c.y)) {
            const timing = c.node.special ? "extra" : "";
            links.push(line(`M${x} ${c.y}H${c.x}`,timing));
            if (cut != null && c.x >= cut && x < cut) markers.push(emphasize(cut,c.y));
            if (marked.has(c.node)) highlights.push(line(`M${x} ${y}V${c.y}H${c.x}`,"chosen "+timing));
          }
          walk(c);
        }
      }
      if (!visible(y)) return;
      if (joint) {
        const high = tree.anchor ? n.flags & tree.strongMask : tree.layer?.whole ? n.strict : tree.joint ? n.stable : true;
        const cross = n.conflict || n.disputed || n.conflicts;
        const cls = (cross ? "conflict" : high || !n.parent ? "strong" : "weak") +
          (sel ? " picked" : "") + (marked.has(n) ? " trace" : "");
        markers.push(`<g class="node-point ${cls}" data-node="${h(n.id)}" transform="translate(${x},${y})">
          <circle class="hit" r="11"/>${sel?'<circle class="focus-ring" r="9"/>':""}
          <circle class="branch-dot" r="${sel?5.4:4.5}"/>${cross ? '<path class="pin" d="M0-6 6 0 0 6-6 0Z"/>':""}</g>`);
        if (n.events.length) markers.push(`<circle class="event-dot" cx="${x+7}" cy="${y-8}" r="3.5"/>`);
        if (app.support && n.q1!=null) labels.push(`<text x="${x-5}" y="${y-7}" text-anchor="end" class="support-label">${pct(n.q1,0)}</text>`);
      } else {
        const folded = !n.leaf;
        const badge = app.comparing.includes(n.id);
        const cx = this.end;
        const event = (app.showEvents && n.eventCount) || 0;
        if (sel || badge || (app.filter && n.last>=app.filter.first && n.first<=app.filter.last && app.filter.set.has(n.id))) {
          const color = sel ? "current" : badge ? "in-comparison" : "in-filter";
          const band = clamp(this.row-3,27,36);
          links.push(`<rect class="row-band ${color}" x="${cx-11}" y="${y-band/2}" width="${w-cx-(this.mobile?-3:4)}" height="${band}" rx="7"/>`);
        }
        if (folded) {
          const inner = tree.dated ? x : Math.max(this.start+10,cx-Math.min(44,10+Math.log2(n.size)*4));
          markers.push(`<g class="fold-mark" data-node="${h(n.id)}" data-toggle="1">
            <path d="M${inner} ${y}L${cx} ${y-6}V${y+6}Z"/>
            <rect class="hit" x="${inner-7}" y="${y-12}" width="${Math.max(15,cx-inner+9)}" height="24"/></g>`);
        } else markers.push(`${sel?`<circle class="focus-ring" cx="${cx}" cy="${y}" r="8"/>`:""}
          <circle class="tip-dot ${sel?"picked":""}" r="${sel?5.6:2.8}" cx="${cx}" cy="${y}" data-node="${h(n.id)}"/>`);
        const latin = folded ? tree.label(n) : n.name;
        const extra = lang==="zh" ? tree.tipLabel(n) : this.tree.lib.vernacular(n.name).en;
        const common = !folded && extra && extra!==latin ? extra : "";
        const italic = n.leaf && (!n.taxon || n.taxon.rank==="species") && !/aceae$|ales$/.test(latin);
        const offset = this.mobile ? 10:16;
        const room = Math.max(70,w-cx-offset-(this.mobile?6:22));
        const label = `<div xmlns="http://www.w3.org/1999/xhtml" class="branch-text${folded?" folded":""}${sel?" selected":""}" title="${h(latin)} ${h(common)}">
          <span class="${italic?"latin":"txt"}">${h(latin)}</span>${common?`<span class="leader" aria-hidden="true"></span><span class="vern">${h(common)}</span>`:""}
          ${n.caseCount?`<span class="leaf-flag" title="${t("发表树分歧","Conflict")}">◆</span>`:""}
          ${event?`<span class="leaf-events">${event}</span>`:""}
          ${folded ? `<span class="leaf-size">${count(n.size)} ›</span>`:""}${badge ? '<span class="checked">✓</span>':""}</div>`;
        labels.push(`<foreignObject x="${cx+offset}" y="${y-15}" width="${room}" height="30" data-node="${h(n.id)}">${label}</foreignObject>`);
      }
    };
    links.push(line(`M${this.start-(this.mobile?13:21)} ${this.top.y}H${this.start}`,"stem"));
    walk(this.top);
    // A network edge joins the incoming branches, not the terminal labels.
    for (const edge of tree.network) {
      const a = this.entries.get(tree.get(edge.donor));
      const b = this.entries.get(tree.get(edge.recipient));
      if (a && b) {
        const start = Math.max(this.entries.get(a.node.parent)?.x || 0,this.entries.get(b.node.parent)?.x || 0);
        const x = start + .37*(Math.min(a.x,b.x)-start);
        const sign = Math.sign(b.y-a.y);
        markers.push(`<g class="minor" data-node="${edge.recipient}">
          <title>${h(tx(edge.note))}</title>
          <path d="M${x} ${a.y}V${b.y-5*sign}" stroke-dasharray="5 4"/>
          <circle cx="${x}" cy="${a.y}" r="3.4"/>
          <path d="M${x-5} ${b.y-10*sign}l5 ${8*sign} 5 ${-8*sign}"/>
          <text x="${x+7}" y="${(a.y+b.y)/2}">γ = ${edge.gamma}</text></g>`);
      } else {
        labels.push(`<text class="network-key" x="12" y="24">${t("次要边随分支收起","Minor edge folded")}</text>`);
      }
    }
    if (tree.dated) {
      const ticks = this.mobile?3:5;
      for (let j=0;j<=ticks;j++) {
        const x=this.start+(this.end-this.start)*j/ticks;
        links.unshift(line(`M${x} 32V${ht-10}`,"grid"));
        labels.push(`<text x="${x}" y="22" class="tick">${Math.round(this.age(app.root)*(1-j/ticks))}</text>`);
      }
      if (cut!=null) links.push(line(`M${cut} 30V${ht-9}`,"time-line"));
    }
    this.board.innerHTML = `<svg class="cladogram" xmlns="http://www.w3.org/2000/svg" style="top:${from*scale}px" width="${w*scale}" height="${(to-from)*scale}" viewBox="0 ${from} ${w} ${to-from}" role="group" aria-label="${h(tree.label(app.root,true))}">
      ${links.join("")}<path class="edge preview"/>${highlights.join("")}${markers.join("")}${labels.join("")}</svg>`;
  }
}
