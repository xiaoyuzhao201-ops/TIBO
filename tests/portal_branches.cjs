/* Follow real edges without letting automated clicks scroll the document for us. */
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const url=process.argv[2] || "http://127.0.0.1:8000/";
const path=[
  "tbc61e59a6bc5ca733d081e", "tbc9d3184c08f1ec0cb2caf", "tbc1ef7cea6aa1e6a739263",
  "tbc4424c88a4288e885c732", "tbcac76b1776447b721586d", "tbcb948110f20bfc5494fe1",
  "tbc2a1afa3a7c242c14294d", "tbc969295fc8d3a1400f181", "tbm014968"
];
const errors=[];
async function run(browser,width,height) {
  const mobile=width<800;
  const p=await browser.newPage({viewport:{width,height},hasTouch:mobile,isMobile:mobile,
    reducedMotion:width===320?"reduce":"no-preference"});
  p.setDefaultTimeout(4000);
  p.on("pageerror",e=>errors.push(e.message));
  const get=s=>p.locator(s).first();
  const act=a=>'[data-act="'+a+'"]';
  const child=id=>'.child-row[data-id="'+id+'"]';
  const branch=".branch-steps";
  const selection=async id=>{
    assert.equal(await get(".spec-meta span").textContent(),id);
    const params=new URLSearchParams(p.url().split("?")[1]);
    assert.equal(params.get("id"),id);
    const visible=await p.evaluate(id=>{
      const surface=document.querySelector(".plot-surface").getBoundingClientRect();
      const point=document.querySelector('[data-node="'+id+'"].picked');
      if (!point) return false;
      const r=point.getBoundingClientRect();
      return r.bottom>=surface.top && r.top<=surface.bottom && r.left<=surface.right && r.right>=surface.left;
    },id);
    assert(visible,"selected node not in viewport "+id);
  };
  const screen=()=>p.evaluate(()=>[window.scrollY,document.querySelector("#canvas").getBoundingClientRect().top]);
  let origin;
  const start=async hash=>{
    await p.goto(url+hash);
    await get(".branch-text").waitFor();
    await p.evaluate(()=>document.querySelector("#canvas").scrollIntoView({block:"start",behavior:"instant"}));
    await p.waitForFunction(()=>!document.querySelector("#details").getAnimations({subtree:true}).length);
    origin=await screen();
  };
  const tap=async selector=>{
    const target=get(selector);
    const point=await target.evaluate(el=>{
      const r=el.getBoundingClientRect(),x=r.x+r.width/2,y=r.y+r.height/2;
      const hit=document.elementFromPoint(x,y);
      if (!el.contains(hit)) return {error:[r.toJSON(),hit?.className]};
      return {x,y};
    });
    assert(!point.error,width+" "+selector+" obscured "+JSON.stringify(point.error));
    if (mobile) await p.touchscreen.tap(point.x,point.y);
    else await p.mouse.click(point.x,point.y);
    await p.waitForFunction(()=>!document.querySelector("#details").getAnimations({subtree:true}).length);
    assert.deepEqual(await screen(),origin,"document moved "+width+" "+selector);
  };
  try {
    await start("#tree?view=g25strict&id="+path[0]+"&q=1&compare=tbm014968");
    assert.equal(await p.locator(branch).count(),1);
    assert.equal(await get(".step-filter output").textContent(),"1 / 400");
    await tap(act("plus"));
    await tap(act("step-next"));
    assert.equal(await get(".step-filter output").textContent(),"2 / 400");
    await tap(act("step-prev"));
    const input=get(".step-filter input");
    await input.fill("no-such-taxon");
    assert.equal(await p.locator(".child-row").count(),0);
    await input.press("Escape");
    assert.equal(await p.locator(".child-row").count(),3);
    await input.fill("Zostera marina");
    assert.equal(await p.locator(".child-row").count(),1);
    for(const id of path.slice(1)) {
      await tap(child(id));
      await selection(id);
      if (id!==path.at(-1)) assert.equal(await input.inputValue(),"Zostera marina");
    }
    assert.equal(await get(".readout").textContent(),"120%");
    assert(p.url().includes("compare=tbm014968") && p.url().includes("q=1"));
    assert(p.url().includes("root="+path[0]));
    await tap(act(mobile?"step-up":"parent"));
    await selection(path.at(-2));
    assert.equal(await get(".child-row[data-returned]").getAttribute("data-id"),path.at(-1));
    for (const id of path.slice(0,-2).reverse()) {
      await tap(act("step-up"));
      await selection(id);
    }
    assert.equal(await input.inputValue(),"Zostera marina");
    await input.fill("");
    for(let j=0;j<6;j++) await tap(act("step-next"));
    await tap(child(path[1]));
    await tap(act("step-up"));
    assert.equal(await get(".step-filter output").textContent(),"7 / 400");
    assert.equal(await get(".child-row[data-returned]").getAttribute("data-id"),path[1]);
    assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));

    await start("#tree?view=g25work&id="+path[7]);
    await tap('.node-point[data-node="tbc83a1b673d1a97424492e"] .branch-dot');
    await selection("tbc83a1b673d1a97424492e");
    await tap(act("step-up"));
    await tap(child("tbc83a1b673d1a97424492e"));
    await tap(child("tbc55cb968241a1c9a78626"));
    await tap(child(path[8]));
    await selection(path[8]);
    if (mobile) {
      await get(act("step-details")).tap();
      await p.waitForFunction(()=>document.querySelector(".return-tree").getBoundingClientRect().bottom<innerHeight && scrollY>document.querySelector("#canvas").offsetHeight);
      await get(".return-tree").click();
      await p.waitForFunction(()=>Math.abs(document.querySelector("#canvas").getBoundingClientRect().top)<2);
    }
    await p.reload();
    await get(".branch-text").waitFor();
    await selection(path[8]);
    await get(".plot-surface").press("ArrowLeft");
    await selection("tbc55cb968241a1c9a78626");
    await get(".plot-surface").press("ArrowRight");
    await selection(path[8]);
    await get(".plot-surface").press("ArrowLeft");
    await get(child(path[8])).press("Enter");
    await selection(path[8]);
    assert.equal(await p.evaluate(()=>document.activeElement.dataset.act),mobile?"step-up":"parent");
    await p.keyboard.press("Enter");
    await selection("tbc55cb968241a1c9a78626");
    assert.equal(await p.evaluate(()=>document.activeElement.dataset.id),path[8]);
    await start("#tree?view=g25work&lang=en&id=tbcfae4c3fc3c2ec744e044");
    assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
    const last=await p.locator(".child-row").last().getAttribute("data-id");
    await tap(child(last));
    await selection(last);
    await start("#tree?view=pa70&lang=en&model=1&ma=40");
    await get(act("fullscreen")).click();
    await get("body.pinned .canvas .branch-steps").waitFor();
    origin=await screen();
    await tap(child("pa70.n002"));
    await selection("pa70.n002");
    assert.equal(await get("#model").inputValue(),"1");
    assert.equal(await get("#cut").inputValue(),"40");
    assert.equal(await get(".canvas .branch-steps").getAttribute("aria-label"),"Direct children");
    await get(act("fullscreen")).click();
    await get((mobile?".canvas":".spec-body")+" .branch-steps").waitFor();
    console.log("Passed",width,height);
  } finally {await p.close();}
}
(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH});
  try {
    for(const size of [[1366,768],[820,1024],[390,844],[320,640]]) await run(browser,...size);
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
