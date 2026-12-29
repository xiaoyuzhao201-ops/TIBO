/* Local portal visual behaviour tests. Use the same Playwright installation as portal_browser.cjs. */
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const url=process.argv[2] || "http://127.0.0.1:8000/";
const errors=[];
async function check(browser,width,height,reducedMotion) {
  const page=await browser.newPage({viewport:{width,height},reducedMotion,hasTouch:width<768});
  page.on("pageerror",e=>errors.push(e.message));
  page.on("response",r=>{if(r.status()>=400) errors.push(r.url())});
  page.setDefaultTimeout(5500);
  const loc=selector=>page.locator(selector);
  const act=name=>loc('[data-act="'+name+'"]').first().click();
  const overflow=async()=>{
    const size=await page.evaluate(()=>[document.documentElement.scrollWidth,innerWidth]);
    assert(size[0]<=size[1]+1,"overflow "+width+" "+page.url()+" "+size);
  };
  const show=async(hash,selector)=>{
    await page.goto(url+hash);
    await page.waitForSelector(selector);
    await overflow();
    const primary=await page.evaluate(()=>{const {height,backgroundColor}=getComputedStyle(document.querySelector(".intro-row"),"::before");return {height,backgroundColor};});
    assert.equal(primary.backgroundColor,"rgb(54, 105, 120)");
    assert(parseFloat(primary.height)>50,"missing title background");
    if(reducedMotion==="reduce") assert.equal(await page.evaluate(()=>document.getAnimations().length),0);
  };
  try {
    await show("","[data-node=tbm014968] .branch-text");
    const paper=await page.evaluate(()=>getComputedStyle(document.documentElement).backgroundColor);
    assert.equal(paper,"rgb(237, 242, 243)");
    assert(await loc(".plot-surface").evaluate(e=>e.scrollWidth<=e.clientWidth+1));
    assert(await loc(".key.last").isVisible());
    assert.equal(await loc(".return-tree").isVisible(),width<800);
    await act("overview");
    await page.waitForSelector(".radial-map canvas");
    await loc('[data-scope-id="1"]').click();
    await loc(".radial-map canvas").click({position:{x:2,y:2}});
    assert.equal(await loc(".radial-selection code").textContent(),"tbm014968");
    await loc(".radial-map canvas").press("ArrowRight");
    assert.equal(await loc(".radial-selection code").textContent(),"tbm014969");
    await act("prev-tip");
    await act("next-tip");
    assert.equal(await loc(".radial-selection code").textContent(),"tbm014969");
    await act("clade-up");
    assert.equal(await loc('[data-act="clade-down"]').isEnabled(),true);
    await act("clade-down");
    await act("locate");
    assert.equal(await loc(".spec-meta span").textContent(),"tbm014969");
    await loc(".plot-surface").press("ArrowLeft");
    await loc(".plot-surface").press("Enter");
    await page.waitForSelector(".fold-mark");
    const folded=await loc(".branch-text").count();
    assert(folded<14);
    await loc(".plot-surface").press("Enter");
    assert.equal(await loc(".branch-text").count(),14);
    await act("plus");
    assert.equal(await loc(".readout").textContent(),"120%");
    await act("fit");
    await act("views");
    const bounds=await loc(".view-switch").boundingBox();
    assert(bounds.x>=-1 && bounds.x+bounds.width<=width+1,"view menu exceeds viewport at "+width);
    await page.keyboard.press("Escape");
    await show("#tree?view=g25strict&id=i10-n12370",".challenge-link");
    assert.equal(await loc(".picked.conflict .pin").count(),1);
    assert.equal(await loc(".picked .focus-ring").count(),1);
    await show("#tree?view=h1&id=h1.pair&tab=facts",".minor");
    assert.equal(await loc(".overview-btn").count(),0);
    await show("#tree?view=ma10&id=ma10.s05",'[data-node="ma10.s05"] .branch-text');
    assert.equal(await loc(".edge.extra").count(),4);
    assert(await loc(".edge.extra").evaluateAll(paths=>paths.every(p=>getComputedStyle(p).strokeDasharray!=="none")));
    assert.equal(await loc(".overview-btn").count(),0);
    await show("#tree?view=ch18",".at-cut");
    assert.equal(await loc(".overview-btn").count(),0);
    assert.equal(await loc(".key-dot.cut").count(),1);
    await show("#research",".j-states");
    await show("#research?study=index",".study-list");
    await loc("#language").click();
    await page.getByRole("heading",{name:"Research index",exact:true}).waitFor();
    await overflow();
    await show("#tree?lang=en",".branch-text");
    await show("#review?lang=en","#near-test");
    await show("#events?id=e02","#event-body");
    await show("#about",".chapter");
    console.log("Passed",width,height,reducedMotion);
  } finally {await page.close();}
}
(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH});
  try {
    for (const args of [[1440,900,"no-preference"],[1024,768,"reduce"],[820,1024,"no-preference"],[390,844,"no-preference"],[320,640,"reduce"]])
      await check(browser,...args);
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
