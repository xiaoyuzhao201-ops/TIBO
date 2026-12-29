/* Usage: node tests/portal_research.cjs [URL] with Playwright on NODE_PATH. Read-only. */
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const url = process.argv[2] || "http://127.0.0.1:8000/";
const config = {headless:true};
if(process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH)
  config.executablePath=process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH;

async function run(browser,width) {
  const mobile=width<700;
  const p=await browser.newPage({viewport:{width,height:mobile?750:870},hasTouch:mobile,isMobile:mobile});
  const errors=[];
  p.on("pageerror",e=>errors.push(e.message));
  p.on("response",r=>{if(r.status()>=400)errors.push(r.status()+" "+r.url());});
  p.on("console",m=>{if(m.type()==="error")errors.push(m.text().slice(0,140));});
  p.setDefaultTimeout(url.startsWith("https:")?40000:11000);
  const loc=k=>p.locator(k), click=k=>loc(k).first().click();
  const hist=[];
  const size=async()=>{
    const overflow=await p.evaluate(()=>document.documentElement.scrollWidth-innerWidth);
    assert(overflow<=1,"overflow "+overflow+" "+width+" "+p.url());
  };
  const ready=async key=>{
    await p.waitForFunction(k=>document.querySelector(k)&&!document.querySelector('#study-body[aria-busy="true"]'),key);
    assert(!await loc(".load-error").count(),"data load failed "+p.url());
    assert(!/\b(?:undefined|NaN|\[object Object\])\b/.test(await loc("main").innerText()),p.url());
    await size();
    assert.deepEqual(errors,[]);
  };
  const visit=async(hash,s="#study-body .j-paper")=>{
    if(p.url()==="about:blank")await p.goto(url+hash,{waitUntil:"domcontentloaded"});
    else{
      const old=await p.$("#main > :first-child");
      const route=await p.evaluate(h=>{
        if(location.hash===h)return false;
        location.hash=h;return true;
      },hash);
      if(route&&old)await old.waitForElementState("hidden");
      await old?.dispose();
    }
    await ready(s);
    hist.push(hash);
  };
  const param=async(k,v)=>{
    const field=loc('select[name="'+k+'"]').first();
    await field.selectOption(String(v));
    await p.waitForFunction(([k,v])=>new URLSearchParams(location.hash.split("?")[1]).get(k)===v&&
      !document.querySelector('#study-body[aria-busy="true"]'),[k,String(v)]);
    await ready(".j-paper");
  };
  const contains=async(k,text)=>p.waitForFunction(([k,token])=>document.querySelector(k)?.innerText.includes(token),[k,text]);
  try {
    await visit("#research","#reference-find");
    await contains(".j-paper","47");
    await loc("#reference-input").fill("tbm021496");
    assert.equal(await loc("#reference-hits button").count(),1);
    await click("#reference-hits button");
    await p.waitForURL(/anchor=tbm021496/);
    await ready("#reference-find");
    await contains(".j-answer","tbm021496");
    await param("mask","7");
    await contains(".j-answer","唯一");
    await click('[data-param="layer"][value="working"]');
    await p.waitForURL(/layer=working/);
    await ready("#reference-find");
    assert(!p.url().includes("anchor="));
    await visit("#research?study=69","#role-query");
    await contains("#role-answer","不再唯一");
    await contains("#study-body","32 和 34");
    await click("#role-reset");
    await p.waitForURL(/chen=control/);
    await ready("#role-query");
    await contains("#role-answer","仍为原成员集");
    const arm=k=>'#role-query input[name="'+k+'"]';
    await loc(arm("z24")).fill("tbm014955");
    assert.equal(await loc("#choices-z24 option").count(),1);
    await loc(arm("chen")).fill("tbm014950");
    await click("#role-query button[type=submit]");
    await p.waitForURL(/chen=tbm014950/);
    await ready("#role-query");
    await contains("#role-answer","不再唯一");
    await click("#language");
    await p.waitForSelector("html[lang=en] #role-answer");
    await ready("#role-answer");
    await contains("#role-answer","No longer unique");
    const current=p.url();
    await p.reload();
    await ready("#role-answer");
    assert.equal(p.url(),current);
    await contains("#role-answer","No longer unique");
    await visit("#research?study=tel&lang=zh",".j-ledger-pair");
    await contains(".j-facts","无完整四叶");
    await param("example","measured_zero");
    await contains(".j-facts","measured_zero");
    await click(".j-paper details summary");
    await contains(".j-paper details[open]","--row");
    await param("example","two_memberships");
    await contains(".j-facts","[46,47]");
    await param("release","p20261227.1");
    await contains(".j-answer","p20261227.1");
    await param("plan","plan.g11");
    await param("role","g11.decisions");
    await contains(".j-answer","file.g11.decisions");
    await visit("#research?study=77",".j-paper .j-feature");
    await contains(".j-paper","571/617");
    await param("node","i10-n09963");
    await contains(".j-paper","两个解");
    await visit("#research?study=83&terminal=%3F&policy=no_same_name");
    await contains(".j-paper","G83");
    for (const id of [37,38,33,34,35,36,27,28,31,30,65,68,71,74,62,29,80,86,89,92,61,64,67,63,70,73,76,79,82,85,40,46,49,54]) {
      await visit("#research?study="+id);
      await contains(".j-paper","G"+id);
    }
    await visit("#research?study=index","#study-search");
    await loc("#study-search").fill("G69");
    assert.equal(await loc(".study-list li:not([hidden])").count(),1);
    await click(".study-list li:not([hidden]) h2 a");
    await ready("#role-answer");
    for(const fragment of ["66&node=__proto__","69&chen=tbm000000","37&node=toString",
      "tel&role=nonexistent","79&target=%3Cscript%3E","unsafe"]){
      await visit("#research?study="+fragment,"#missing-record");
    }
    await visit("#about",".method-table");
    assert.equal(await loc(".method-table tbody tr").count(),25);
    await click(".method-table tbody tr:first-child a");
    await ready(".tree-research");
    assert.match(p.url(),/view=g37work/);
    await click(".tree-research a:first-of-type");
    await ready("#reference-find");
    assert.deepEqual(errors,[]);
    console.log("Passed",width,hist.length,"routes and interactive queries");
  } catch(e) {
    console.error("Failure",width,p.url(),errors.slice(0,5),(await loc("#main").innerText()).slice(0,400));
    throw e;
  } finally {await p.close();}
}

(async()=>{
  const browser=await chromium.launch(config);
  try {for(const width of [1366,390,320])await run(browser,width);}
  finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
