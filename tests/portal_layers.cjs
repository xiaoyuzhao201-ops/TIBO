/* Run against a local static site, with playwright installed. No external requests. */
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const url=process.argv[2]||"http://127.0.0.1:8000/";
const errors=[];
async function run(browser,width,height) {
  const p=await browser.newPage({viewport:{width,height},hasTouch:width<800,isMobile:width<800});
  p.setDefaultTimeout(9000);
  p.on("pageerror",e=>errors.push(e.message));
  p.on("response",r=>{if(r.status()>=400) errors.push(r.status()+" "+r.url());});
  await p.route("**/*",r=>new URL(r.request().url()).origin===new URL(url).origin ? r.continue() : r.abort());
  const find=s=>p.locator(s).first();
  const click=s=>find(s).click();
  const selected=async id=>{
    await p.waitForFunction(id=>document.querySelector(".spec-meta span")?.textContent===id,id);
    assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),p.url());
  };
  const open=async(view,id,params="")=>{
    await p.goto(url+"#tree?view="+view+"&id="+id+params);
    await p.waitForFunction(view=>document.querySelector(".view-switch .active")?.dataset.id===view,view);
  };
  const change=async view=>{
    await click(".view-trigger");
    await click('[data-act="switch"][data-id="'+view+'"]');
    await p.waitForFunction(view=>document.querySelector(".view-switch .active")?.dataset.id===view,view);
  };
  const whole="tbg4314f4e6b869c953129f", tbc="tbc40e02c695374055875d9";
  const merged="tbu34d4d46f76cace77e2b7";
  try{
    await open("g33strict","i10-n01423");
    await selected(tbc);
    assert.equal(await find(".challenge-link").getAttribute("href"),"#research?node=i10-n01423&study=33");
    await click('a[href*="view=g33wholestrict"]');
    await selected(whole);
    assert.equal(await find(".challenge-link").getAttribute("href"),"#research?node=i10-n01423&study=33");
    await click('[data-act="overview"]');
    await find("dialog[open] .radial-map canvas").waitFor();
    await click('dialog[open] [data-act="dismiss"]');
    const row=".branch-steps .child-row";
    const child=await find(row).getAttribute("data-id");
    await click(row);
    await selected(child);
    await click(width<800?'[data-act="step-up"]':'[data-act="parent"]');
    await selected(whole);
    await change("g31nwholestrict");
    await selected(whole);
    await change("g31nstrict");
    await selected(tbc);
    await change("g27strict");
    await selected(tbc);
    const search=find("#lookup");
    await search.fill("i10-n40169");
    await p.waitForFunction(()=>document.querySelector("#sr-0")?.innerText.includes("tbcc0b70764f68d70eefc32"));
    await search.press("Enter");
    await selected("tbcc0b70764f68d70eefc32");
    await change("g28wholestrict");
    await selected("tbgf2851e2373369dfb6796");
    await search.fill("tbm009489");
    await p.waitForFunction(()=>document.querySelector("#sr-0")?.innerText.includes("tbu34d4d46f76cace77e2b7"));
    await search.press("Enter");
    await selected(merged);
    const details=await find("#details").innerText();
    assert(details.includes("tbm009489") && details.includes("tbm019281"));
    await open("g33wholework","s31858","&lang=en");
    await selected(merged);
    await open("g28wholework","i10-n28663");
    await find("#notice:not([hidden])").waitFor();
    await open("g28wholestrict","i10-n28663");
    await selected("tbga262dbefca5529b041c9");
    await open("g25strict","i10-n40169");
    await find("#notice:not([hidden])").waitFor();
    await open("joint","tbm009489");
    await selected("tbue73e263a4aeb88a9b95f");
    console.log("Passed",width,height);
  }finally{await p.close();}
}
(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE_PATH});
  try{
    for(const size of [[1366,768],[390,844],[320,640]]) await run(browser,...size);
    assert.deepEqual(errors,[]);
  }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
