/* Offline browser acceptance suite. Run after python -m tibo build. */
const {chromium}=require("playwright");
const {strict:assert}=require("node:assert");
const {resolve}=require("node:path");
const {readFileSync,mkdirSync}=require("node:fs");
const {pathToFileURL}=require("node:url");
const root=resolve(__dirname,"..");
const url=pathToFileURL(resolve(root,"dist/index.html")).href;
const out=resolve(root,"build/review");
mkdirSync(out,{recursive:true});
let checks=0;
(async()=>{
 const b=await chromium.launch({executablePath:process.env.CHROME_BIN||undefined,headless:true});
 try {
 const p=await b.newPage({viewport:{width:1440,height:920},offline:true});
 p.setDefaultTimeout(3200);
 const pageErrors=[],outgoing=[];
 p.on("pageerror",err=>pageErrors.push(err.message));
 p.on("console",m=>{if(m.type()==="error")pageErrors.push(m.text())});
 p.on("request",req=>{if(/^https?:/.test(req.url()))outgoing.push(req.url())});
 const check=(expr,msg)=>{checks++;assert.ok(expr,msg)};
 const text=sel=>p.locator(sel).first().innerText();
 const click=sel=>p.locator(sel).first().click();
 const act=(a,k="",prefix="")=>click(prefix+'[data-act="'+a+'"]'+(k?'[data-key="'+k+'"]':''));
 const shot=name=>p.screenshot({path:resolve(out,name+".png")});
 const close=async()=>{await p.keyboard.press("Escape");check(!(await p.locator("dialog").isVisible()),"dialog closes")};
 const choice=tid=>p.selectOption("#treeSelect",tid);
 const fit=async tag=>{
   const dims=await p.evaluate(()=>[document.documentElement.scrollWidth,innerWidth,
      ...Array.from(document.querySelectorAll("#treeSvg .tipName")).filter(e=>{const box=e.getBBox(),r=e.getBoundingClientRect(),svg=e.ownerSVGElement.getBoundingClientRect();return r.right>svg.right+1}).map(e=>e.textContent)]);
   check(dims[0]===dims[1]&&dims.length===2,tag+" overflow "+JSON.stringify(dims));
 };
 await p.goto(url);
 check((await text("#inspector")).includes("大叶藻"),"first taxon");
 check(await p.locator(".terminal").count()===10,"10 tips");
 check(await p.locator(".mark").count()===6,"6 anchored markers");
 check(await p.locator(".plate").evaluate(x=>x.complete&&x.naturalWidth===441),"offline original plate");
 await shot("atlas");
 await act("plate");check((await text("dialog")).includes("491"),"plate attribution");await close();
 await act("node","ma10.pz","#treeSvg ");
 check((await text("#inspector")).includes("共同祖先"),"joint");
 await act("toggleNode","ma10.pz");
 check(await p.locator(".terminal").count()===9,"collapse");
 await act("toggleNode","ma10.pz","#treeSvg ");
 check(await p.locator(".terminal").count()===10,"expand");
 await p.locator('#treeSvg .branch[data-key="ma10.pz"] .edgeHit').click({position:{x:20,y:8}});
 check((await text("#inspector")).includes("共享加倍"),"branch event");
 await act("event","e06","#inspector ");
 check((await text("dialog")).includes("65"),"event chronology");
 await act("event","e05","dialog ");
 check((await text("dialog")).includes("90% CI")&&(await text("dialog")).includes("86.96"),"updated interval");
 await act("source","ma","dialog .evidence ");
 check((await text("dialog")).includes("PMC7615686"),"source detail");
 await act("eventBack","","dialog ");check((await text("dialog")).includes("90% CI"),"return from source");await close();
 await p.selectOption("#eventFilter","4");check(await p.locator(".mark").count()===3,"filter");
 await p.selectOption("#eventFilter","all");
 await p.keyboard.press("/");await p.keyboard.type("Zostera angustifolia");await p.keyboard.press("Enter");
 check((await text("#inspector h2")).includes("大叶藻"),"synonym search");
 await p.fill("#search","eelgrass");await click("#suggest button");
 check(p.url().includes("ma10.s04"),"English search");
 await act("zoom","in");check((await text("#zoomValue"))==="120%","zoom");await act("zoom","reset");
 await act("compare");check((await text("dialog")).includes("共享加倍"),"compare");
 await shot("compare");
 await act("clear","","dialog ");await p.selectOption("#addTaxon","s01");await p.selectOption("#addTaxon","s03");
 check(!(await text("dialog")).includes("不同起源支"),"no false marine origin inference for WGD");
 await p.selectOption("#addTaxon","s04");check((await text("dialog")).includes("不同起源支"),"independent origins");
 await close();
 await act("versions");check(await p.locator("dialog .miniTree").count()===2,"pruned versions");
 await p.selectOption("#versionChoice","ch18");check((await text("dialog")).includes("共有末端"),"compare shared samples");await close();
 await choice("pa14");
 await act("node","pa14.n002","#treeSvg ");
 check((await text("#inspector")).includes("0.4097"),"quartet values");
 await act("axis","time");await p.selectOption("#model","1");
 check((await text("#inspector")).includes("215.96"),"dated scenario");
 await p.locator("#slice").fill("100");
 check((await text("#sliceResult")).includes("取样谱系"),"time slice");await shot("time");
 await act("sliceOff");
 await choice("h0");await act("node","h0.pair","#treeSvg ");
 check((await text("#inspector")).includes("0%")&&(await text("#inspector")).includes("0.99"),"zero and posterior");
 await act("versions");check((await text("dialog")).includes("626"),"AU tests");await shot("conflict");await close();
 await choice("h1");await shot("network");await act("network","net01","#treeSvg ");
 check((await text("dialog")).includes("0.143"),"separate inheritance probability");await close();
 await choice("ch18");check((await text("#inspector")).includes("95% HPD"),"HPD");
 await choice("pa70");check(await p.locator(".terminal").count()===70,"orders");
 await p.fill("#search","泽泻目");await p.press("#search","Enter");
 check((await text("#inspector")).includes("展开至泽泻目"),"order label");await act("tree","pa14","#inspector ");
 await act("page","events");check(await p.locator(".indexRow").count()===13,"event catalogue");
 await act("event","e01");await act("event","e02","dialog .rel ");check((await text("dialog")).includes("独立起源"),"event decomposition");await close();
 await act("page","sources");check(await p.locator(".indexRow").count()===15,"source catalogue");
 await act("source","figshare");check((await text("dialog")).includes("119.3335"),"explicit timing discrepancy");await close();
 await act("page","lab");
 check(await p.locator(".variants button").count()===2,"two optima");
 await act("witness","1");check((await text(".traceBox")).includes("Potamogeton acutifolius"),"loss witness");
 await act("labSet","none");
 check((await text(".resultBar")).includes("32")&&(await text(".variants")).includes("1 次入海"),"7-tip model");
 check(!(await text(".traceBox")).includes("Najas"),"no removed tips in trace");
 let scenarios=0;
 for(let i=0;i<8;i++){
    for(let j=0;j<3;j++)await p.locator(".labExtra").nth(j).setChecked(!!(i&(1<<j)));
    for(let root of ["0","1","null"]){
      await p.selectOption("#labRoot",root);
      for(let cost of ["11","21","12"]){
        await p.selectOption("#labCost",cost);
        check(await p.locator(".variants button.active").count()===1,"render scenario");
        scenarios++;
      }
    }
 }
 await act("labSet","reset");await shot("experiment");
 await act("page","tree");await choice("ma10");
 await p.fill("#search","大叶藻");await p.press("#search","Enter");
 const position=p.url();await p.reload();check(p.url()===position&&p.url().includes("ma10.s04"),"stable deep link");
 const download=p.waitForEvent("download");await act("download","data");
 const data=JSON.parse(readFileSync(await (await download).path(),"utf8"));
 assert.deepEqual(data,JSON.parse(readFileSync(resolve(root,"dist/data/catalog.tel.json"),"utf8")));
 for(const w of [320,390,768,1024,1280,1512]){
    await p.setViewportSize({width:w,height:850});
    await p.waitForTimeout(100);
    for(const locale of ["zh","en"]){
       if(!((await p.locator("html").getAttribute("lang")).startsWith(locale)))await act("lang");
       for(const tree of ["ma10","ma07","ch18","pa14","h0","h1","h2","pa70"]){
           await choice(tree);await fit(w+" "+locale+" "+tree);
           if(w===390&&tree==="ma10"&&locale==="zh")await shot("phone");
       }
       for(const view of ["sources","lab","events","tree"]){await act("page",view,"nav ");await fit(w+" "+locale+" "+view)}
    }
 }
 assert.deepEqual(pageErrors,[]);assert.deepEqual(outgoing,[]);
 console.log(JSON.stringify({browser:b.version(),checks,scenarios,externalRequests:outgoing.length,errors:pageErrors},null,2));
 }finally{await b.close()}
})().catch(e=>{console.error(e);process.exit(1)});
