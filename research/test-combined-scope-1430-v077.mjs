import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-combined-scope-1430'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const source=b.toString();let original=source;let changed=original.replace('const normal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),mag=Math.hypot(dx,dy);','const fullNormal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),normal=Math.min(160,fullNormal),mag=Math.hypot(dx,dy);').replace('return {stroke:normal,min:120};','return {stroke:normal,min:120,gainLimited:fullNormal>160};').replace('return {stroke,min:Math.min(120,stroke)};','return {stroke,min:Math.min(120,stroke),gainLimited:Math.min(fullNormal,Math.max(floor,available-12))>160+1e-9};').replace('strokePixels:g.stroke,minStrokePixels:g.min});','strokePixels:g.stroke,minStrokePixels:g.min,gainLimited:g.gainLimited});');assert.notEqual(changed,original);original=changed;const at=original.lastIndexOf('})();');assert(at>0);
const inject=(h)=>{const a=h.lastIndexOf('})();');return h.slice(0,a)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/gain-guard-hook-0930-v077.js','utf8')+'\n'+fs.readFileSync('research/persistent-clip-hook-0500-v077.js','utf8')+'\n'+h.slice(a)};
let guarded=original;const patch=(a,b)=>{assert.equal(guarded.split(a).length,2,a);guarded=guarded.replace(a,()=>b)};
patch(" disableCameraAuto();\n document.querySelector('.viewer-wrap').classList.add('joint-active');"," const keepExplicitProtect=field==='elev'&&!twistMode&&$('v572Fit').checked&&!v572ManualFraming;if(field!=='elev'||twistMode){qaGuardLastSide=null}disableCameraAuto();if(keepExplicitProtect){$('v572Fit').checked=true;v572ManualFraming=false;}\n document.querySelector('.viewer-wrap').classList.add('joint-active');");
patch('function releasePointer(e){',"function releasePointer(e){const qaGuardShoulder=directDrag?.pointerId===e.pointerId&&directDrag.field==='elev'&&!twistMode&&e.type==='pointerup'&&e.isTrusted&&pointers.size===1;");
patch('if(!pointers.size)v572FinishInteraction();}',"if(!pointers.size){v572FinishInteraction();if(qaGuardShoulder)qaGuardFinalFeedback()} }");
patch("highlightStatus();labels();renderRadialAudit();","highlightStatus();labels();qaGuardPersistent();renderRadialAudit();");
guarded=guarded.replace("</style>","body.edge-ui #edgeQuickFit[data-clip-status]{border-color:#ffcc76;background:#664918;color:#fff8df;position:relative}body.edge-ui #edgeQuickFit[data-clip-status]::after{content:attr(data-clip-status);position:absolute;right:calc(100% + 7px);top:50%;transform:translateY(-50%);font-size:12px;line-height:1.25;font-weight:650;white-space:nowrap;padding:6px 7px;border-radius:8px;border:1px solid #ffcc76;background:#302817;color:#fff2cb;pointer-events:none} </style>");
const html=inject(source),htmlGuarded=inject(guarded).replace('src="./joint-drag-v077-edge.js?v=0771"','src="/__qa-research-engine.js"');assert(htmlGuarded.includes('src="/__qa-research-engine.js"'));
const enginePath='joint-drag-v077-edge.js';assert.equal(G(fs.readFileSync(enginePath)),'44ab2e2bc2fe3647b300d36c547249f6393bb882');const researchEngine=fs.readFileSync('research/joint-drag-gain-guard-0930-v077.js');
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(u.searchParams.get('guard')==='1'?htmlGuarded:html)}
if(u.pathname==='/__qa-research-engine.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(researchEngine)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});



const configs=[
 {profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
 {profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}];
const cases=[{id:'elbow',dx:0,dy:-40},{id:'pronation',dx:40,dy:0},{id:'wristFlex',dx:0,dy:-40},{id:'plane',dx:40,dy:0}];
const report={scope:'Research-only explicit shoulder protection narrowed to elevation mode. Trusted actual touch of other joints compares with untouched original path; no production or real iOS claim.',rows:[],errors:[],complete:false,releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs)for(const guarded of [false,true]){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page),tag=cfg.profile.replaceAll(' ','-')+'-'+(guarded?'candidate':'original');
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html?guard='+(guarded?'1':'0'),{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  const send=(type,x,y)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'?[]:[{x,y,id:1,radiusX:2,radiusY:2,force:1}]});
  for(const c of cases){
   const before=await page.evaluate(cam=>__qaCap.setup({side:'right',elev:47,plane:53},cam),cfg.camera);assert(!before.protect&&!before.auto);
   const pos=await page.evaluate(()=>__qaCap.pick(0,-40,'right'));assert(pos);
   const initial=await page.evaluate(()=>__qaGuard.optIn(true));assert(initial.protect);
   await page.evaluate(id=>{document.getElementById('directJointChoice').value=id;__qaGuard.reset()},c.id);
   await send('touchStart',pos.x,pos.y);const pressed=await page.evaluate(()=>({p:__qaCap.pressed(),m:__qaGuard.meta()}));assert(pressed.p.field===c.id&&!pressed.m.protect);
   for(const f of [.25,.5,.75,1])await send('touchMove',pos.x+c.dx*f,pos.y+c.dy*f);await send('touchEnd',pos.x+c.dx,pos.y+c.dy);
   const after=await page.evaluate(()=>({m:__qaGuard.meta(),clip:__qaGuard.clip(),trace:__qaCap.trace()}));assert(!after.m.protect&&!after.m.auto&&!after.clip.status);
   assert(after.trace.events.some(e=>e.event==='pointerup'&&e.trusted&&e.type==='touch'));
   const png=await page.evaluate(()=>__qa83.capture());const b=Buffer.from(png.png.split(',')[1],'base64');fs.writeFileSync(path.join(OUT,tag+'-'+c.id+'.png'),b);delete png.png;
   const z={profile:cfg.profile,guarded,case:c.id,before:before.pose,after:after.m.pose,camera:after.m.camera,changed:after.m.pose[c.id]!==before.pose[c.id],pressProtect:pressed.m.protect,afterProtect:after.m.protect,png:{sha:png.sha,pngSHA:H(b),w:png.w,h:png.h,err:png.err},trusted:true};assert(z.changed&&png.err===0&&png.visible.length===17);report.rows.push(z);save();console.log('NONSHOULDER_SCOPE',JSON.stringify(z))
  }
  // Scoped candidate must continue the verified shoulder behavior.
  if(guarded){
   await page.evaluate(cam=>__qaCap.setup({side:'right',elev:0,plane:0},cam),cfg.camera);
   const p=await page.evaluate(()=>__qaCap.pick(0,-80,'right'));assert(p);await page.evaluate(()=>{__qaGuard.optIn(true);__qaGuard.reset()});
   await send('touchStart',p.x,p.y);const pressed=await page.evaluate(()=>({p:__qaCap.pressed(),m:__qaGuard.meta()}));assert(pressed.p.field==='elev'&&pressed.m.protect);
   for(const t of [.25,.5,.75,1])await send('touchMove',p.x,p.y-80*t);await send('touchEnd',p.x,p.y-80);
   const ret=await page.evaluate(()=>__qaGuard.meta());assert(ret.actual===87&&ret.protect&&!ret.auto);
   console.log('SCOPED_SHOULDER',JSON.stringify({profile:cfg.profile,angle:ret.actual,protect:ret.protect}));report.rows.push({profile:cfg.profile,guarded,case:'shoulder',angle:ret.actual,protect:ret.protect});save()
  }
  await ctx.close()
 }
 report.comparisons=[];
 for(const p of configs)for(const c of cases){
  const a=report.rows.find(x=>x.profile===p.profile&&x.case===c.id&&!x.guarded),b=report.rows.find(x=>x.profile===p.profile&&x.case===c.id&&x.guarded);
  assert(a&&b);const samePose=JSON.stringify(a.after)===JSON.stringify(b.after),sameCamera=JSON.stringify(a.camera)===JSON.stringify(b.camera),samePixels=a.png.sha===b.png.sha;
  report.comparisons.push({profile:p.profile,case:c.id,samePose,sameCamera,samePixels});assert(samePose&&sameCamera&&samePixels)
 }
 report.complete=report.rows.length===18&&report.errors.length===0;save();assert(report.complete);console.log('SCOPE_COMPARE',JSON.stringify(report.comparisons));
}finally{save();if(browser)await browser.close();server.close()}
