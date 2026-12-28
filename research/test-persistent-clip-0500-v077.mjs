import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
const OUT=path.resolve('test-results/v077-persistent-clip-0500'),ROOT=process.cwd(),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
let original=b.toString();const changed=original.replace('const normal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),mag=Math.hypot(dx,dy);','const normal=Math.min(160,.65*Math.min(canvas.clientWidth,canvas.clientHeight)),mag=Math.hypot(dx,dy);');assert.notEqual(changed,original);original=changed;const at=original.lastIndexOf('})();');assert(at>0);
const inject=(h)=>{const a=h.lastIndexOf('})();');return h.slice(0,a)+fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+'\n'+fs.readFileSync('research/cap-matrix-hook-0430-v077.js','utf8')+'\n'+fs.readFileSync('research/persistent-clip-hook-0500-v077.js','utf8')+'\n'+h.slice(a)};
let guarded=original;const patch=(a,b)=>{assert.equal(guarded.split(a).length,2,a);guarded=guarded.replace(a,()=>b)};
patch(" disableCameraAuto();\n document.querySelector('.viewer-wrap').classList.add('joint-active');"," const keepExplicitProtect=$('v572Fit').checked&&!v572ManualFraming;disableCameraAuto();if(keepExplicitProtect){$('v572Fit').checked=true;v572ManualFraming=false;}\n document.querySelector('.viewer-wrap').classList.add('joint-active');");
patch('function releasePointer(e){',"function releasePointer(e){const qaGuardShoulder=directDrag?.pointerId===e.pointerId&&directDrag.field==='elev'&&!twistMode&&e.type==='pointerup'&&e.isTrusted&&pointers.size===1;");
patch('if(!pointers.size)v572FinishInteraction();}',"if(!pointers.size){v572FinishInteraction();if(qaGuardShoulder)qaGuardFinalFeedback()} }");
patch("highlightStatus();labels();renderRadialAudit();","highlightStatus();labels();qaGuardPersistent();renderRadialAudit();");
guarded=guarded.replace("</style>","body.edge-ui #edgeQuickFit[data-clip-status]{border-color:#ffcc76;background:#664918;color:#fff8df;position:relative}body.edge-ui #edgeQuickFit[data-clip-status]::after{content:attr(data-clip-status);position:absolute;right:calc(100% + 7px);top:50%;transform:translateY(-50%);font-size:12px;line-height:1.25;font-weight:650;white-space:nowrap;padding:6px 7px;border-radius:8px;border:1px solid #ffcc76;background:#302817;color:#fff2cb;pointer-events:none} </style>");
const html=inject(original),htmlGuarded=inject(guarded);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(u.searchParams.get('guard')==='1'?htmlGuarded:html)}
const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});


const configs=[
{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}];
const report={scope:'Research-only persistent offscreen status in the existing fit button, cap160 and default OFF. Trusted touch 80px then real fit control. Actual page screenshots after toast expires; no physical iOS claim.',rows:[],errors:[],complete:false,releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs)for(const [variant,optIn] of [[1,false]]){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page),tag=cfg.profile.replaceAll(' ','-')+'-'+variant+'-'+(optIn?'on':'off');
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html?guard='+variant,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  const base=await page.evaluate(c=>__qaCap.setup({side:'right',elev:0,plane:0},c),cfg.camera);assert(!base.auto&&!base.protect);
  const initial=await page.evaluate(on=>__qaGuard.optIn(on),optIn);assert.equal(initial.protect,optIn);const initialClip=await page.evaluate(()=>__qaGuard.clip());assert(!initialClip.status);const row={profile:cfg.profile,variant,optIn,base,initial,initialClip,gestures:[]};report.rows.push(row);save();
  const send=(type,x,y)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'?[]:[{x,y,id:1,radiusX:2,radiusY:2,force:1}]});
  for(let trial=0;trial<2;trial++){
   const before=await page.evaluate(()=>__qaGuard.meta()),p=await page.evaluate(()=>__qaCap.pick(0,-80,'right'));
   if(!p){row.gestures.push({trial,reachable:false,before});save();continue}
   await page.evaluate(()=>__qaGuard.reset());await send('touchStart',p.x,p.y);const press=await page.evaluate(()=>({pressed:__qaCap.pressed(),meta:__qaGuard.meta()}));
   for(const t of [.25,.5,.75,1])await send('touchMove',p.x,p.y-80*t);
   const mid=await page.evaluate(()=>__qaGuard.meta());await send('touchEnd',p.x,p.y-80);
   const immediate=await page.evaluate(()=>__qaGuard.meta()),trace=await page.evaluate(()=>__qaCap.trace());
   const png=await page.evaluate(()=>__qa83.capture());fs.writeFileSync(path.join(OUT,tag+'-'+trial+'.png'),Buffer.from(png.png.split(',')[1],'base64'));delete png.png;
   const after=await page.evaluate(()=>__qaGuard.meta());
   const g={trial,reachable:true,before,p,press,mid,immediate,after,trace,png,checks:{picker:press.pressed.field==='elev'&&press.pressed.side==='right',actual:after.actual===after.requested&&after.actual===p.prediction[0]&&after.pose.plane===p.prediction[1],sameDuring:JSON.stringify(before.camera)===JSON.stringify(mid.camera),correctInitialOptIn:variant===1?press.meta.protect===optIn:true,guardAtRelease:variant===1?after.protect===optIn:true,autoOff:!after.auto,visible:after.visible===17&&png.visible.length===17,real:trace.events.some(e=>e.event==='pointerup'&&e.trusted&&e.type==='touch'),toast:variant===1?immediate.toast.includes('挙上 '+after.actual+'°')&&immediate.toast.includes('画面外')===Boolean(immediate.tip?.outside):true,gl:png.err===0}};
   g.clip=await page.evaluate(()=>__qaGuard.clip());assert.equal(Boolean(g.clip.status),Boolean(after.tip?.outside));row.gestures.push(g);save();console.log('GUARD0430',JSON.stringify({profile:cfg.profile,variant,optIn,trial,before:before.actual,after:after.actual,tip:after.tip,guardAfter:after.protect,guardEvents:after.guardEvents,toast:immediate.toast,checks:g.checks}));
  }
  await page.waitForTimeout(2200);let clip=await page.evaluate(()=>__qaGuard.clip());assert(clip.status.includes('165°')&&clip.status.includes('手先が画面外')&&!clip.toastVisible&&clip.content.includes('手先が画面外')&&clip.display!=='none'&&clip.aria.includes('モデル全体を画面に収める'));
  const screenshot=await page.screenshot({path:path.join(OUT,tag+'-clipped-page.png'),timeout:120000});row.clipped={...clip,pagePngSha:H(screenshot)};save();
  await page.locator('#edgeQuickFit').tap({timeout:120000});await page.waitForFunction(()=>!document.getElementById('edgeQuickFit').dataset.clipStatus,{},{timeout:120000});await page.waitForTimeout(300);
  const fitted=await page.evaluate(()=>({clip:__qaGuard.clip(),meta:__qaGuard.meta()}));assert(!fitted.clip.status&&!fitted.clip.tip.outside&&fitted.meta.actual===165&&!fitted.meta.auto&&!fitted.meta.protect);
  const fittedPng=await page.screenshot({path:path.join(OUT,tag+'-fitted-page.png'),timeout:120000});row.fitted={...fitted,pagePngSha:H(fittedPng)};save();await ctx.close()
 }
 report.complete=report.rows.length===2&&report.errors.length===0;report.allChecks=report.rows.every(x=>x.gestures.every(g=>g.reachable&&Object.values(g.checks).every(Boolean)));save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
