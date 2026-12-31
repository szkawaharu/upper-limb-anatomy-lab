/* Research-only combined shoulder gain/framing, no-op, hold slop and
   release-tail candidate, actual trusted long-press swipes on both arms.
   The test uses complete source body and actual input handlers, not
   physical iOS or any approved muscle deformation. */
import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
import {buildReleaseTailCandidate} from '../20261231-0900/release-tail-candidate0900.mjs';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-combined-touch-1330'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const candidate=buildReleaseTailCandidate();assert.equal(H(candidate.html),candidate.manifest.candidateSHA);
const hook=['research/mesh-pack-0830-v077.js','research/gain-guard-hook-0930-v077.js','research/shoulder-candidate-observer-1500.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+String.raw`
let qaCombinedEvents=[];
const qaCombinedState=()=>({meta:__qaGuard.meta(),other:{...v56PoseBySide[v56Inactive()]},pointerCount:pointers.size,hold:holdCandidate?{field:holdCandidate.field,side:holdCandidate.side,start:[...holdCandidate.start]}:null,direct:directDrag?{field:directDrag.field,side:directDrag.side,origin:[...directDrag.origin],last:[...directDrag.last]}:null,moving:v572Moving,pending:v572Pending,dirty,grab:grabMode});
for(const k of ['pointerdown','pointermove','pointerup','pointercancel','lostpointercapture']) document.addEventListener(k,e=>{if(e.target===canvas)qaCombinedEvents.push({kind:k,type:e.pointerType,trusted:e.isTrusted,x:e.clientX,y:e.clientY,id:e.pointerId,t:performance.now(),hold:!!holdCandidate,direct:!!directDrag,pointers:pointers.size})},true);
window.__qaCombined={state:qaCombinedState,resetTrace(){qaCombinedEvents=[];__qaGuard.reset()},trace(){return {events:qaCombinedEvents.slice(),locks:__qaCap.trace().locks}},setup(p,c,protect){
 __qaCap.setup(p,c);if(grabMode)$('edgeQuickGrab').click();if(twistMode)setTwistMode(false);if(!$('v73HeadVisible').checked)$('v73HeadVisible').click();
 state.yaw=c.yaw;state.pitch=c.pitch;state.target=[...c.target];state.zoom=c.zoom;$('cameraAuto').checked=false;$('v572Fit').checked=protect;$('v572Fit').dispatchEvent(new Event('change',{bubbles:true}));clearHold();v572FinishInteraction();render();gl.finish();this.resetTrace();return qaCombinedState();
},pick(dx=0,dy=-80){
 let p=__qaCap.pick(dx,dy,v56Side);if(!p||v73RouteHead(p.x,p.y).head)throw Error('no ordinary nonhead shoulder hit');return p;
},capture(){const c=__qa83.capture();return c;}};
`;
const i=candidate.html.lastIndexOf('})();');assert(i>0);const html=candidate.html.slice(0,i)+hook+'\n'+candidate.html.slice(i);
const expected=new Map;for(const m of candidate.html.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))expected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(candidate.engine)}const f=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)});
const configs=[
 {profile:'iPhone 13',side:'left',camera:{yaw:-2.4504422698000385,pitch:.1,target:[-.13014723911060367,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
 {profile:'iPhone 13',side:'right',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
 {profile:'iPad Pro 11',side:'left',camera:{yaw:-2.4504422698000385,pitch:.1,target:[-.21323231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}},
 {profile:'iPad Pro 11',side:'right',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}
].filter(x=>(!process.env.QA_PROFILE||x.profile.includes(process.env.QA_PROFILE))&&(!process.env.QA_SIDE||x.side===process.env.QA_SIDE));
const report={scope:'Combined latest candidate, actual trusted Chromium touch sequence in device emulation, ordinary full body. No geometry/device/production or clinical claim.',candidate:candidate.manifest,rows:[],errors:[],releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,...(process.env.QA_LOCAL?{executablePath:'/usr/bin/chromium'}:{}),args:['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page),tag=cfg.profile.replaceAll(' ','-')+'-'+cfg.side;
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,name));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(expected.has(name))assert.equal(G(b),expected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa.html',{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  const read=()=>page.evaluate(()=>__qaCombined.state()),trace=()=>page.evaluate(()=>__qaCombined.trace()),idle=()=>page.waitForFunction(()=>{const q=__qaCombined.state();return !q.pointerCount&&!q.hold&&!q.direct&&!q.moving&&!q.pending&&!q.dirty},{},{timeout:120000});
  const setup=(elev,plane,protect)=>page.evaluate(({p,c,protect})=>__qaCombined.setup(p,c,protect),{p:{side:cfg.side,elev,plane},c:cfg.camera,protect});
  const t=(x,y)=>({x,y,id:1,radiusX:2,radiusY:2,force:1}),send=(type,touchPoints)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints});
  for(const protect of [false,true]){
   const row={profile:cfg.profile,side:cfg.side,protect,gestures:[]};report.rows.push(row);save();
   await setup(0,0,protect);await idle();
   for(let z=0;z<2;z++){
    const before=await read();assert.equal(before.meta.visible,17);assert(!before.grab&&!before.meta.auto&&before.meta.protect===protect);
    const p=await page.evaluate(()=>__qaCombined.pick());await page.evaluate(()=>__qaCombined.resetTrace());
    await send('touchStart',[t(p.x,p.y)]);
    // A five-pixel jitter at the second hold must not rotate the camera.
    const j=z?5:0;
    if(j)await send('touchMove',[t(p.x+j,p.y)]);
    await page.waitForFunction(()=>__qaCombined.state().direct?.field==='elev',{},{timeout:15000});
    const held=await read();assert.equal(held.direct.side,cfg.side);assert(equal(held.meta.camera,before.meta.camera));assert(Math.abs(held.direct.origin[0]-(p.x+j))<1);assert(held.pointerCount===1);
    for(const dy of (z?[80]:[20,40,60,80]))await send('touchMove',[t(p.x+j,p.y-dy)]);
    const mid=await read();await send('touchEnd',[]);await idle();const after=await read(),events=await trace();assert(after.meta.visible===17&&!after.meta.glError);
    assert(equal(before.other,after.other));assert(Object.keys(before.meta.pose).filter(k=>!['elev','plane'].includes(k)).every(k=>before.meta.pose[k]===after.meta.pose[k]));assert(equal(held.meta.camera,mid.meta.camera));
    assert(after.meta.actual===after.meta.requested&&after.meta.actual>before.meta.actual&&after.meta.actual-before.meta.actual>=65);assert(after.meta.protect===protect&&!after.meta.auto);
    const touch=events.events.filter(e=>e.trusted&&e.type==='touch');assert(touch.some(e=>e.kind==='pointerup'));if(j)assert(touch.some(e=>e.kind==='pointermove'&&e.hold&&!e.direct));
    const cap=await page.evaluate(()=>__qaCombined.capture());fs.writeFileSync(path.join(OUT,tag+'-'+protect+'-'+z+'.png'),Buffer.from(cap.png.split(',')[1],'base64'));delete cap.png;
    assert.equal(cap.err,0);row.gestures.push({z,p,j,before,held,mid,after,trace:events,cap});save();console.log(tag,protect,z,before.meta.actual,'→',after.meta.actual,after.meta.tip);
   }
   const final=row.gestures.at(-1).after;assert(final.meta.actual>=160);
   const clip=await page.evaluate(()=>__qaGuard.clip());row.clip=clip;assert.equal(Boolean(clip.status),Boolean(final.meta.tip?.outside));
   if(!protect&&clip.status){await page.locator('#edgeQuickFit').tap({timeout:120000});await idle();const fit=await read();row.fit=fit;assert(!fit.meta.tip.outside&&fit.meta.actual===final.meta.actual&&!fit.meta.auto&&!fit.meta.protect);}
   if(protect)assert(!clip.status&&!clip.tip.outside);
   // Reverse a held gesture back to the exact anchor and then cancel
   // another held gesture; subsequent touch must remain usable.
   await setup(47,53,protect);await idle();
   const q=await page.evaluate(()=>__qaCombined.pick(0,-16));await page.evaluate(()=>__qaCombined.resetTrace());await send('touchStart',[t(q.x,q.y)]);await page.waitForFunction(()=>__qaCombined.state().direct?.field==='elev',{},{timeout:15000});for(const dy of [8,16,8,0])await send('touchMove',[t(q.x,q.y-dy)]);await send('touchEnd',[]);await idle();const ret=await read();assert(ret.meta.actual===47&&ret.meta.pose.plane===53&&!ret.pointerCount&&!ret.direct);row.return=ret;save();
   await setup(47,53,protect);await idle();const r=await page.evaluate(()=>__qaCombined.pick(0,-16));await page.evaluate(()=>__qaCombined.resetTrace());await send('touchStart',[t(r.x,r.y)]);await page.waitForFunction(()=>__qaCombined.state().direct?.field==='elev',{},{timeout:15000});await send('touchMove',[t(r.x,r.y-16)]);await send('touchCancel',[]);await idle();const cancel=await read();assert(!cancel.pointerCount&&!cancel.direct&&!cancel.hold&&!cancel.moving);row.cancel={state:cancel,trace:await trace()};assert(row.cancel.trace.events.some(e=>e.kind==='pointercancel'&&e.trusted));save();
  }await ctx.close();
 }
 report.complete=report.rows.length===configs.length*2&&report.rows.every(x=>x.gestures.length===2&&x.return&&x.cancel)&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
