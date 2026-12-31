import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
import {buildHoldSlopCandidate} from './hold-slop-candidate0900.mjs';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-hold-slop-0900'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const candidate=buildHoldSlopCandidate();
const hook=['research/mesh-pack-0830-v077.js','research/gain-guard-hook-0930-v077.js','research/shoulder-candidate-observer-1500.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+String.raw`
const qaHoldEvents=[];
const qaHoldState=()=>({pose:v56ReadPose(),requested:+$('elev').value,actual:settings.elev,plane:+$('plane').value,side:v56Side,neck:v73NeckAngleValue(),camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:[...state.target]},direct:directDrag?{field:directDrag.field,side:directDrag.side,origin:[...directDrag.origin],last:[...directDrag.last]}:null,hold:holdCandidate?{field:holdCandidate.field,side:holdCandidate.side,start:[...holdCandidate.start]}:null,pointers:pointers.size,twistPair:!!twistPair,triple:!!tripleSwipe,neckDrag:!!v73NeckDrag,grab:grabMode,moving:v572Moving,pending:v572Pending,dirty,visible:__labDeepMuscles().visible.length,glError:gl.getError()});
for(const k of ['pointerdown','pointermove','pointerup','pointercancel','lostpointercapture']){
 document.addEventListener(k,e=>{if(e.target!==canvas)return;qaHoldEvents.push({phase:'before',kind:k,x:e.clientX,y:e.clientY,id:e.pointerId,type:e.pointerType,trusted:e.isTrusted,t:performance.now(),camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom},hold:!!holdCandidate,direct:!!directDrag,count:pointers.size})},true);
 canvas.addEventListener(k,e=>qaHoldEvents.push({phase:'after',kind:k,x:e.clientX,y:e.clientY,id:e.pointerId,type:e.pointerType,trusted:e.isTrusted,t:performance.now(),camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom},hold:!!holdCandidate,direct:!!directDrag,count:pointers.size}),false)
}
window.__qaHold={
 setup(p,c,grab=false,pan=false){
  __qaCap.setup(p,c);if(grabMode!==grab)$('edgeQuickGrab').click();
  if(twistMode)setTwistMode(false);if(!$('v73HeadVisible').checked)$('v73HeadVisible').click();if(pan&&cameraGesture!=='pan')$('camPan').click();if(!pan&&cameraGesture!=='rotate')$('camRotate').click();
  state.yaw=c.yaw;state.pitch=c.pitch;state.target=[...c.target];state.zoom=c.zoom;$('cameraAuto').checked=false;$('v572Fit').checked=false;
  clearHold();v572FinishInteraction();render();gl.finish();qaHoldEvents.length=0;return qaHoldState()
 },
 pickArm(dx=0,dy=-80){let p=__qaCap.pick(dx,dy,v56Side);if(!p||v73RouteHead(p.x,p.y).head)throw Error('no ordinary nonhead shoulder hit');return p;},
 pickHead(dx=30,dy=0){const r=canvas.getBoundingClientRect(),loX=Math.max(0,r.left)+12,hiX=Math.min(innerWidth,r.right)-12,loY=Math.max(0,r.top)+12,hiY=Math.min(innerHeight,r.bottom)-12;for(let y=loY;y<hiY;y+=8)for(let x=loX;x<hiX;x+=8){if(x+dx>hiX||y+dy>hiY||document.elementFromPoint(x,y)!==canvas)continue;const a=v73RouteHead(x,y);if(a.head&&!a.overlap)return {x,y}}return null;},
 state:qaHoldState,trace(){return qaHoldEvents.slice()},resetTrace(){qaHoldEvents.length=0}
};
`;
const inject=h=>{const ix=h.lastIndexOf('})();');assert(ix>0);return h.slice(0,ix)+hook+'\n'+h.slice(ix)};const webpages={base:inject(candidate.base),candidate:inject(candidate.html)};
const atlasExpected=new Map();for(const m of candidate.base.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(webpages[u.searchParams.get('mode')])}if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(candidate.engine)}const f=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)});
const configs=[{profile:'iPhone 13',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},{profile:'iPad Pro 11',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}].filter(x=>!process.env.QA_PROFILE||x.profile.includes(process.env.QA_PROFILE));
const modes=process.env.QA_MODE?[process.env.QA_MODE]:['base','candidate'],scenarios=(process.env.QA_SCENARIOS||'clean,jitter,camera,cancel,tap,pinch,grab,head').split(',');
const report={scope:'Trusted Chromium touch from actual full source same-body input handlers; emulated profiles, no physical device or Safari timing claim. Deterministic long-press wobble behavior and ordinary gesture regressions.',manifest:candidate.manifest,rows:[],errors:[],releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);const near=(a,b,t=1e-9)=>Math.abs(a-b)<=t;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,...(process.env.QA_LOCAL?{executablePath:'/usr/bin/chromium'}:{}),args:['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of configs)for(const mode of modes){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page);
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa.html?mode='+mode,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  console.log('LOADED',cfg.profile,mode);
  const read=()=>page.evaluate(()=>__qaHold.state()),settle=async()=>{await page.waitForFunction(()=>{let q=__qaHold.state();return !q.dirty&&!q.pending&&!q.moving&&!q.direct&&!q.hold&&!q.pointers&&!q.neckDrag},{},{timeout:120000});};
  const t=(x,y,id=1)=>({x,y,id,radiusX:2,radiusY:2,force:1}),send=(type,touchPoints)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints});
  const reset=async(grab=false,pan=false,p={side:'right',elev:0,plane:0})=>{await page.evaluate(({p,c,grab,pan})=>__qaHold.setup(p,c,grab,pan),{p,c:cfg.camera,grab,pan});await settle();await page.evaluate(()=>__qaHold.resetTrace());return read()};
  for(const s of scenarios){
   const before=await reset(s==='grab',s==='pan');
   assert(before.visible===17&&!before.pointers&&!before.hold&&!before.direct);
   const p=await page.evaluate(()=>__qaHold.pickArm());assert(p);let held=null,mid=null,note=null;
   console.log('SCENE',cfg.profile,mode,s,p.x,p.y);
   if(s==='clean'||s==='jitter'||s==='grab'){
    await send('touchStart',[t(p.x,p.y)]);
    if(s==='jitter')await send('touchMove',[t(p.x+5,p.y)]);
    if(s!=='grab')await page.waitForFunction(()=>__qaHold.state().direct?.field==='elev',{},{timeout:15000});
    held=await read();assert.equal(held.direct?.field,'elev');
    let x=p.x+(s==='jitter'?5:0);
    for(let dy of [20,40,60,80])await send('touchMove',[t(x,p.y-dy)]);
    await send('touchEnd',[]);
   }else if(s==='camera'||s==='pan'){
    // Three events issued without render observation. If host dispatch delay
    // activates hold before crossing, mark that row rather than claiming a quick swipe.
    await send('touchStart',[t(p.x,p.y)]);await Promise.all([send('touchMove',[t(p.x+5,p.y)]),send('touchMove',[t(p.x+30,p.y)] )]);await send('touchEnd',[]);
   }else if(s==='cancel'||s==='tap'){
    await send('touchStart',[t(p.x,p.y)]);await send('touchMove',[t(p.x+5,p.y)]);await send(s==='cancel'?'touchCancel':'touchEnd',[]);
   }else if(s==='pinch'){
    const q=t(p.x+30,p.y+25,2);await send('touchStart',[t(p.x,p.y)]);await Promise.all([send('touchMove',[t(p.x+5,p.y)]),send('touchStart',[t(p.x+5,p.y),q])]);mid=await read();await send('touchMove',[t(p.x+2,p.y-8),t(q.x+8,q.y+8,2)]);await send('touchEnd',[]);
   }else if(s==='head'){
    const h=await page.evaluate(()=>__qaHold.pickHead());assert(h);await send('touchStart',[t(h.x,h.y)]);await send('touchMove',[t(h.x+30,h.y)]);await send('touchEnd',[]);
   }else throw Error('unknown '+s);
   await settle();const after=await read(),trace=await page.evaluate(()=>__qaHold.trace());assert(after.visible===17&&!after.pointers&&!after.hold&&!after.direct&&!after.moving&&!after.glError);
   const events=trace.filter(x=>x.phase==='before');assert(events.some(x=>x.kind==='pointerdown'&&x.trusted&&x.type==='touch'));
   const jitterEvents=events.filter(x=>x.kind==='pointermove'&&Math.abs(x.x-(p.x+5))<1&&Math.abs(x.y-p.y)<1),jitterPending=jitterEvents.some(x=>x.hold&&!x.direct);
   let cap=null;
   if(['clean','jitter','grab','head'].includes(s)){cap=await page.evaluate(()=>__qa83.capture());const name=cfg.profile.replaceAll(' ','-')+'-'+mode+'-'+s;fs.writeFileSync(path.join(OUT,name+'.png'),Buffer.from(cap.png.split(',')[1],'base64'));delete cap.png;assert(cap.err===0);}
   const row={profile:cfg.profile,mode,scenario:s,before,p,held,mid,after,trace,jitterPending,cap,note};
   report.rows.push(row);save();console.log('HOLD0900',cfg.profile,mode,s,'pose',after.actual,after.plane,'neck',after.neck,'camYawDelta',after.camera.yaw-before.camera.yaw,'held',held?.direct?.field,'jitterPending',jitterPending);
   if(s==='clean'||s==='grab'){assert(after.actual>0);assert(equal(before.camera,after.camera))}
   if(s==='jitter'&&mode==='candidate'&&jitterPending){assert(equal(held.camera,before.camera));assert(equal(after.camera,before.camera));assert(Math.abs(held.direct.origin[0]-(p.x+5))<1)}
   if(['tap','cancel'].includes(s)&&mode==='candidate'){assert(equal(before.pose,after.pose));assert(equal(before.camera,after.camera))}
   if(['camera','pan'].includes(s)&&!events.some(e=>e.direct)){assert(equal(before.pose,after.pose));if(s==='camera')assert(near(Math.abs(after.camera.yaw-before.camera.yaw),30*.008,1e-6));}
   if(s==='head'){assert.equal(after.actual,before.actual);assert(after.neck!==before.neck);assert(equal(after.camera,before.camera))}
  }
  await ctx.close()
 }
 report.comparisons=[];for(const cfg of configs){for(const s of scenarios){const a=report.rows.find(x=>x.profile===cfg.profile&&x.mode==='base'&&x.scenario===s),b=report.rows.find(x=>x.profile===cfg.profile&&x.mode==='candidate'&&x.scenario===s);if(!a||!b)continue;const q={profile:cfg.profile,scenario:s,baseYawDelta:a.after.camera.yaw-a.before.camera.yaw,candidateYawDelta:b.after.camera.yaw-b.before.camera.yaw,basePose:a.after.pose,candidatePose:b.after.pose,poseExact:equal(a.after.pose,b.after.pose),cameraExact:equal(a.after.camera,b.after.camera),pixelExact:a.cap&&b.cap?a.cap.sha===b.cap.sha:null,baseJitterPending:a.jitterPending,candidateJitterPending:b.jitterPending};if(['clean','grab','head'].includes(s)){assert(q.poseExact&&q.cameraExact&&q.pixelExact,'normal gesture regression '+s)}report.comparisons.push(q)}
 const clean=report.rows.find(x=>x.profile===cfg.profile&&x.mode==='candidate'&&x.scenario==='clean'),j=report.rows.find(x=>x.profile===cfg.profile&&x.mode==='candidate'&&x.scenario==='jitter');if(clean&&j&&j.jitterPending){const c={profile:cfg.profile,scenario:'candidate-jitter-vs-clean',poseExact:equal(clean.after.pose,j.after.pose),cameraExact:equal(clean.after.camera,j.after.camera),pixelExact:clean.cap.sha===j.cap.sha};report.comparisons.push(c);assert(c.poseExact&&c.cameraExact&&c.pixelExact,'jitter endpoint differs from clean');}}
 report.complete=report.rows.length===configs.length*modes.length*scenarios.length&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
