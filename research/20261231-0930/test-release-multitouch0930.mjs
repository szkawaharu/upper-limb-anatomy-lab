import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,webkit,devices} from 'playwright';
import {buildReleaseTailCandidate} from '../20261231-0900/release-tail-candidate0900.mjs';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-release-multitouch-0930'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530'),BROWSER=process.env.QA_BROWSER||'chromium';fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),candidate=buildReleaseTailCandidate();
const hook=['research/mesh-pack-0830-v077.js','research/gain-guard-hook-0930-v077.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+String.raw`
const qaTailEvents=[];let qaTailFinish=0,qaTailRender=0;const finish0=v572FinishInteraction,render0=render;
v572FinishInteraction=function(...a){qaTailFinish++;return finish0.apply(this,a)};render=function(...a){qaTailRender++;return render0.apply(this,a)};
for(const k of ['pointerdown','pointermove','pointerup','pointercancel','lostpointercapture'])document.addEventListener(k,e=>{if(e.target!==canvas)return;qaTailEvents.push({kind:k,id:e.pointerId,x:e.clientX,y:e.clientY,trusted:e.isTrusted,type:e.pointerType,time:performance.now(),count:pointers.size,neck:!!v73NeckDrag,direct:!!directDrag})},true);
const qaTailState=()=>({pose:v56ReadPose(),side:v56Side,neck:v73NeckAngleValue(),camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},requested:{elev:+$('elev').value,axial:+$('axial').value,pronation:+$('pronation').value},moving:v572Moving,pending:v572Pending,dirty,pointers:pointers.size,direct:!!directDrag,hold:!!holdCandidate,neckDrag:!!v73NeckDrag,tripleLock:tripleGestureLock,twistPair:!!twistPair,finishes:qaTailFinish,renders:qaTailRender,visible:__labDeepMuscles().visible.length,glError:gl.getError()});
window.__qaTail={
 setup(c,s){__qaCap.setup({side:'right',elev:0,plane:0},c);if(grabMode)$('edgeQuickGrab').click();if(twistMode)setTwistMode(false);if(v73NeckAngleValue()!==0)v73SetNeck(0);if(!$('v73HeadVisible').checked)$('v73HeadVisible').click();$('directJointChoice').value='auto';if(s==='twist'||s==='triple'){setTwistMode(true);$('directJointChoice').value=s==='twist'?'pronation':'axial'}state.yaw=c.yaw;state.pitch=c.pitch;state.zoom=c.zoom;state.target=[...c.target];$('cameraAuto').checked=false;$('v572Fit').checked=false;v572FinishInteraction();render();gl.finish();qaTailEvents.length=0;qaTailFinish=qaTailRender=0;return qaTailState()},
 find(kind,dx=0,dy=0){const r=canvas.getBoundingClientRect(),loX=Math.max(0,r.left)+45,hiX=Math.min(innerWidth,r.right)-45,loY=Math.max(0,r.top)+45,hiY=Math.min(innerHeight,r.bottom)-45;for(let y=loY;y<hiY;y+=8)for(let x=loX;x<hiX;x+=8){if(x+dx>hiX||y+dy>hiY||document.elementFromPoint(x,y)!==canvas)continue;const a=v73RouteHead(x,y);if(kind==='head'&&a.head&&!a.overlap)return {x,y};if(kind==='empty'&&!a.head&&!a.overlap&&!a.arm)return {x,y};if(kind==='twist'&&!a.head&&!a.overlap)return {x,y}}return null},
 findMulti(kind){
  const r=canvas.getBoundingClientRect(),L=Math.max(0,r.left),R=Math.min(innerWidth,r.right),T=Math.max(0,r.top),B=Math.min(innerHeight,r.bottom);
  const starts=kind==='twist'?[[-16,0],[16,0]]:kind==='triple'?[[-14,0],[14,0],[0,18]]:[[-14,0],[14,0]];
  const ends=kind==='twist'?[[-12,-12],[12,12]]:kind==='triple'?[[16,0],[44,0],[30,18],[6,20],[34,20]]:[[-24,5],[24,5]];
  const safe=(x,y)=>x>L+3&&x<R-3&&y>T+3&&y<B-3&&document.elementFromPoint(x,y)===canvas;
  const options=[];for(let y=T+55;y<B-55;y+=10)for(let x=L+55;x<R-55;x+=10){
   if(![...starts,...ends].every(([dx,dy])=>safe(x+dx,y+dy)))continue;
   if(starts.some(([dx,dy])=>{const q=v73RouteHead(x+dx,y+dy);return q.head||q.overlap}))continue;
   options.push({x,y,score:Math.hypot(x-(L+R)/2,y-(T+B)/2)})
  }
  options.sort((a,b)=>a.score-b.score);return options[0]||null;
 },
 state:qaTailState,trace(){return qaTailEvents.slice()},reset(){qaTailEvents.length=0;qaTailFinish=qaTailRender=0},
 duplicate(id){canvas.dispatchEvent(new PointerEvent('lostpointercapture',{pointerId:id,pointerType:'mouse',bubbles:true,clientX:0,clientY:0}));return qaTailState()},
 untrusted(p){canvas.dispatchEvent(new PointerEvent('pointerdown',{pointerId:941,pointerType:'mouse',clientX:p.x,clientY:p.y,bubbles:true,cancelable:true}));canvas.dispatchEvent(new PointerEvent('pointerup',{pointerId:941,pointerType:'mouse',clientX:p.x+40,clientY:p.y+20,bubbles:true,cancelable:true}));return qaTailState()}
};
`;
const inject=h=>{const ix=h.lastIndexOf('})();');assert(ix>0);return h.slice(0,ix)+hook+'\n'+h.slice(ix)};const pages={base:inject(candidate.base),candidate:inject(candidate.html)};const atlasExpected=new Map();for(const m of candidate.base.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(pages[u.searchParams.get('mode')])}if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(candidate.engine)}const f=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)});
const report={calibration:null,stages:[],scope:'Actual full source anatomy in Chromium trusted pointer tails and touch regressions; ordinary WebKit trusted mouse delivered-move regression only, not physical device Safari. Synthetic release is explicitly untrusted.',browser:BROWSER,manifest:candidate.manifest,rows:[],errors:[],releaseReady:false};const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
const camera={yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905};
const scenarios=process.env.QA_SCENARIOS?process.env.QA_SCENARIOS.split(','):BROWSER==='chromium'?['cameraDelivered','cameraTail','headDelivered','headTail','twist','triple','pinch','untrusted']:['cameraDelivered','headDelivered','untrusted'];const modes=process.env.QA_MODE?[process.env.QA_MODE]:['base','candidate'];
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),close=(a,b)=>Math.abs(a-b)<1e-8;
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await(BROWSER==='chromium'?chromium:webkit).launch(BROWSER==='chromium'?{headless:true,args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 // Calibrate the actual CDP partial-release convention on an independent empty page.
 // This checks the browser driver only, without the anatomy app or any synthetic dispatch.
 if(BROWSER==='chromium'&&scenarios.includes('triple')){
  const ctx=await browser.newContext(devices['iPhone 13']),p=await ctx.newPage(),cdp=await ctx.newCDPSession(p);
  await p.setContent('<meta name="viewport" content="width=device-width,initial-scale=1"><style>html,body{margin:0;touch-action:none;width:100%;height:100%}</style>');
  await p.evaluate(()=>{window.events=[];window.active=new Set;for(const k of ['pointerdown','pointerup','pointercancel','pointermove'])document.addEventListener(k,e=>{if(e.type==='pointerdown')active.add(e.pointerId);if(e.type==='pointerup'||e.type==='pointercancel')active.delete(e.pointerId);events.push({kind:k,id:e.pointerId,x:e.clientX,y:e.clientY,trust:e.isTrusted,active:[...active]})})});
  const a={x:150,y:300,id:1},b={x:180,y:300,id:2},c={x:165,y:320,id:3};
  const send=(type,touchPoints)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints});
  await send('touchStart',[a]);await send('touchStart',[a,b]);await send('touchStart',[a,b,c]);
  await send('touchEnd',[c]);
  report.calibration=await p.evaluate(()=>({active:[...active],events}));save();
  const down=report.calibration.events.filter(e=>e.kind==='pointerdown'),up=report.calibration.events.filter(e=>e.kind==='pointerup');
  assert(down.length===3&&up.length===1&&up[0].id===down[2].id&&report.calibration.active.length===2&&[...down,...up].every(e=>e.trust),'CDP partial-release calibration failed');
  await send('touchEnd',[]);report.calibration.afterAll=await p.evaluate(()=>({active:[...active],events}));save();assert.equal(report.calibration.afterAll.active.length,0);
  await ctx.close();
 }
 for(const mode of modes){
  const profile=devices['iPhone 13'],ctx=await browser.newContext(profile),page=await ctx.newPage(),cdp=BROWSER==='chromium'?await ctx.newCDPSession(page):null;
  page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
  await page.route('**/*.stl',async route=>{const n=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,n));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(n))assert.equal(G(b),atlasExpected.get(n));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa.html?mode='+mode,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});console.log('LOADED',BROWSER,mode);
  const read=()=>page.evaluate(()=>__qaTail.state()),settle=()=>page.waitForFunction(()=>{const q=__qaTail.state();return !q.dirty&&!q.pending&&!q.moving&&!q.pointers&&!q.direct&&!q.hold&&!q.neckDrag},{},{timeout:120000});
  const t=(x,y,id=1)=>({x,y,id,radiusX:2,radiusY:2,force:1}),touch=(type,touchPoints)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints});
  const mouse=async(type,x,y)=>{if(cdp)return cdp.send('Input.dispatchMouseEvent',{type,x,y,button:type==='mouseMoved'?'none':'left',buttons:type==='mousePressed'||type==='mouseMoved'?1:0,clickCount:1});if(type==='mousePressed'){await page.mouse.move(x,y);return page.mouse.down()}if(type==='mouseMoved')return page.mouse.move(x,y);return page.mouse.up()};
  for(const s of scenarios){
   await page.evaluate(({camera,s})=>__qaTail.setup(camera,s),{camera,s});await settle();await page.evaluate(()=>__qaTail.reset());const before=await read();assert(before.visible===17&&!before.pointers);
   const kind=s.startsWith('head')?'head':s==='twist'||s==='triple'?'twist':'empty';const p=await page.evaluate(({kind,s})=>['twist','triple','pinch'].includes(s)?__qaTail.findMulti(s):__qaTail.find(kind,s.startsWith('head')?35:s.startsWith('camera')?35:0,s.startsWith('camera')?10:0),{kind,s});assert(p,'no usable point '+s);
   console.log('SCENE',BROWSER,mode,s,p);
   if(s.startsWith('camera')||s.startsWith('head')){
    await mouse('mousePressed',p.x,p.y);const x=p.x+35,y=p.y+(s.startsWith('camera')?10:0);
    if(s.endsWith('Delivered'))await mouse('mouseMoved',x,y);
    await mouse('mouseReleased',x,y);
   }else if(s==='twist'){
    const a=t(p.x-16,p.y,1),b=t(p.x+16,p.y,2);await touch('touchStart',[a]);await touch('touchStart',[a,b]);const press=await read();assert(press.pointers===2&&press.twistPair,'two actual captured pointers required '+JSON.stringify(press));await touch('touchMove',[t(p.x-12,p.y-12,1),t(p.x+12,p.y+12,2)]);await touch('touchEnd',[]);
   }else if(s==='triple'){
    const a=t(p.x-14,p.y,1),b=t(p.x+14,p.y,2),c=t(p.x,p.y+18,3);await touch('touchStart',[a]);await touch('touchStart',[a,b]);await touch('touchStart',[a,b,c]);const press=await read();assert(press.pointers===3&&press.tripleLock,'three actual captured pointers required '+JSON.stringify(press));const m=[t(a.x+30,a.y,1),t(b.x+30,b.y,2),t(c.x+30,c.y,3)];await touch('touchMove',m);const beforePartial=await read();await touch('touchEnd',[m[2]]);const released=await read(),partialTrace=await page.evaluate(()=>__qaTail.trace());const stage={mode,scenario:s,press,beforePartial,released,partialTrace};report.stages.push(stage);save();
    const downs=partialTrace.filter(e=>e.kind==='pointerdown'),ups=partialTrace.filter(e=>e.kind==='pointerup');assert(downs.length===3&&ups.length===1&&ups[0].id===downs[2].id&&ups[0].trusted,'partial release did not release only third actual pointer');
    assert(released.pointers===2&&released.tripleLock,'partial release must preserve actual triple lock '+JSON.stringify(released));await touch('touchMove',[t(m[0].x-10,m[0].y+20,1),t(m[1].x-10,m[1].y+20,2)]);stage.remainingMove=await read();stage.remainingTrace=await page.evaluate(()=>__qaTail.trace());save();assert(stage.remainingMove.pointers===2&&stage.remainingMove.tripleLock&&eq(released.pose,stage.remainingMove.pose)&&eq(released.camera,stage.remainingMove.camera),'partial triple lock must prevent two-finger cross-mode motion');await touch('touchEnd',[]);
   }else if(s==='pinch'){
    const a=t(p.x-14,p.y,1),b=t(p.x+14,p.y,2);await touch('touchStart',[a]);await touch('touchStart',[a,b]);const press=await read();report.stages.push({mode,scenario:s,press,trace:await page.evaluate(()=>__qaTail.trace())});save();assert(press.pointers===2&&!press.twistPair&&!press.tripleLock,'pinch requires two actual non-twist pointers '+JSON.stringify(press));await touch('touchMove',[t(a.x-10,a.y+5,1),t(b.x+10,b.y+5,2)]);await touch('touchEnd',[]);
   }else if(s==='untrusted')await page.evaluate(p=>__qaTail.untrusted(p),p);
   await settle();const after=await read(),trace=await page.evaluate(()=>__qaTail.trace());assert(after.visible===17&&!after.glError&&!after.pointers&&!after.direct&&!after.hold&&!after.neckDrag&&!after.tripleLock&&!after.twistPair);
   const d=trace.find(e=>e.kind==='pointerdown'),up=trace.find(e=>e.kind==='pointerup');assert(d&&up);if(s!=='untrusted'){assert(d.trusted&&up.trusted)}else{assert(!d.trusted&&!up.trusted);assert(eq(before.camera,after.camera)&&eq(before.pose,after.pose)&&before.neck===after.neck)}
   const tailOnly=s.endsWith('Tail')&&!trace.some(e=>e.kind==='pointermove'&&e.id===d.id&&e.time>d.time&&e.time<up.time)&&Math.hypot(up.x-d.x,up.y-d.y)>1;
   // Duplicate lost-capture after completed real/synthetic gesture must be inert.
   const duplicateBefore=await read();await page.evaluate(id=>__qaTail.duplicate(id),d.id);await settle();const duplicateAfter=await read();
   if(mode==='candidate'){assert.equal(duplicateAfter.finishes,duplicateBefore.finishes);assert.equal(duplicateAfter.renders,duplicateBefore.renders)}
   const cap=await page.evaluate(()=>__qa83.capture());const tag=BROWSER+'-'+mode+'-'+s;fs.writeFileSync(path.join(OUT,tag+'.png'),Buffer.from(cap.png.split(',')[1],'base64'));delete cap.png;assert(cap.err===0);
   const row={mode,scenario:s,before,after,trace,tailOnly,duplicateBefore,duplicateAfter,cap};report.rows.push(row);save();console.log('TAIL0900',BROWSER,mode,s,'tailOnly',tailOnly,'yaw',after.camera.yaw-before.camera.yaw,'neck',after.neck-before.neck,'axial',after.pose.axial,'pron',after.pose.pronation,'duplicate finish',duplicateAfter.finishes-duplicateBefore.finishes);
   if(s==='cameraDelivered'||(s==='cameraTail'&&mode==='candidate'))assert(close(Math.abs(after.camera.yaw-before.camera.yaw),35*.008)&&close(Math.abs(after.camera.pitch-before.camera.pitch),10*.008));
   if(s==='headDelivered'||(s==='headTail'&&mode==='candidate'))assert(after.neck!==before.neck&&eq(before.camera,after.camera));
   if(s==='twist')assert(after.pose.pronation!==before.pose.pronation&&eq(before.camera,after.camera));
   if(s==='triple')assert(after.pose.axial!==before.pose.axial&&eq(before.camera,after.camera));
   if(s==='pinch')assert(after.camera.zoom!==before.camera.zoom&&eq(before.pose,after.pose));
  }
  await ctx.close()
 }
 report.comparisons=[];
 for(const s of scenarios.filter(s=>!s.endsWith('Tail'))){const a=report.rows.find(r=>r.mode==='base'&&r.scenario===s),b=report.rows.find(r=>r.mode==='candidate'&&r.scenario===s);if(!a||!b)continue;const q={scenario:s,poseExact:eq(a.after.pose,b.after.pose),cameraExact:eq(a.after.camera,b.after.camera),neckExact:a.after.neck===b.after.neck,pixelExact:a.cap.sha===b.cap.sha};assert(q.poseExact&&q.cameraExact&&q.neckExact&&q.pixelExact,s);report.comparisons.push(q)}
 if(BROWSER==='chromium')for(const k of ['camera','head']){const a=report.rows.find(r=>r.mode==='candidate'&&r.scenario===k+'Delivered'),b=report.rows.find(r=>r.mode==='candidate'&&r.scenario===k+'Tail'),c=report.rows.find(r=>r.mode==='base'&&r.scenario===k+'Tail');if(!a||!b)continue;const q={scenario:k+'TailVsDelivered',tailOnly:b.tailOnly,baselineTailOnly:c?.tailOnly??null,poseExact:eq(a.after.pose,b.after.pose),cameraExact:eq(a.after.camera,b.after.camera),neckExact:a.after.neck===b.after.neck,pixelExact:a.cap.sha===b.cap.sha,baselineBeforeAfterPoseExact:c?eq(c.before.pose,c.after.pose):null,baselineBeforeAfterCameraExact:c?eq(c.before.camera,c.after.camera):null,baselineBeforeAfterNeckExact:c?c.before.neck===c.after.neck:null};assert(q.poseExact&&q.cameraExact&&q.neckExact&&q.pixelExact,k);report.comparisons.push(q)}
 report.complete=report.rows.length===modes.length*scenarios.length&&!report.errors.length;save();assert(report.complete)
}catch(e){report.failure=String(e);save();throw e}finally{save();if(browser)await browser.close();server.close()}
