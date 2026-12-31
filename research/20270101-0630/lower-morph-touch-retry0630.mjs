/* Research-only combined shoulder gain/framing, no-op, hold slop and
   release-tail candidate, actual trusted long-press swipes on both arms.
   The test uses complete source body and actual input handlers, not
   physical iOS or any approved muscle deformation. */
import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {chromium,devices} from 'playwright';
import {buildReleaseTailCandidate} from '../20261231-0900/release-tail-candidate0900.mjs';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-lower-morph-touch-0630'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const candidate=buildReleaseTailCandidate();assert.equal(H(candidate.html),candidate.manifest.candidateSHA);
const hook=['research/mesh-pack-0830-v077.js','research/gain-guard-hook-0930-v077.js','research/shoulder-candidate-observer-1500.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0400/lower-morph-hook0400.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+String.raw`
let qaCombinedEvents=[];
const qaCombinedState=()=>({meta:__qaGuard.meta(),other:{...v56PoseBySide[v56Inactive()]},pointerCount:pointers.size,hold:holdCandidate?{field:holdCandidate.field,side:holdCandidate.side,start:[...holdCandidate.start]}:null,direct:directDrag?{field:directDrag.field,side:directDrag.side,origin:[...directDrag.origin],last:[...directDrag.last]}:null,moving:v572Moving,pending:v572Pending,dirty,grab:grabMode});
for(const k of ['pointerdown','pointermove','pointerup','pointercancel','lostpointercapture']) document.addEventListener(k,e=>{if(e.target===canvas)qaCombinedEvents.push({kind:k,type:e.pointerType,trusted:e.isTrusted,x:e.clientX,y:e.clientY,id:e.pointerId,t:performance.now(),hold:!!holdCandidate,direct:!!directDrag,pointers:pointers.size})},true);
window.__qaCombined={state:qaCombinedState,resetTrace(){qaCombinedEvents=[];__qaGuard.reset()},trace(){return {events:qaCombinedEvents.slice(),locks:__qaCap.trace().locks}},setup(p,c,protect){
 morph0400Mode='stock';__qaCap.setup(p,c);
 $('sync').checked=true;$('normalLevatorEnable').checked=false;medicalFocus=null;
 for(const [k,v]of Object.entries(v56ReadPose())){const el=$(k);if(!el)continue;if(typeof v==='boolean')el.checked=false;else{el.step='any';el.value='0'}}
 for(const [k,v]of Object.entries(p))if(k!=='side'&&$(k))$(k).value=String(v);
 update();if(grabMode)$('edgeQuickGrab').click();if(twistMode)setTwistMode(false);if(!$('v73HeadVisible').checked)$('v73HeadVisible').click();
 state.yaw=c.yaw;state.pitch=c.pitch;state.target=[...c.target];state.zoom=c.zoom;$('cameraAuto').checked=false;$('v572Fit').checked=protect;$('v572Fit').dispatchEvent(new Event('change',{bubbles:true}));clearHold();v572FinishInteraction();render();gl.finish();this.resetTrace();return qaCombinedState();
},pick(dx=0,dy=-80){
 let p=__qaCap.pick(dx,dy,v56Side);if(!p||v73RouteHead(p.x,p.y).head)throw Error('no ordinary nonhead shoulder hit');return p;
},capture(){return __qa83.capture();},
 morph(mode,oneAxis=false){morph0400Mode=mode;$('v58Drag2D').checked=!oneAxis;__qaMorph0400.reset();this.resetTrace();return this.morphState()},
 morphState(){return {state:qaCombinedState(),guard:morph0400Guard(),stats:{...morph0400Stats},draws:morph0400Draws.slice(),oneAxis:!$('v58Drag2D').checked,sync:settings.sync,mode:morph0400Mode,mirror:v56DrawMirror,twist:twistMode}},
 async morphCapture(){const state=this.morphState();const cap=await this.capture();return {state:this.morphState(),before:state,cap}}
};
`;
const i=candidate.html.lastIndexOf('})();');assert(i>0);const html=candidate.html.slice(0,i)+hook+'\n'+candidate.html.slice(i);
const expected=new Map;for(const m of candidate.html.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))expected.set(m[1],m[2]);
const payload=new Map(fs.readdirSync(process.env.QA_PAYLOAD).map(f=>[f,fs.readFileSync(path.join(process.env.QA_PAYLOAD,f))]));
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){const b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}if(u.pathname==='/joint-drag-v077-edge.js'){res.writeHead(200,{'Content-Type':types['.js']});return res.end(candidate.engine)}const f=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)});
const cfgs=[
 {profile:'iPhone 13',side:'right',camera:{yaw:2.4504422698000385,pitch:.1,target:[-.02525276088939632,.7073246965076685,-.37325138310752354],zoom:7.020372303691905}},
 {profile:'iPad Pro 11',side:'right',camera:{yaw:2.4504422698000385,pitch:.1,target:[.05783231405294194,.6821762232745618,-.30779221466893864],zoom:6.806663101889919}}
].filter(x=>!process.env.QA_PROFILE||x.profile.includes(process.env.QA_PROFILE));
const report={scope:'Research-only trusted Chromium touchscreen input on full body, same combined gesture candidate plus new lower LOD CPU/GPU, unsupported guard fallback. Chromium device emulation, not physical mobile or native WebKit performance.',candidate:candidate.manifest,rows:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await chromium.launch({headless:true,args:['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
 for(const cfg of cfgs){
  const ctx=await browser.newContext(devices[cfg.profile]),page=await ctx.newPage(),cdp=await ctx.newCDPSession(page),tag=cfg.profile.replaceAll(' ','-');const row={profile:cfg.profile,gestures:[],fallback:[],failures:[]};report.rows.push(row);save();
  page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
  await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{const b=fs.readFileSync(path.join(CACHE,name));assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(expected.has(name))assert.equal(G(b),expected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
  await page.goto('http://127.0.0.1:'+server.address().port+'/__qa.html',{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
  row.uploads=await page.evaluate(()=>__qaMorph0400.load());assert.equal(row.uploads.faces,156276);save();
  const read=()=>page.evaluate(()=>__qaCombined.morphState()),trace=()=>page.evaluate(()=>__qaCombined.trace()),idle=()=>page.waitForFunction(()=>{const q=__qaCombined.state();return !q.pointerCount&&!q.hold&&!q.direct&&!q.moving&&!q.pending&&!q.dirty},{},{timeout:120000});
  const setup=async(p,mode,oneAxis=false)=>{await page.evaluate(({p,c,mode,oneAxis})=>{__qaCombined.setup(p,c,false);__qaCombined.morph(mode,oneAxis)},{p,c:cfg.camera,mode,oneAxis});await idle()};
  const t=(x,y)=>({x,y,id:1,radiusX:2,radiusY:2,force:1}),send=(type,touchPoints)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints});
  async function capture(n){let q=await page.evaluate(()=>__qaCombined.morphCapture());const body=Buffer.from(q.cap.png.split(',')[1],'base64');fs.writeFileSync(path.join(OUT,tag+'-'+n+'.png'),body);delete q.cap.png;assert(q.cap.err===0&&!q.cap.software&&!q.cap.webgl2&&q.state.state.meta.visible===17);q.file=tag+'-'+n+'.png';return q}
  async function drag(dys,cancel=false){
   const before=await read(),dy=-Math.max(...dys);const p=await page.evaluate(dy=>__qaCombined.pick(0,dy),dy);
   await page.evaluate(()=>__qaCombined.resetTrace());await send('touchStart',[t(p.x,p.y)]);await page.waitForFunction(()=>__qaCombined.state().direct?.field==='elev',{},{timeout:15000});const held=await read();
   assert.equal(held.state.direct.side,before.state.meta.side);assert(equal(held.state.meta.camera,before.state.meta.camera));
   for(const dy of dys)await send('touchMove',[t(p.x,p.y-dy)]);
   const mid=await read();await send(cancel?'touchCancel':'touchEnd',[]);await idle();const after=await read(),events=await trace();
   assert(!after.state.pointerCount&&!after.state.direct&&!after.state.hold&&!after.state.moving);
   assert(after.state.meta.actual===after.state.meta.requested&&equal(before.state.other,after.state.other));
   assert(Object.keys(before.state.meta.pose).filter(k=>!['elev','plane'].includes(k)).every(k=>before.state.meta.pose[k]===after.state.meta.pose[k]));
   assert(events.events.some(e=>e.trusted&&e.type==='touch'&&e.kind===(cancel?'pointercancel':'pointerup')));
   return {p,before,held,mid,after,trace:events};
  }
  // Default 2-axis gesture: exactly the former user-visible two-swipe problem,
  // record guard entries/exits without manufacturing an in-guard trajectory.
  for(const mode of ['gpu','cpu']){
   try{await setup({side:'right',elev:0,plane:0},mode);
   const test={type:'default-2axis',mode,gestures:[]};row.gestures.push(test);
   for(let i=0;i<2;i++){const g=await drag(i?[80]:[20,40,60,80]);assert(g.after.state.meta.actual-g.before.state.meta.actual>=65);g.capture=await capture(mode+'-default-'+i);test.gestures.push(g);save()}
   assert(test.gestures.at(-1).after.state.meta.actual>=160);
   }catch(e){row.failures.push({mode,phase:'default-2axis',error:String(e)});save()}
   try{
   // Explicit existing one-axis setting isolates the supported sagittal
   // guard. Starting plane is 90; a trusted touch drives the change.
   await setup({side:'right',elev:30,plane:90},mode,true);
   const guard={type:'existing-1axis-plane90',mode,initial:await capture(mode+'-guard-start'),gestures:[]};row.gestures.push(guard);save();assert(guard.initial.state.guard);
   const g=await drag([20,40,60,80]);g.capture=await capture(mode+'-guard-end');guard.gestures.push(g);save();console.log('ONEAXIS',mode,JSON.stringify({before:g.before.state.meta.pose,after:g.after.state.meta.pose,guard:g.after.guard,oneAxis:g.after.oneAxis,sync:g.after.sync,mode:g.after.mode}));assert(g.after.guard&&g.after.state.meta.actual>30&&g.after.state.meta.pose.plane===90);
   const ret=await drag([8,16,8,0]);ret.capture=await capture(mode+'-guard-return');guard.gestures.push(ret);save();assert(ret.after.guard&&ret.after.state.meta.actual===g.after.state.meta.actual);assert.equal(ret.capture.cap.sha,g.capture.cap.sha);
   const cancel=await drag([8,16],true);cancel.capture=await capture(mode+'-guard-cancel');guard.gestures.push(cancel);save();assert(cancel.after.guard);
   if(mode==='gpu')assert(cancel.capture.state.stats.uploads===0&&cancel.capture.state.stats.cpuUpdates===0&&cancel.capture.state.stats.gpuDraws>0);
   if(mode==='cpu')assert(cancel.capture.state.stats.uploads>0&&cancel.capture.state.stats.cpuUpdates>0);
   }catch(e){row.failures.push({mode,phase:'existing-1axis-plane90',error:String(e)});save()}
  }
  // Same input conditions/pose results, record both pixel captures for
  // independent CPU/GPU comparison with no timing assertion.
  for(const type of ['default-2axis','existing-1axis-plane90']){
   const [a,b]=row.gestures.filter(x=>x.type===type);try{assert(a&&b&&a.gestures.length===b.gestures.length);for(let i=0;i<a.gestures.length;i++)assert(equal(a.gestures[i].after.state.meta.pose,b.gestures[i].after.state.meta.pose));}catch(e){row.failures.push({phase:type+'-paired',error:String(e)});save()}
  }
  // Deliberately out of guard: same scene in stock vs GPU must be byte
  // identical. Do not extrapolate corrected geometry to unknown movement.
  for(const [label,p]of [['plane89',{side:'right',elev:60,plane:89}],['elbow',{side:'right',elev:60,plane:90,elbow:30}],['high',{side:'right',elev:175,plane:90}],['left',{side:'left',elev:60,plane:90}]]){
   await setup(p,'stock');const a=await capture('fallback-'+label+'-stock');
   await setup(p,'gpu');const b=await capture('fallback-'+label+'-gpu');assert(!b.state.guard&&b.state.draws.length===0);assert(equal(a.state.state.meta.pose,b.state.state.meta.pose));assert.equal(a.cap.sha,b.cap.sha);row.fallback.push({label,stock:a,gpu:b});save();
  }
  await ctx.close()
 }
 report.complete=report.rows.length===cfgs.length&&report.rows.every(x=>x.gestures.length===4&&x.fallback.length===4&&!x.failures.length)&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
