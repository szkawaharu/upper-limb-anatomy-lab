// Research-only stage profiling on ordinary full source atlas. The application
// is not modified; candidate variants are separate runtime experiments.
import { webkit, devices } from 'playwright';
import { mkdirSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';
import { makeBaseline } from './drag-pole-edge-20261226.mjs';
const out='test-results/swipe-stage-profile-20261226';mkdirSync(out,{recursive:true});
const instrument=String.raw`
window.__qaPoleEdge={
 ready(){return {real:realReady,hand:handReady,thorax:v57State.mode,loaded:v58Meshes.size,expected:V60_ALL.length,software:SOFTWARE,overlay:$('v63Loading').hidden,headVisible:$('v73HeadVisible').checked,autoFit:$('cameraAuto').checked,autoProtect:$('v572Fit').checked}},
 configure(elev,yaw,plane=0){v56ChooseSide('right');disableCameraAuto();state.yaw=yaw;state.pitch=.12;state.zoom=6;
  for(const [k,v] of Object.entries({elev,plane,elbow:41,axial:12,pronation:27}))$(k).value=String(v);
  if(!$('v58Drag2D').checked)$('v58Drag2D').click();if(twistMode)setTwistMode(false);$('directJointChoice').value='elev';
  if(!grabMode)$('grabModeToggle').click();if($('v73HeadVisible').checked)$('v73HeadVisible').click();
  v572FlushPose();update();render();
 },
 point(avail,sign,pointerSafe=false){const r=canvas.getBoundingClientRect(),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom);
  const y=sign<0?top+avail+1:bottom-avail-1,endY=y+sign*avail;
  if(y<=top||y>=bottom||endY<=top||endY>=bottom)return null;
  for(const f of [.5,.35,.65,.2,.8,.1,.9]){const x=left+(right-left)*f;
   if(!pointerSafe||((document.elementFromPoint(x,y)===canvas)&&(document.elementFromPoint(x,endY)===canvas)&&!v73RouteHead(x,y).head))return {x,y,endY,top,bottom}}
  return null;
 },
 read(){return {elev:Number($('elev').value),plane:Number($('plane').value),elbow:Number($('elbow').value),axial:Number($('axial').value),pronation:Number($('pronation').value),cameraAuto:$('cameraAuto').checked,protect:$('v572Fit').checked,grab:grabMode,active:!!directDrag,gl:gl.getError(),snapshotElev:settings.elev}},
 trace(elev,yaw,available){this.configure(elev,yaw);const sign=elev===0?-1:1,p=this.point(available,sign);if(!p)throw Error('canvas travel unavailable');
  const start=this.read(),d={field:'elev',side:'right',origin:[p.x,p.y],last:[p.x,p.y],anchorPose:v622Pose(),directionLock:null,accum:0,planeAccum:0};
  let maxOnePixel=0,previous=elev,values=[],elapsed=performance.now();
  for(let i=1;i<=available;i++){d.last=[p.x,p.y+sign*i];v622Drag(d,0,sign);const q=this.read();if(q.gl!==0)throw Error('GL error in solver trace: '+q.gl);maxOnePixel=Math.max(maxOnePixel,Math.abs(q.elev-previous));previous=q.elev;values.push(q.elev);}
  const end=this.read();elapsed=performance.now()-elapsed;
  d.last=d.origin.slice();v622Drag(d,0,0,true);const returned=this.read();v572FlushPose();update();render();
  return {elev,yaw,available,start,end,returned,maxOnePixel,values,elapsed,scope:'direct source solver with real rig, no pointer timing claim'};
 }
};

const qaProfile={active:false,mode:'baseline',samples:{},trace:[],projectCalls:0,requestCalls:0};
function qaTime(name,fn){if(!qaProfile.active)return fn();const t=performance.now();try{return fn()}finally{(qaProfile.samples[name]??=[]).push(performance.now()-t)}}
const qaOriginalCompute=compute,qaOriginalPose=makeRealPose,qaOriginalUpdate=update,qaOriginalRender=render,qaOriginalFlush=v572FlushPose,qaOriginalRequest=request,qaOriginalDrag=v622Drag;
compute=function(...a){return qaTime('compute',()=>qaOriginalCompute(...a))};
makeRealPose=function(...a){return qaTime('makeRealPose',()=>qaOriginalPose(...a))};
update=function(...a){return qaTime('update',()=>qaOriginalUpdate(...a))};
render=function(...a){return qaTime('renderCPU',()=>qaOriginalRender(...a))};
v572FlushPose=function(...a){if(!v572Pending)return qaOriginalFlush(...a);return qaTime('poseFlush',()=>qaOriginalFlush(...a))};
request=function(...a){if(qaProfile.active)qaProfile.requestCalls++;return qaOriginalRequest(...a)};
v622Drag=function(...a){
 if(!qaProfile.active)return qaOriginalDrag(...a);const original=v622Project;
 let project=original;
 if(qaProfile.mode==='projector'){
  // One basis for one synchronous drag solve; no caching across frames or camera changes.
  const z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)];
  const x=norm(cross([0,1,0],z)),y=cross(z,x),s=Math.max(1,canvas.clientHeight)/Math.max(.01,state.zoom);
  project=(p,side)=>{if(side==='left')p=v56Reflect(p);return [dot(p,x)*s,-dot(p,y)*s]};
 }
 v622Project=(p,side)=>{qaProfile.projectCalls++;return project(p,side)};
 try{return qaTime('dragSolve',()=>qaOriginalDrag(...a))}
 finally{
  v622Project=original;
  const d=a[0];qaProfile.trace.push({position:d?.last?.slice(),elev:Number($('elev').value),plane:Number($('plane').value),finalize:!!a[3]});
 }
};
window.__qaStage={
 begin(mode){
  if(qaProfile.active)throw Error('profile already active');
  qaProfile.mode=mode;qaProfile.samples={};qaProfile.trace=[];qaProfile.projectCalls=0;qaProfile.requestCalls=0;
  window.__qaSkipUnchangedDirectDirty=mode==='dirty';window.__qaSkipPreStatus=mode==='statuses';qaProfile.active=true;
 },
 end(){
  qaProfile.active=false;window.__qaSkipUnchangedDirectDirty=false;window.__qaSkipPreStatus=false;
  const stat={};for(const [n,a]of Object.entries(qaProfile.samples)){const s=a.slice().sort((a,b)=>a-b);stat[n]={count:s.length,total:a.reduce((x,y)=>x+y,0),median:s[Math.floor((s.length-1)/2)],p95:s[Math.ceil(.95*s.length)-1]}}
  return {mode:qaProfile.mode,stat,trace:qaProfile.trace,projectCalls:qaProfile.projectCalls,requestCalls:qaProfile.requestCalls,reading:window.__qaPoleEdge.read(),statusTexts:Object.fromEntries(['deltoidStatus','brachioradialisStatus','pronatorTeresStatus','supinatorStatus','flexorCarpiRadialisStatus','flexorCarpiUlnarisStatus','palmarisLongusStatus','fdsStatus','fdpStatus'].map(k=>[k,$(k).textContent])),camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target}};
 },
 settled(){return !v572Moving&&!v572Pending&&!dirty&&!directDrag}
};
`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 html=once(html,"v572Activity();const old=pointers.get(e.pointerId),before=touchPair();","v572Activity(!(window.__qaSkipUnchangedDirectDirty&&directDrag));const old=pointers.get(e.pointerId),before=touchPair();");
 const pre=" updateDeltoidStatus();updateBrachioradialisStatus();updatePronatorTeresStatus();updateSupinatorStatus();updateFlexorCarpiRadialisStatus();updateFlexorCarpiUlnarisStatus();updatePalmarisLongusStatus();updateFDSStatus();updateFDPStatus();";
 html=once(html,pre," if(!window.__qaSkipPreStatus){"+pre.trim()+"}");
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const source='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map();
async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const promise=(async()=>{for(let i=0;i<2;i++){const res=await fetch(source+name,{signal:AbortSignal.timeout(60000)});if(res.ok)return Buffer.from(await res.arrayBuffer())}throw Error('asset unavailable: '+name)})();cache.set(name,promise);promise.catch(()=>cache.delete(name));}return cache.get(name)}

const server=await staticServer(),browser=await webkit.launch({headless:true});const result={scope:'Ordinary full-source WebKit, iPhone profile, trusted mouse; CPU timing only, not physical touchscreen, not release evidence',releaseEligible:false,rows:[]};
const persist=()=>writeFileSync(out+'/profile.json',JSON.stringify(result,null,2)+'\n');
try{
 const context=await browser.newContext({...devices['iPhone 13'],ignoreHTTPSErrors:true});
 try{
  const page=await context.newPage(),errors=[],assetFailures=[],input=makeBaseline();
  page.on('pageerror',e=>errors.push(String(e)));
  await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{await route.fulfill({body:await getAsset(name),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){assetFailures.push(String(e));await route.abort()}});
  await page.route('**/joint-drag-v073.js*',route=>route.fulfill({body:input.helper,contentType:'application/javascript'}));
  await page.route(server.url+'*',route=>route.fulfill({body:hooked(input.index),contentType:'text/html'}));
  await page.goto(server.url,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>{const q=window.__qaPoleEdge?.ready();return q&&q.real&&q.hand&&q.thorax==='atlas'&&q.loaded===q.expected&&q.overlay&&!q.software},null,{timeout:420000});
  result.readiness=await page.evaluate(()=>window.__qaPoleEdge.ready());assert.equal(result.readiness.autoFit,false);assert.equal(result.readiness.autoProtect,false);console.log('Atlas '+JSON.stringify(result.readiness));persist();
  for(const mode of ['baseline','projector','dirty','statuses','baseline']){
   const point=await page.evaluate(()=>{window.__qaPoleEdge.configure(0,Math.PI);return window.__qaPoleEdge.point(40,-1,true)});
   assert(point,'no accessible 40px canvas path');
   await page.waitForFunction(()=>window.__qaStage.settled(),null,{timeout:90000});
   await page.evaluate(m=>window.__qaStage.begin(m),mode);
   const began=Date.now();await page.mouse.move(point.x,point.y);await page.mouse.down();assert((await page.evaluate(()=>window.__qaPoleEdge.read())).active,'trusted direct drag not captured');
   // A few sub-deadzone events, then the same complete stroke. Each mode sees the same inputs.
   for(let d=1;d<=6;d++)await page.mouse.move(point.x,point.y-d);
   await page.mouse.move(point.x,point.endY,{steps:10});await page.mouse.up();
   await page.waitForFunction(()=>window.__qaStage.settled(),null,{timeout:120000});
   const r=await page.evaluate(()=>window.__qaStage.end());
   const elapsedMs=Date.now()-began;
   const png=await page.locator('#viewer').screenshot({timeout:30000}),sha=createHash('sha256').update(png).digest('hex');
   assert.equal(r.reading.gl,0);assert.equal(r.reading.elev,r.reading.snapshotElev);assert.equal(r.reading.cameraAuto,false);assert.equal(r.reading.protect,false);assert.equal(r.reading.active,false);
   result.rows.push({...r,elapsedMs,canvasSha256:sha});persist();console.log('Stage '+JSON.stringify({mode,stat:r.stat,projectCalls:r.projectCalls,requestCalls:r.requestCalls,end:r.reading.elev,elapsedMs,canvasSha256:sha}));
  }
  assert.deepEqual(errors,[]);result.assetFailures=assetFailures;
  const baselines=result.rows.filter(x=>x.mode==='baseline'),base=baselines[0];assert.equal(baselines.length,2);
  function state(r){return {reading:r.reading,statusTexts:r.statusTexts,camera:r.camera}}
  // Exact angle and control state for every mode, no pose change accepted for a speed win.
  for(const r of result.rows)assert.deepEqual(state(r),state(base),'final state differs '+r.mode);
  function mappedTrace(r){return Object.fromEntries(r.trace.map(q=>[JSON.stringify([q.position,q.finalize]),[q.elev,q.plane]]))}
  const bt=mappedTrace(base);
  result.compare=result.rows.map(r=>{const rt=mappedTrace(r),keys=Object.keys(rt).filter(k=>k in bt);assert(keys.length>0);for(const k of keys)assert.deepEqual(rt[k],bt[k],'delivered-coordinate angle drift '+r.mode);return {mode:r.mode,commonCoordinates:keys.length,traceCount:r.trace.length,baselineTraceCount:base.trace.length,canvasExact:r.canvasSha256===base.canvasSha256,renderCount:r.stat.renderCPU?.count??0,updateCount:r.stat.update?.count??0,dragMedian:r.stat.dragSolve?.median??null,updateMedian:r.stat.update?.median??null,renderMedian:r.stat.renderCPU?.median??null,elapsedMs:r.elapsedMs}});
  persist();console.log('Comparison '+JSON.stringify(result.compare));assert(result.compare.every(x=>x.canvasExact),'final canvas PNG differ: no visual equivalence claim');
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
