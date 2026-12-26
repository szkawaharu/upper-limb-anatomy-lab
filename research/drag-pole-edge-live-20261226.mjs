// Research-only actual atlas proof with one successful baseline load; switch
// candidate only after source models are ready. No production source changes.
import { webkit, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';
import { makeBaseline, makePilot } from './drag-pole-edge-20261226.mjs';
const out='test-results/pole-edge-live-20261226';mkdirSync(out,{recursive:true});
const instrument=String.raw`
window.__qaPoleEdge={
 ready(){return {real:realReady,hand:handReady,thorax:v57State.mode,loaded:v58Meshes.size,expected:V60_ALL.length,software:SOFTWARE,overlay:$('v63Loading').hidden,headVisible:$('v73HeadVisible').checked,autoFit:$('cameraAuto').checked,autoProtect:$('v572Fit').checked}},
 configure(elev,yaw,plane=0,draw=true){v56ChooseSide('right');disableCameraAuto();state.yaw=yaw;state.pitch=.12;state.zoom=6;
  for(const [k,v] of Object.entries({elev,plane,elbow:41,axial:12,pronation:27}))$(k).value=String(v);
  if(!$('v58Drag2D').checked)$('v58Drag2D').click();if(twistMode)setTwistMode(false);$('directJointChoice').value='elev';
  if(!grabMode)$('grabModeToggle').click();if($('v73HeadVisible').checked)$('v73HeadVisible').click();
  v572FlushPose();update();if(draw)render();
 },
 point(avail,sign,pointerSafe=false){const r=canvas.getBoundingClientRect(),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom);
  const y=sign<0?top+avail+1:bottom-avail-1,endY=y+sign*avail;
  if(y<=top||y>=bottom||endY<=top||endY>=bottom)return null;
  for(const f of [.5,.35,.65,.2,.8,.1,.9]){const x=left+(right-left)*f;
   if(!pointerSafe||((document.elementFromPoint(x,y)===canvas)&&(document.elementFromPoint(x,endY)===canvas)&&!v73RouteHead(x,y).head))return {x,y,endY,top,bottom}}
  return null;
 },
 read(){return {elev:Number($('elev').value),plane:Number($('plane').value),elbow:Number($('elbow').value),axial:Number($('axial').value),pronation:Number($('pronation').value),cameraAuto:$('cameraAuto').checked,protect:$('v572Fit').checked,grab:grabMode,active:!!directDrag,gl:gl.getError(),snapshotElev:settings.elev}},
 trace(elev,yaw,available){this.configure(elev,yaw,0,false);const sign=elev===0?-1:1,p=this.point(available,sign);if(!p)throw Error('canvas travel unavailable');
  const start=this.read(),d={field:'elev',side:'right',origin:[p.x,p.y],last:[p.x,p.y],anchorPose:v622Pose(),directionLock:null,accum:0,planeAccum:0};
  let maxOnePixel=0,previous=elev,values=[],elapsed=performance.now();
  for(let i=1;i<=available;i++){d.last=[p.x,p.y+sign*i];v622Drag(d,0,sign);const e=Number($('elev').value);maxOnePixel=Math.max(maxOnePixel,Math.abs(e-previous));previous=e;values.push(e);}
  const end=this.read();elapsed=performance.now()-elapsed;
  d.last=d.origin.slice();v622Drag(d,0,0,true);const returned=this.read();
  return {elev,yaw,available,start,end,returned,maxOnePixel,values,elapsed,scope:'direct source solver with real rig, no pointer timing claim'};
 }
};

const qaEngineBase=v71DragEngine,qaViewportBase=v73ViewportStroke,qaShoulderBase=shoulderPoseFor;
const M=globalThis.AnatomyMath,F=globalThis.JointFrames,K=globalThis.ShoulderKinematics;
function fast(rig,{elev=0,plane=0,axial=0,sync=true}={}){
 if(![elev,plane,axial].every(Number.isFinite))throw Error('Non-finite joint input');const {add,sub,norm,qrot,qmul,qaxis}=M,rad=x=>x*Math.PI/180;
 const a=sync?K.prior(elev,plane):[0,0,0,0,0,0],p=rig.forward(a),L=rig.landmarks,shaft=norm(sub(L.EL,L.GH)),axis=qrot(rig.thoraxFrame,[-Math.cos(rad(plane)),0,Math.sin(rad(plane))]),qH=qmul(qaxis(axis,rad(elev)),qmul(rig.neutralH,qaxis(shaft,rad(axial)))),qGH=qmul(F.conjugate(p.qS),qH);
 const clavicle={q:p.qC,p:L.SC,rest:L.SC},scapula=F.attach(clavicle,L.AC,qmul(F.conjugate(p.qC),p.qS)),humerus=F.attach(scapula,L.GH,qGH);
 if(![...p.AC,...p.GH,...qH,...p.qS].every(Number.isFinite))throw Error('Non-finite shoulder pose');
 return {qH:humerus.q,GH:p.GH};
}
window.__qaLiveSwitch={
 install(helper,viewport){
  if(!qaEngineBase||!qaViewportBase)throw Error('base engine absent');
  const globalBefore=globalThis.JointDragEngineV071;
  new Function(helper)();const pilot=globalThis.JointDragEngineV071;
  globalThis.JointDragEngineV071=globalBefore;
  if(!pilot||pilot===qaEngineBase)throw Error('pilot engine missing');
  v71DragEngine=pilot;v73ViewportStroke=new Function('canvas',viewport+';return v73ViewportStroke')(canvas);
  return {pilot:true,version:v71DragEngine.version};
 },
 restore(){v71DragEngine=qaEngineBase;v73ViewportStroke=qaViewportBase;shoulderPoseFor=qaShoulderBase},
 liveTransformAudit(){
  if(!realReady||!K)throw Error('actual rig missing');const rig=v76ShoulderModel();let count=0,baseMs=0,fastMs=0;
  for(const elev of Array.from({length:37},(_,i)=>5*i))for(const plane of [0,15,30,45,60,75,90])for(const axial of [-90,0,90])for(const sync of [false,true]){
   const q={elev,plane,axial,sync,fit:false,backend:$('rigBackend')?.value||'auto'};let t=performance.now();const a=rig.pose(q);baseMs+=performance.now()-t;t=performance.now();const b=fast(rig,q);fastMs+=performance.now()-t;
   const x=[...a.qH,...a.GH],y=[...b.qH,...b.GH];if(!x.every((v,i)=>Object.is(v,y[i])))throw Error('actual drag transform mismatch '+JSON.stringify(q));count++;
  }
  return {count,scalars:count*7,baseMs,fastMs,samples:rig.samples.length,fieldReason:rig.fieldReason,scope:'unfitted candidate transform only'};
 },
 useFast(){
  shoulderPoseFor=function(elev,plane,axial,sync,skipGuide=false){
   if(skipGuide&&realReady&&K)return fast(v76ShoulderModel(),{elev,plane,axial,sync});
   return qaShoulderBase(elev,plane,axial,sync,skipGuide);
  }
 }
};
`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 html=once(html,',v71DragEngine=globalThis.JointDragEngineV071||null;',';let v71DragEngine=globalThis.JointDragEngineV071||null;');
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const prior=JSON.parse(readFileSync('baseline-previous/webkit.json','utf8')).modes.baseline;assert.equal(prior.traces.length,18);assert.equal(prior.pointer.length,3);assert.equal(prior.readiness.loaded,17);
const result={scope:'ordinary full source atlas, actual WebKit iPhone profile, trusted mouse not physical touch; no newer native muscle gate',priorArtifact:17898805367,releaseEligible:false,readiness:null,baseline:prior,pilot:{traces:[],pointer:[]},assetLog};
const persist=()=>writeFileSync(out+'/result.json',JSON.stringify(result,null,2)+'\n');persist();
const server=await staticServer(),browser=await webkit.launch({headless:true});
try{
 const context=await browser.newContext({...devices['iPhone 13'],ignoreHTTPSErrors:true});try{
  const page=await context.newPage(),errors=[],assetFailures=[],base=makeBaseline(),pilot=makePilot();
  page.on('pageerror',e=>{errors.push(String(e));console.log('pageerror '+String(e))});
  await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{await route.fulfill({body:await getAsset(name),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){assetFailures.push(String(e));console.log('asset error '+String(e));await route.abort()}});
  await page.route('**/joint-drag-v073.js*',route=>route.fulfill({body:base.helper,contentType:'application/javascript'}));
  await page.route(server.url+'*',route=>route.fulfill({body:hooked(base.index),contentType:'text/html'}));
  await page.goto(server.url,{waitUntil:'domcontentloaded',timeout:120000});
  for(let attempt=0;attempt<10;attempt++){
   try{await page.waitForFunction(()=>{const q=window.__qaPoleEdge?.ready();return q&&q.real&&q.hand&&q.thorax==='atlas'&&q.loaded===q.expected&&q.overlay&&!q.software},null,{timeout:30000});break}catch(e){
    const q=await page.evaluate(()=>({ready:window.__qaPoleEdge?.ready()??null,status:document.getElementById('v63LoadDetail')?.textContent,title:document.getElementById('v63LoadTitle')?.textContent}));result.loading=q;result.pageErrors=errors;result.assetFailures=assetFailures;persist();console.log('Loading '+JSON.stringify({q,assetCount:Object.keys(assetLog).length,errors,assetFailures}));if(attempt===9||errors.length)throw e;
   }
  }
  result.readiness=await page.evaluate(()=>window.__qaPoleEdge.ready());assert.equal(result.readiness.autoFit,false);assert.equal(result.readiness.autoProtect,false);persist();console.log('Actual atlas ready '+JSON.stringify(result.readiness));
  async function pointer(available,tag){const p=await page.evaluate(a=>{window.__qaPoleEdge.configure(0,Math.PI);return window.__qaPoleEdge.point(a,-1,true)},available);assert(p,'no accessible edge path');
   const opened=Date.now();await page.mouse.move(p.x,p.y);await page.mouse.down();assert((await page.evaluate(()=>window.__qaPoleEdge.read())).active,'direct pointer not captured');
   await page.mouse.move(p.x,p.endY,{steps:10});await page.mouse.up();await page.waitForFunction(()=>{const q=window.__qaPoleEdge.read();return !q.active&&q.elev===q.snapshotElev},null,{timeout:90000});const end=await page.evaluate(()=>window.__qaPoleEdge.read());assert.equal(end.gl,0);assert.equal(end.cameraAuto,false);assert.equal(end.protect,false);const png=await page.locator('#viewer').screenshot({timeout:30000});writeFileSync(out+'/'+tag+'-'+available+'.png',png);return {available,end,elapsedMs:Date.now()-opened,canvasSha256:createHash('sha256').update(png).digest('hex')}}
  result.sameLoadBaseline=await pointer(40,'baseline');assert.equal(result.sameLoadBaseline.end.elev,prior.pointer.find(x=>x.available===40).end.elev);persist();console.log('Same-load baseline '+JSON.stringify(result.sameLoadBaseline));
  result.installed=await page.evaluate(([h,v])=>window.__qaLiveSwitch.install(h,v),[pilot.helper,pilot.viewport]);persist();
  for(const elev of [0,180])for(const yaw of [0,Math.PI/2,Math.PI])for(const available of [40,60,80]){
   const t=await page.evaluate(([e,y,a])=>window.__qaPoleEdge.trace(e,y,a),[elev,yaw,available]);assert.equal(t.returned.elev,elev);assert.equal(t.returned.plane,t.start.plane);for(const k of ['elbow','axial','pronation'])assert.equal(t.end[k],t.start[k]);assert.equal(t.end.gl,0);result.pilot.traces.push(t);persist();console.log('Pilot solver '+JSON.stringify({elev,yaw,available,end:t.end.elev,max:t.maxOnePixel}));
  }
  for(const available of [40,60,80]){const p=await pointer(available,'pilot');result.pilot.pointer.push(p);persist();console.log('Pilot pointer '+JSON.stringify(p))}
  const P=result.pilot.traces,B=prior.traces;assert.equal(P.length,B.length);for(let i=0;i<P.length;i++)assert.deepEqual([P[i].elev,P[i].yaw,P[i].available],[B[i].elev,B[i].yaw,B[i].available]);
  result.compare={oldFull:B.filter(t=>t.end.elev===(t.elev===0?180:0)).length,pilotFull:P.filter(t=>t.end.elev===(t.elev===0?180:0)).length,oldMax:Math.max(...B.map(t=>t.maxOnePixel)),pilotMax:Math.max(...P.map(t=>t.maxOnePixel)),oldMouse:prior.pointer.map(x=>x.end.elev),pilotMouse:result.pilot.pointer.map(x=>x.end.elev)};persist();console.log('Pilot comparison '+JSON.stringify(result.compare));
  result.actualSolverPassed=result.compare.pilotFull===18&&result.compare.pilotMax<result.compare.oldMax&&result.compare.pilotMouse.every(x=>x===180);persist();
  // Independent transform fast-path trial: restore original input mapping first.
  await page.evaluate(()=>window.__qaLiveSwitch.restore());
  result.fastTransform=await page.evaluate(()=>window.__qaLiveSwitch.liveTransformAudit());persist();console.log('Live exact drag transform '+JSON.stringify(result.fastTransform));
  await page.evaluate(()=>window.__qaLiveSwitch.useFast());result.fastPointer=await pointer(40,'fast-original-gain');await page.evaluate(()=>window.__qaLiveSwitch.restore());
  result.fastPointerExact=result.fastPointer.end.elev===result.sameLoadBaseline.end.elev&&result.fastPointer.end.plane===result.sameLoadBaseline.end.plane&&result.fastPointer.canvasSha256===result.sameLoadBaseline.canvasSha256;
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();console.log('Independent fast pointer '+JSON.stringify({pointer:result.fastPointer,exact:result.fastPointerExact}));
  assert.deepEqual(errors,[]);assert(result.actualSolverPassed,'pilot still unqualified');assert(result.fastPointerExact,'fast original mapping visual not exact');
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
