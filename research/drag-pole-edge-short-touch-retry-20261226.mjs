// Research-only actual atlas proof with one successful baseline load; switch
// candidate only after source models are ready. No production source changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';
import { makeBaseline } from './drag-pole-edge-20261226.mjs';
import { makeShort } from './drag-pole-edge-short-only-20261226.mjs';
const browserName=process.env.QA_ENGINE||'webkit';assert(['webkit','chromium'].includes(browserName));const out='test-results/pole-edge-short-touch-retry-20261226/'+browserName;mkdirSync(out,{recursive:true});
const instrument=String.raw`
window.__qaShortCanvas=()=>{render();const q=gl.getError();if(q!==0)throw Error('canvas readback GL '+q);return canvas.toDataURL('image/png')};window.__qaInputRecords=[];for(const type of ['pointerdown','pointermove','pointerup','pointercancel'])canvas.addEventListener(type,e=>window.__qaInputRecords.push({type,pointerType:e.pointerType,trusted:e.isTrusted,x:e.clientX,y:e.clientY}),true);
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
const result={scope:'ordinary full source atlas, iPhone profile WebKit mouse or Chromium CDP touch; not physical device and no newer native muscle gate',priorArtifact:17898805367,releaseEligible:false,readiness:null,baseline:prior,pilot:{traces:[],pointer:[]},assetLog};
const persist=()=>writeFileSync(out+'/result.json',JSON.stringify(result,null,2)+'\n');persist();
const server=await staticServer(),browser=await (browserName==='webkit'?webkit:chromium).launch(browserName==='webkit'?{headless:true}:{headless:true,args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
try{
 const context=await browser.newContext({...devices['iPhone 13'],ignoreHTTPSErrors:true});try{
  const page=await context.newPage(),errors=[],assetFailures=[],base=makeBaseline(),pilot=makeShort();const cdp=browserName==='chromium'?await context.newCDPSession(page):null;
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

  const mode=cdp?'trusted CDP touch':'trusted WebKit mouse';
  async function pointFor(available){const p=await page.evaluate(a=>{window.__qaPoleEdge.configure(0,Math.PI);window.__qaInputRecords.length=0;return window.__qaPoleEdge.point(a,-1,true)},available);assert(p,'no accessible edge path');return p}
  async function touch(type,x,y){await cdp.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'||type==='touchCancel'?[]:[{x,y,id:0}]})}
  async function pointer(available,tag,steps=10,cancel=false){
   const p=await pointFor(available);const opened=Date.now();
   if(cdp)await touch('touchStart',p.x,p.y);else{await page.mouse.move(p.x,p.y);await page.mouse.down()}
   assert((await page.evaluate(()=>window.__qaPoleEdge.read())).active,'direct pointer not captured');
   const finish=cancel?p.y-20:p.endY;
   if(cdp){for(let i=1;i<=steps;i++)await touch('touchMove',p.x,p.y+(finish-p.y)*i/steps)}
   else await page.mouse.move(p.x,finish,{steps});
   const beforeEnd=await page.evaluate(()=>window.__qaPoleEdge.read());
   if(cdp)await touch(cancel?'touchCancel':'touchEnd',p.x,finish);else await page.mouse.up();
   await page.waitForFunction(()=>{const q=window.__qaPoleEdge.read();return !q.active&&q.elev===q.snapshotElev},null,{timeout:90000});
   const end=await page.evaluate(()=>window.__qaPoleEdge.read()),events=await page.evaluate(()=>window.__qaInputRecords.slice());assert.equal(end.gl,0);assert.equal(end.cameraAuto,false);assert.equal(end.protect,false);
   assert(events.some(x=>x.type==='pointerdown'&&x.trusted&&x.pointerType===(cdp?'touch':'mouse')),'trusted pointer type not confirmed');
   if(cancel){assert(cdp);assert.equal(end.elev,beforeEnd.elev,'cancellation moved pose');assert(events.some(x=>x.type==='pointercancel'&&x.trusted),'trusted cancel not observed')}
   const png=Buffer.from((await page.evaluate(()=>window.__qaShortCanvas())).split(',')[1],'base64');assert(png.length>10000,'unexpected blank canvas readback');if([40,160].includes(available)&&steps===10&&!cancel)writeFileSync(out+'/'+tag+'-'+available+'.png',png);
   return {available,steps,cancel,beforeEnd,end,events,elapsedMs:Date.now()-opened,canvasSha256:createHash('sha256').update(png).digest('hex')}
  }
  result.browser=browserName;result.input=mode;result.sameLoadBaseline={pointer:[],wideTraces:[]};
  for(const available of [40,160,240]){const q=await pointer(available,'baseline');result.sameLoadBaseline.pointer.push(q);persist();console.log('Baseline pointer '+JSON.stringify({available,end:q.end.elev,hash:q.canvasSha256,events:q.events.length}))}
  assert(result.sameLoadBaseline.pointer[0].end.elev<180,'baseline short failure not reproduced');
  for(const elev of [0,180])for(const yaw of [0,Math.PI/2,Math.PI])for(const available of [160,240]){
   const q=await page.evaluate(([e,y,a])=>window.__qaPoleEdge.trace(e,y,a),[elev,yaw,available]);result.sameLoadBaseline.wideTraces.push(q);persist()
  }
  result.installed=await page.evaluate(([h,v])=>window.__qaLiveSwitch.install(h,v),[pilot.helper,pilot.viewport]);persist();
  for(const elev of [0,180])for(const yaw of [0,Math.PI/2,Math.PI])for(const available of [40,60,80,160,240]){
   const t=await page.evaluate(([e,y,a])=>window.__qaPoleEdge.trace(e,y,a),[elev,yaw,available]);assert.equal(t.returned.elev,elev);assert.equal(t.returned.plane,t.start.plane);for(const k of ['elbow','axial','pronation'])assert.equal(t.end[k],t.start[k]);assert.equal(t.end.gl,0);assert.equal(t.end.elev,elev===0?180:0);
   if(available>=160){const b=result.sameLoadBaseline.wideTraces.find(x=>x.elev===elev&&x.yaw===yaw&&x.available===available);assert.deepEqual(t.values,b.values,'normal long stroke changed');assert.equal(t.end.plane,b.end.plane)}
   result.pilot.traces.push(t);persist();console.log('Short pilot solver '+JSON.stringify({elev,yaw,available,end:t.end.elev,max:t.maxOnePixel}))
  }
  for(const available of [40,60,80,160,240]){
   const q=await pointer(available,'short');result.pilot.pointer.push(q);persist();assert.equal(q.end.elev,180);if(available>=160){const b=result.sameLoadBaseline.pointer.find(x=>x.available===available);assert.equal(q.end.plane,b.end.plane);assert.equal(q.canvasSha256,b.canvasSha256,'identical long-stroke final canvas changed')}
   console.log('Short pilot pointer '+JSON.stringify({available,end:q.end.elev,hash:q.canvasSha256,events:q.events.length}))
  }
  result.sparse=await pointer(40,'sparse',1);assert.equal(result.sparse.end.elev,180);
  if(cdp){result.cancel=await pointer(40,'cancel',4,true);console.log('Cancel unchanged '+JSON.stringify({before:result.cancel.beforeEnd.elev,after:result.cancel.end.elev}))}
  result.actualSolverPassed=result.pilot.traces.length===30&&result.pilot.pointer.length===5&&result.pilot.traces.every(t=>t.end.elev===(t.elev===0?180:0))&&result.pilot.pointer.every(x=>x.end.elev===180);
  result.compare={shortConditions:18,wideConditions:12,wideExact:true,shortMax:Math.max(...result.pilot.traces.filter(x=>x.available<=80).map(x=>x.maxOnePixel)),oldMouse:result.sameLoadBaseline.pointer.map(x=>x.end.elev),pilot:result.pilot.pointer.map(x=>x.end.elev),sparse:result.sparse.end.elev,cancelUnchanged:cdp?result.cancel.end.elev===result.cancel.beforeEnd.elev:null};
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();console.log('Short pilot comparison '+JSON.stringify(result.compare));
  assert.deepEqual(errors,[]);assert(result.actualSolverPassed,'short pilot unqualified');
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
