/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-stock-gesture-profile-webkit-qa.mjs";
assert(!existsSync(out),"do not overwrite an existing file");
let code=readFileSync(source,"utf8");
const marker='  console.log("Actual atlas loaded");';
assert.equal(code.split(marker).length,2,"actual atlas instrumentation boundary changed");

code=code.replace('import { staticServer } from "./helpers/static-server.mjs";','import { packedGestureServer as staticServer } from "../research/packed-gesture-server-v077.mjs";');
const launchImport='import { chromium } from "playwright";';
assert.equal(code.split(launchImport).length,2);
code=code.replace(launchImport,'import { webkit as chromium } from "playwright";');
const launchFlags=/  args: \[\s*"--ignore-certificate-errors",\s*"--use-angle=swiftshader",\s*"--enable-unsafe-swiftshader",\s*\],/;
assert(launchFlags.test(code),"Chromium launcher changed");code=code.replace(launchFlags,"");
const desktop='browser.newPage({ viewport: { width: 1280, height: 900 } })';
assert.equal(code.split(desktop).length,2);
code=code.replace(desktop,'browser.newPage({ viewport:{width:390,height:844},deviceScaleFactor:3,isMobile:true,hasTouch:true })');
// The existing atlas route uses a single network attempt. On an independent
// runner one transient raw-asset failure can block the entire viewer load.
// Keep the pinned source URI, bound concurrency and retry, and report any
// failure rather than pretending the body was loaded.
const routeStart='await page.route("**/*.stl", async (route) => {', routeEnd='\\nif(shoulderPreview){'.replace("\\n","\n");
const i0=code.indexOf(routeStart),i1=code.indexOf(routeEnd,i0);assert(i0>=0&&i1>i0,"atlas route boundary changed");
const retryRoute=String.raw`
const qaAtlasInflight=new Map();let qaAtlasActive=0;const qaAtlasWait=[];
const qaAtlasAcquire=()=>new Promise(resolve=>{if(qaAtlasActive<8){qaAtlasActive++;resolve()}else qaAtlasWait.push(resolve)});
function qaAtlasRelease(){if(qaAtlasWait.length)qaAtlasWait.shift()();else qaAtlasActive--}
async function qaAtlasRead(file,p){
 if(existsSync(p))return;
 if(qaAtlasInflight.has(file))return qaAtlasInflight.get(file);
 const job=(async()=>{await qaAtlasAcquire();try{
  let error;
  for(let attempt=0;attempt<3;attempt++){
   try{
    const response=await fetch("https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/"+file,{signal:AbortSignal.timeout(30000)});
    if(!response.ok)throw Error("HTTP "+response.status);
    const data=Buffer.from(await response.arrayBuffer());if(data.length<84)throw Error("truncated STL");
    writeFileSync(p,data);return;
   }catch(e){error=e;if(attempt<2)await new Promise(r=>setTimeout(r,300+500*attempt))}
  }
  throw error;
 }finally{qaAtlasRelease()}})();
 qaAtlasInflight.set(file,job);try{await job}finally{qaAtlasInflight.delete(file)}
}
await page.route("**/*.stl",async route=>{
 const file=new URL(route.request().url()).pathname.split("/").at(-1),p=join(cache,file);
 try{await qaAtlasRead(file,p);await route.fulfill({body:readFileSync(p),contentType:"application/octet-stream",headers:{"access-control-allow-origin":"*"}})}
 catch(e){console.error("QA_ATLAS_FAILURE",file,String(e));await route.abort()}
});
`;
code=code.slice(0,i0)+retryRoute+code.slice(i1);
const readyEnd="{ timeout: 240000 },\\n  );".replace("\\n","\n");
assert.equal(code.split(readyEnd).length,2,"atlas wait boundary changed");
code=code.replace(readyEnd,()=>'{ timeout: 240000 },\n  ).catch(async error=>{console.error("QA_ATLAS_LOAD_DIAGNOSTIC",JSON.stringify(await page.evaluate(()=>({deep:window.__labDeepMuscles?.(),cervical:window.__labCervicalV073?.(),progress:document.getElementById("v63LoadDetail")?.textContent})).catch(()=>null)),JSON.stringify(errors));throw error;});');


const rawMarker="window.__qa={";
assert.equal(code.split(rawMarker).length,2);
code=code.replace(rawMarker,()=>rawMarker+String.raw`
 exactStockField(id){
  const spec=V60_ALL.find(s=>s.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,"right"),p=MuscleDeformation.deform(f),q=Float32Array.from(p);
  if(q.length!==f.binding.weights.length*3||!q.every(Number.isFinite))throw Error("actual stock field dimensions");
  const bytes=new Uint8Array(q.buffer);let text="";for(let i=0;i<bytes.length;i+=32768)text+=String.fromCharCode(...bytes.subarray(i,i+32768));
  return {id,vertices:q.length/3,b64:btoa(text)};
 },
`);
const instrumentMarker="const instrument = String.raw"+String.fromCharCode(96);
assert.equal(code.split(instrumentMarker).length,2);
const install="window.__qaInstallPackedGesture=async()=>{\n const {selectExactDisplayPose,isCurrentPoseSelection}=await import(\"./research/exact-display-pose-policy-v077.mjs\");\n const {groups,prefetchPacked}=await import(\"./research/packed-range-prefetch-v077.mjs\");\n const IDS=[\"v59TrapUpper\",\"v60DeltMid\",\"v60DeltPost\"],CACHE=\"lab-research-worker-packed-1300\",scene=\"right:p90:ax0:neck0\";\n const originalUpdate=update,originalDraw=v73DrawMuscle;\n let enabled=false,live=false,requested=0,displayed=0,generation=0,lastCommit=0,begin=0,trace=[],mode=null,manifest=null,fields=new Map(),geometries=new Map(),drawn=new Set(),worker=null,serial=0,pending=null,failure=null,decoded=0,cacheHits=0,rangeCount=0,rawBytes=0,baseline=false,started=false,active=null,allTasks=[],cancelledTasks=0,adaptiveTasks=0,lastReceipt=null,tasksByPair=new Map();\n const requests=new Map();let timing={pointer:[],draw:[],update:[]};\n const dynamic=()=>mode===\"adaptive-direct\"||mode===\"adaptive-range\"||mode===\"hybrid-direct\";\n function disposeGeometry(){for(const item of geometries.values())for(const x of [\"vbo\",\"nbo\",\"ibo\"])gl.deleteBuffer(item.g[x]);geometries.clear()}\n const key=(id,a)=>id+\":\"+a;\n function validAngles(){return Array.from({length:46},(_,a)=>a).filter(a=>IDS.every(id=>fields.has(key(id,a))))}\n function cpuField(spec,m){const f=v73MuscleState(spec,m,\"right\");return {f,data:Float32Array.from(MuscleDeformation.deform(f))}}\n v73DrawMuscle=(spec,m)=>{\n  if(!enabled||!IDS.includes(spec.id)||v56DrawMirror)return originalDraw(spec,m);\n  const a=Number(settings.elev),f=v73MuscleState(spec,m,\"right\"),data=baseline?Float32Array.from(MuscleDeformation.deform(f)):fields.get(key(spec.id,a));\n  if(!data||data.length!==f.binding.rest.length)throw Error(\"displayed body lacks complete decoded field \"+spec.id+\" \"+a);\n  const old=geometries.get(spec.id),tag=a+\":\"+(baseline?\"live\":\"decoded\");\n  if(!old||old.tag!==tag){if(old)for(const id of [\"vbo\",\"nbo\",\"ibo\"])gl.deleteBuffer(old.g[id]);const vertices=Array.from({length:data.length/3},(_,i)=>Array.from(data.subarray(i*3,i*3+3)));geometries.set(spec.id,{tag,g:gpu(mesh(vertices,Array.from(f.binding.faces)))})}\n  gl.useProgram(program);drawPart(geometries.get(spec.id).g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);drawn.add(spec.id);return true;\n };\n const actualScene=()=>v56Side===\"right\"&&Number($(\"plane\").value)===90&&Number($(\"axial\").value)===0&&Number($(\"elbow\").value)===0&&Number($(\"pronation\").value)===0&&v73NeckAngleValue()===0&&!$(\"sync\").checked;\n function capture(){const t=performance.now();drawn.clear();const r=window.__qa.renderActualApp();timing.draw.push({ms:performance.now()-t,displayed:Number(settings.elev),live});if(r.glError)throw Error(\"GL error \"+r.glError);if(enabled&&drawn.size!==3)throw Error(\"three actual body muscles did not draw \"+[...drawn]);lastReceipt={glError:r.glError,drawn:[...drawn].sort(),wholeBody:Number(window.__labUpperBody().poses.right.elev)};return lastReceipt}\n const out=document.createElement(\"output\");out.id=\"qaPackedGestureStatus\";out.setAttribute(\"role\",\"status\");document.body.append(out);\n const status=()=>{out.textContent=\"requested \"+requested+\" / displayed \"+displayed;out.dataset.generation=String(generation)};\n canvas.addEventListener(\"pointerdown\",()=>{if(enabled)live=true},true);\n for(const kind of [\"pointermove\",\"pointerup\"]){canvas.addEventListener(kind,e=>{if(!enabled||!started)return;let t=performance.now(),row={kind,trusted:e.isTrusted,eventAgeMs:Math.max(0,t-e.timeStamp),handlerMs:null,at:t-begin};timing.pointer.push(row);queueMicrotask(()=>{row.handlerMs=performance.now()-t});},true);}\n for(const kind of [\"pointerup\",\"pointercancel\",\"lostpointercapture\"])canvas.addEventListener(kind,()=>{if(enabled)live=false},true);\n update=function(){\n  if(!enabled)return originalUpdate();\n  const el=$(\"elev\"),n=Number(el.value);if(n!==requested){requested=n;generation++}\n  if(!actualScene())throw Error(\"mismatched exact field scene\");if(started&&dynamic())scheduleAdaptive();\n  const avail=validAngles().map(angle=>({angle,sceneKey:scene,completeExact:true,allRequiredChartsVerified:true})),req={angle:requested,generation,sceneKey:scene},disp={angle:displayed,sceneKey:scene};\n  const plan=selectExactDisplayPose({requested:req,displayed:disp,available:avail,moving:live,nowMs:performance.now(),lastCommitMs:lastCommit,minimumIntervalMs:100});\n  if(plan.action!==\"wait\"&&isCurrentPoseSelection(plan,{angle:Number(el.value),generation,sceneKey:scene},live)){\n   const final=el.value;\n   try{el.value=String(plan.displayedAngle);const ut=performance.now();originalUpdate();timing.update.push({ms:performance.now()-ut,angle:plan.displayedAngle,live});displayed=Number(settings.elev);lastCommit=performance.now();if(displayed!==plan.displayedAngle)throw Error(\"rig angle mismatch\");const r=capture();trace.push({action:plan.action,requested,displayed,generation,live,ms:performance.now()-begin,drawn:r.drawn})}\n   finally{el.value=final;$(\"elevV\").textContent=final+\"°\"}\n  }\n  status();\n };\n const H=async b=>Array.from(new Uint8Array(await crypto.subtle.digest(\"SHA-256\",b)),x=>x.toString(16).padStart(2,\"0\")).join(\"\");\n function newWorker(){\n  worker=new Worker(\"/research/exact-worker-packed-cache-deadline-v077.js\");\n  worker.onmessage=e=>{const v=e.data,q=requests.get(v.id);if(!q){failure=\"unexpected worker response\";return}requests.delete(v.id);q(v)};\n  worker.onerror=e=>{failure=String(e.message)};\n }\n async function one(e,useCache,task=null){\n  if(task?.ctl.signal.aborted)return;\n  const v=await new Promise((resolve,reject)=>{const id=++serial,t=setTimeout(()=>{requests.delete(id);task?.ids.delete(id);reject(Error(\"worker request deadline\"))},20000);task?.ids.add(id);requests.set(id,v=>{clearTimeout(t);task?.ids.delete(id);resolve(v)});worker.postMessage({id,c:e.c,url:e.url,stride:e.stride,cacheEnabled:useCache})});\n  if(task?.ctl.signal.aborted)return;\n  if(v.error||v.cancelled||!v.raw||v.raw.byteLength!==e.c.rawBytes||await H(v.raw)!==e.c.rawSHA)throw Error(v.error||\"invalid decoded exact stock\");\n  if(task?.ctl.signal.aborted)return;\n  const a=new Float32Array(v.raw);if(a.length!==e.stride*2)throw Error(\"unexpected stock layout\");\n  fields.set(key(e.id,e.angle),a.subarray(0,e.stride));fields.set(key(e.id,e.angle+1),a.subarray(e.stride));\n  decoded++;rawBytes+=v.raw.byteLength;cacheHits+=Number(v.fromCache);\n  if(enabled)update();\n }\n async function decode(es,useCache,task=null){\n  let next=0;async function lane(){for(;;){const i=next++;if(i>=es.length||task?.ctl.signal.aborted)return;await one(es[i],useCache,task)}}await Promise.all([lane(),lane(),lane()]);\n }\n function scheduleAdaptive(){\n  if(!Number.isInteger(requested)||requested<0||requested>45)return;\n  const pair=2*Math.floor(requested/2);\n  const stop=t=>{if(t&&!t.done&&!t.ctl.signal.aborted){t.ctl.abort();for(const id of t.ids)worker.postMessage({id,cancel:true});cancelledTasks++}};\n  if(mode===\"hybrid-direct\"){\n   const inFlight=[...tasksByPair.values()].filter(t=>!t.done&&!t.ctl.signal.aborted),target=tasksByPair.get(pair);\n   const lo=Math.min(displayed,requested),hi=Math.max(displayed,requested);\n   const keep=live?inFlight.filter(t=>t.pair!==pair&&t.pair>=lo&&t.pair+1<=hi).sort((a,b)=>Math.abs(a.pair-requested)-Math.abs(b.pair-requested))[0]:null;\n   for(const t of inFlight)if(t!==target&&t!==keep)stop(t);\n   if(target&&!target.ctl.signal.aborted&&!target.done){active=target;return}\n  }else{\n   if(active&&active.pair===pair&&!active.ctl.signal.aborted)return;\n   stop(active);\n  }\n  active=null;\n  if(IDS.every(id=>fields.has(key(id,requested))))return;\n  const task={pair,ctl:new AbortController(),ids:new Set(),done:false};active=task;tasksByPair.set(pair,task);adaptiveTasks++;\n  const group=manifest.entries.filter(e=>e.angle===pair);if(group.length!==3)throw Error(\"incomplete requested angle pair\");\n  const work=(async()=>{\n   if(mode===\"adaptive-range\"){\n    const r=await prefetchPacked({bundleURL:manifest.bundleURL,total:manifest.total,entries:group,limit:2*1024*1024,signal:task.ctl.signal,cacheName:CACHE});\n    if(r.stats.verified!==3||r.stats.stored!==3)throw Error(\"adaptive range verification/cache incomplete\");rangeCount+=r.stats.ranges;\n   }\n   if(!task.ctl.signal.aborted)await decode(group,mode===\"adaptive-range\",task);\n  })().catch(e=>{if(!task.ctl.signal.aborted)failure=String(e)}).finally(()=>{task.done=true});\n  pending=work;allTasks.push(work);\n }\n async function run(){\n  const initial=manifest.entries.filter(e=>e.angle===0),remaining=manifest.entries.filter(e=>e.angle!==0),limit=2*1024*1024;\n  const plan=groups(remaining,manifest.total,limit);\n  for(const g of plan){\n   if(mode===\"range\"){\n    const r=await prefetchPacked({bundleURL:manifest.bundleURL,total:manifest.total,entries:g.entries,limit,cacheName:CACHE});\n    if(r.stats.verified!==g.entries.length||r.stats.stored!==g.entries.length||r.stats.individual!==0)throw Error(\"range prewarm fallback in comparison\");rangeCount+=r.stats.ranges;\n   }\n   await decode(g.entries,mode===\"range\");\n  }\n }\n window.__qaPackedGesture={\n  async configure(nextMode,M,warmPairs){\n   enabled=false;live=false;started=false;active=null;allTasks=[];tasksByPair.clear();lastReceipt=null;cancelledTasks=adaptiveTasks=0;disposeGeometry();if(worker)worker.terminate();if(requests.size)throw Error(\"unsettled previous worker\");\n   await caches.delete(CACHE);manifest=M;mode=nextMode;fields.clear();trace=[];failure=null;decoded=cacheHits=rangeCount=rawBytes=0;serial=0;pending=null;baseline=false;\n   window.__qa.skipRender(true);\n   for(const id of [\"v56Back\",\"v56Both\",\"deltoid\",...V60_ALL.map(s=>s.id)]){const e=$(id);if(e){e.checked=true;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n   if(V60_ALL.filter(s=>v58Visible(s)).length!==17)throw Error(\"all seventeen original muscles must be visible\");\n   for(const id of [\"sync\",\"cameraAuto\",\"v572Fit\",\"v58Drag2D\"]){const el=$(id);if(el){el.checked=false;el.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n   const manual=$(\"directJointChoice\");manual.value=\"elev\";manual.dispatchEvent(new Event(\"change\",{bubbles:true}));\n   if(!window.__labDirect().grabMode)$(\"grabModeToggle\").click();\n   window.__qa.both({elev:0,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);window.__qa.camera(0);\n   newWorker();if(!Array.isArray(warmPairs)||!warmPairs.includes(0)||new Set(warmPairs).size!==warmPairs.length)throw Error('invalid warm plan');const es=M.entries.filter(e=>warmPairs.includes(e.angle));if(es.length!==warmPairs.length*3||es.reduce((n,e)=>n+e.bytes,0)>4*1024*1024)throw Error('warm budget or completeness');await decode(es,false);\n   requested=displayed=0;generation=0;lastCommit=performance.now()-1000;begin=performance.now();enabled=true;status();capture();return this.snapshot();\n  },\n  start(){timing={pointer:[],draw:[],update:[]};begin=performance.now();started=true;if(dynamic())scheduleAdaptive();else pending=run().catch(e=>{failure=String(e)});return this.snapshot()},\n  profile(){return JSON.parse(JSON.stringify(timing))},\n  snapshot(){return{requested:Number($(\"elev\").value),displayed:Number(settings.elev),live,generation,ready:validAngles(),decoded,cacheHits,rangeCount,rawBytes,cancelledTasks,adaptiveTasks,failure,trace:trace.slice(),loaded:window.__labDeepMuscles().loaded.length,elapsed:performance.now()-begin}},\n  capture(){return {...this.snapshot(),...(lastReceipt?.wholeBody===Number(settings.elev)?lastReceipt:capture())}},\n  async finish(){if(dynamic()){scheduleAdaptive();await Promise.all(allTasks)}else await pending;if(failure)throw Error(failure);update();return {...this.snapshot(),...capture()}},\n  pick(direction,distance){const rect=canvas.getBoundingClientRect(),h=v621Handles().find(x=>x.id===\"elev\"&&x.side===\"right\");if(!h)throw Error(\"no right upper-arm handle\");for(const t of [.5,.65,.35,.8,.2]){const p={x:rect.left+h.a[0]*(1-t)+h.b[0]*t,y:rect.top+h.a[1]*(1-t)+h.b[1]*t},end=p.y+direction*distance,hit=v621Pick(p.x,p.y,false);if(hit?.side===\"right\"&&hit.field===\"elev\"&&p.y>rect.top+8&&p.y<rect.bottom-8&&end>rect.top+8&&end<rect.bottom-8&&document.elementFromPoint(p.x,p.y)===canvas)return p}throw Error(\"no safe real arm gesture\")},\n  exactFinal(){const a=Number(settings.elev);return IDS.map(id=>{const spec=V60_ALL.find(x=>x.id===id),m=v58Meshes.get(id),{data}=cpuField(spec,m),q=fields.get(key(id,a)),x=new Uint32Array(data.buffer,data.byteOffset,data.length),y=new Uint32Array(q.buffer,q.byteOffset,q.length);if(x.length!==y.length)throw Error(\"source layout mismatch\");let different=0;for(let i=0;i<x.length;i++)different+=Number(x[i]!==y[i]);return {id,angle:a,vertices:x.length/3,different}})},\n  baseline(){baseline=true;const r=capture();baseline=false;return r},\n  reset(){enabled=false;live=false;started=false;if(worker)worker.terminate();disposeGeometry();fields.clear();status()}\n };\n};";
code=code.replace(instrumentMarker,()=>instrumentMarker+"\n"+install+"\n");
const block=String.raw`
 await page.evaluate(()=>{window.__qa.skipRender(true);for(const id of ["sync","cameraAuto","v572Fit","v58Drag2D"]){const e=document.getElementById(id);if(e){e.checked=false;e.dispatchEvent(new Event("change",{bubbles:true}))}}});
 const ids=["v59TrapUpper","v60DeltMid","v60DeltPost"],shards=[],seen=[];
 for(const angle of Array.from({length:23},(_,i)=>i*2)){
  const poses=[];
  for(const a of [angle,angle+1]){
   const r=await page.evaluate(({a,ids})=>{window.__qa.both({elev:a,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);return {angle:Number(window.__labUpperBody().poses.right.elev),fields:ids.map(id=>window.__qa.exactStockField(id)),loaded:window.__labDeepMuscles().loaded.length}},{a,ids});
   assert.equal(r.angle,a);assert.equal(r.loaded,17);poses.push(r.fields);seen.push(a);
  }
  addFieldPair(shards,poses[0],poses[1],angle);
 }
 const manifest=server.install(shards);assert.equal(manifest.entries.length,69);console.log("V077_GESTURE_CHART "+JSON.stringify({shards:69,bytes:manifest.total}));
 await page.evaluate(()=>window.__qaInstallPackedGesture());
 const canvas=page.locator("canvas").first(),sha=b=>createHash("sha256").update(b).digest("hex");
 function stats(from){const r=server.requests.slice(from);return{individual:r.filter(x=>x.kind==="individual").length,ranges:r.filter(x=>x.kind==="range").length,bytes:r.reduce((n,x)=>n+x.bytes,0)}}
 async function gesture(policy,distance,warmPairs,observe){
  const warmAt=server.requests.length,warmStart=performance.now();
  const initial=await page.evaluate(({manifest,warmPairs})=>window.__qaPackedGesture.configure("adaptive-direct",manifest,warmPairs),{manifest,warmPairs});
  const warmMs=performance.now()-warmStart,warmNetwork=stats(warmAt);
  assert.equal(initial.displayed,0);assert.equal(initial.decoded,warmPairs.length*3);assert.equal(initial.loaded,17);assert.equal(initial.ready.length,warmPairs.length*2);
  assert.equal(warmNetwork.individual,warmPairs.length*3);assert(warmNetwork.bytes<=4*1024*1024);
  const initialSHA=sha(await canvas.screenshot());
  const at=server.requests.length,dir=-1,p=await page.evaluate(({dir,distance})=>window.__qaPackedGesture.pick(dir,distance),{dir,distance});
  await page.mouse.move(p.x,p.y);await page.mouse.down();assert.equal(await page.evaluate(()=>window.__labDirect().active),"elev");
  await page.evaluate(()=>window.__qaPackedGesture.start());
  const steps=[],eventWallStart=performance.now();
  for(let i=1;i<=4;i++){
   let t=performance.now();await page.mouse.move(p.x,p.y+dir*distance*i/4);let moveMs=performance.now()-t;await page.waitForTimeout(140);
   t=performance.now();const r=await page.evaluate(observe=>observe?window.__qaPackedGesture.capture():window.__qaPackedGesture.snapshot(),observe);const observationMs=performance.now()-t;
   if(observe){assert.equal(r.glError,0);assert.equal(r.wholeBody,r.displayed);assert.equal(r.drawn.length,3)}
   assert.equal(r.loaded,17);assert(r.displayed<=r.requested&&r.requested>=0&&r.requested<=45);
   steps.push({requested:r.requested,displayed:r.displayed,elapsed:r.elapsed,ready:r.ready.length,moveMs,observationMs});
  }
  await page.mouse.up();const eventWallMs=performance.now()-eventWallStart;
  const release=await page.evaluate(()=>window.__qaPackedGesture.capture());assert(!release.live);assert(release.requested>=20&&release.requested<=45);assert.equal(release.wholeBody,release.displayed);
  const final=await page.evaluate(()=>window.__qaPackedGesture.finish());assert.equal(final.displayed,release.requested);assert.equal(final.wholeBody,final.displayed);assert(final.decoded>=warmPairs.length*3&&final.decoded<=69);assert.equal(final.drawn.length,3);assert(final.trace.every(x=>x.action!=="intermediate"||x.live));
  const exact=await page.evaluate(()=>window.__qaPackedGesture.exactFinal());assert(exact.every(x=>x.different===0));
  const profile=await page.evaluate(()=>window.__qaPackedGesture.profile());assert(profile.pointer.length>=4&&profile.pointer.every(x=>x.trusted));assert(profile.draw.length>0&&profile.update.length>0);const finalSHA=sha(await canvas.screenshot());assert.notEqual(initialSHA,finalSHA,"different body poses must produce different pixels");
  await page.evaluate(()=>window.__qaPackedGesture.baseline());
  const baselineSHA=sha(await canvas.screenshot());assert.equal(baselineSHA,finalSHA,"decoded actual body differs from live CPU field drawing");
  const firstTarget=final.trace.find(x=>x.displayed===release.requested&&x.action==="final");
  const result={policy,observe,eventWallMs,profile,distance,warmPairs,warmMs,warmNetwork,warmRawBytes:initial.rawBytes,steps,meanLag:steps.reduce((n,x)=>n+Math.abs(x.requested-x.displayed),0)/steps.length,release:{requested:release.requested,displayed:release.displayed,elapsed:release.elapsed,ready:release.ready.length},final:{requested:final.requested,displayed:final.displayed,elapsed:final.elapsed,decoded:final.decoded,cancelledTasks:final.cancelledTasks,adaptiveTasks:final.adaptiveTasks,trace:final.trace},targetMs:firstTarget?.ms??release.elapsed,finalSHA,baselineSHA,initialSHA,exact,gestureNetwork:stats(at)};
  console.log("V077_PREWARM_MODE "+JSON.stringify({policy,distance,warmPairs,warmMs,warmNetwork,steps:result.steps,release:result.release,targetMs:result.targetMs,gestureNetwork:result.gestureNetwork,exact:result.exact}));await page.evaluate(()=>window.__qaPackedGesture.reset());return result;
 }
 // Fixed plans independent of future gesture. A source pair carries adjacent
 // exact integer poses, and both non-cold policies use six pairs, <=4MiB.
 const plans={cold:[0],near:[0,2,4,6,8,10],spread:Array.from({length:6},(_,i)=>2*Math.round(22*i/5))};
 assert.deepEqual(plans.spread,[0,8,18,26,36,44]);const results=[];
 for(const distance of [96]){
  const trials=[];for(const observe of [true,false])trials.push(await gesture("spread",distance,plans.spread,observe));
  assert(trials.every(t=>t.final.requested===trials[0].final.requested&&t.finalSHA===trials[0].finalSHA));
  assert.equal(trials[1].warmNetwork.individual,trials[0].warmNetwork.individual);
  results.push({distance,trials,finalScreensExact:true});
 }
  assert.deepEqual(errors,[]);
 console.log("V077_STOCK_GESTURE_PROFILE "+JSON.stringify({scope:"Actual stock 17-muscle WebKit exact 3 decoded original fields, same spread warm plan and real pointer for 96px. Separate input dispatch wall, event handler, bone/pose update and renderer time with observation capture vs snapshot. No precision chart or device speed acceptance.",sourceAngles:seen,shards:69,packedBytes:manifest.total,delay:manifest.delay,plans,results,physicalDevice:false,releaseReady:false}));
 await browser.close();if(server)await server.close();process.exit(0);
`;
code='import {addFieldPair} from "../research/benchmark-actual-packed-range-v077.mjs";\n'+code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-stock-gesture-profile-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual stock prewarm gesture test failed");
 assert((r.stdout||"").includes("V077_STOCK_GESTURE_PROFILE"),"missing actual prewarm gesture receipt");
}finally{unlinkSync(out);}
