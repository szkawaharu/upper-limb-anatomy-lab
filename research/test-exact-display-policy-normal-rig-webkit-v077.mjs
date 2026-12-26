/**
 * Research-only actual normal-viewer integration test for the exact cached
 * pose selection policy. Availability is deliberately simulated; the base
 * body's analytic poses are rendered through the existing actual-atlas QA
 * harness. This does NOT validate the private v0.77 precision charts, trusted
 * pointer gesture speed, physical devices, or the production gate.
 */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-display-policy-webkit-rig-qa.mjs";
assert(!existsSync(out),"do not overwrite an existing file");
let code=readFileSync(source,"utf8");
const marker='  console.log("Actual atlas loaded");';
assert.equal(code.split(marker).length,2,"actual atlas instrumentation boundary changed");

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


const block=String.raw`
  // The normal app renderer is used, with automatic redraw suppressed only
  // in this research harness. The independent requested-angle output is
  // never bound to the body's elevation slider.
  await page.evaluate(()=>{
    window.__qa.skipRender(true);
    for(const id of ["sync","cameraAuto","v572Fit"]){
      const el=document.getElementById(id);if(el){el.checked=false;el.dispatchEvent(new Event("change",{bubbles:true}));}
    }
    const q=document.createElement("output");q.id="qaExactRequested";q.textContent="0";q.dataset.generation="0";q.dataset.scene="right:p90:ax0:neck0";document.body.append(q);
  });
  const scene="right:p90:ax0:neck0";
  const known=angle=>({angle,sceneKey:scene,completeExact:true,allRequiredChartsVerified:true});
  let displayed={angle:0,sceneKey:scene};
  const setBody=async angle=>page.evaluate(angle=>{
    window.__qa.both({elev:angle,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});
    window.__qa.neck(0);
    const render=window.__qa.renderActualApp(),body=window.__labUpperBody(),q=document.getElementById("qaExactRequested");
    return {right:Number(body.poses.right.elev),left:Number(body.poses.left.elev),slider:Number(document.getElementById("elev").value),requested:Number(q.textContent),generation:Number(q.dataset.generation),loaded:window.__labDeepMuscles().loaded.length,glError:render.glError};
  },angle);
  const start=await setBody(0);assert.equal(start.right,0);assert.equal(start.glError,0);assert.equal(start.loaded,17);
  const rows=[];let previous;
  const steps=[
    {target:44,generation:1,ready:[0,11,22],moving:true,action:"intermediate",body:22},
    {target:60,generation:2,ready:[22,34,45],moving:true,action:"intermediate",body:45,checkStale:true},
    {target:10,generation:3,ready:[45,34,17],moving:true,action:"intermediate",body:17},
    {target:10,generation:4,ready:[17,12],moving:false,action:"wait",body:17},
    {target:10,generation:4,ready:[17,12,10],moving:false,action:"final",body:10},
    {target:0,generation:5,ready:[0,10],moving:false,action:"final",body:0},
    {target:20,generation:6,ready:[0,10,20],moving:true,sceneKey:"right:p40:ax0:neck0",action:"wait",body:0},
  ];
  for(const item of steps){
    const requested={angle:item.target,generation:item.generation,sceneKey:item.sceneKey||scene};
    await page.evaluate(req=>{const q=document.getElementById("qaExactRequested");q.textContent=String(req.angle);q.dataset.generation=String(req.generation);q.dataset.scene=req.sceneKey;},requested);
    const selection=selectExactDisplayPose({requested,displayed,available:item.ready.map(known),moving:item.moving,nowMs:1000,lastCommitMs:800});
    assert.equal(selection.action,item.action,JSON.stringify({item,selection}));
    const staleRejected=item.checkStale? !isCurrentPoseSelection(previous,requested,item.moving):null;
    if(item.checkStale)assert.equal(staleRejected,true);
    let observed=null;
    if(selection.action!=="wait"){
      const live=await page.evaluate(()=>{const q=document.getElementById("qaExactRequested");return {angle:Number(q.textContent),generation:Number(q.dataset.generation),sceneKey:q.dataset.scene};});
      assert.equal(isCurrentPoseSelection(selection,live,item.moving),true);
      observed=await setBody(selection.displayedAngle);
      assert.equal(observed.right,item.body);assert.equal(observed.slider,item.body);
      assert.equal(observed.requested,item.target);assert.equal(observed.generation,item.generation);
      assert.equal(observed.glError,0);assert.equal(observed.loaded,17);
      displayed={angle:selection.displayedAngle,sceneKey:selection.sceneKey};
    } else {
      observed=await page.evaluate(()=>({right:Number(window.__labUpperBody().poses.right.elev),requested:Number(document.getElementById("qaExactRequested").textContent),loaded:window.__labDeepMuscles().loaded.length}));
      assert.equal(observed.right,item.body);assert.equal(observed.requested,item.target);
    }
    rows.push({target:item.target,generation:item.generation,action:selection.action,displayed:item.body,observed,staleRejected});
    previous=selection;
  }
  assert.deepEqual(errors,[]);
  const report={scope:"Actual normal stock-body WebKit with iPhone-equivalent viewport and touch profile; synthetic readiness and externally driven request trace, not v0.77 native precision geometry or trusted gestures.",actualAtlas:true,normalBody:true,simulatedAvailability:true,productAccepted:false,realDeviceTested:false,rows,errors};
  console.log("V077_EXACT_DISPLAY_RIG_REPORT "+JSON.stringify(report));
  await browser.close();if(server)await server.close();process.exit(0);
`;
code='import {selectExactDisplayPose,isCurrentPoseSelection} from "../research/exact-display-pose-policy-v077.mjs";\n'+code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-exact-display-policy-webkit-rig"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual normal rig test failed");
 assert((r.stdout||"").includes("V077_EXACT_DISPLAY_RIG_REPORT"),"missing actual renderer receipt");
}finally{unlinkSync(out);}
