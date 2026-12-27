/**
 * Research-only trusted-pointer test on the real normal V0.76 app renderer.
 * Simulates delayed availability; NOT the v0.77 exact chart loader or a
 * release candidate. Does not modify the checked-in viewer.
 */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-hybrid-pointer-qa.mjs";
assert(!existsSync(out),"do not overwrite a file");
let code=readFileSync(source,"utf8");
const marker='  console.log("Actual atlas loaded");';assert.equal(code.split(marker).length,2);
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
  // Install only after the original viewer finished its real atlas loading.
  // Each accepted test pose runs the original whole-body update and renderer.
  // The mock cache represents availability, not an anatomical qualification.
  await page.evaluate(async()=>{
    const {selectExactDisplayPose,isCurrentPoseSelection}=await import("./research/exact-display-pose-policy-v077.mjs");
    window.__qa.skipRender(true);
    for(const id of ["sync","cameraAuto","v572Fit","v58Drag2D"]){
      const el=document.getElementById(id);if(el){el.checked=false;el.dispatchEvent(new Event("change",{bubbles:true}));}
    }
    const manual=document.getElementById("directJointChoice");manual.value="elev";manual.dispatchEvent(new Event("change",{bubbles:true}));
    if(!window.__labDirect().grabMode)document.getElementById("grabModeToggle").click();
    const originalUpdate=update,scene="right:p90:ax0:neck0";
    let enabled=false,allowIntermediate=false,live=false,generation=0,requested=0,displayed=0,lastCommit=0,ready=[],trace=[];
    const out=document.createElement("output");out.id="qaPolicyStatus";out.setAttribute("role","status");document.body.append(out);
    const writeStatus=()=>{out.textContent="requested "+requested+" / displayed "+displayed;out.dataset.generation=String(generation)};
    canvas.addEventListener("pointerdown",()=>{if(enabled)live=true;},true);
    for(const kind of ["pointerup","pointercancel","lostpointercapture"])canvas.addEventListener(kind,()=>{if(enabled)live=false;},true);
    update=function(){
      if(!enabled)return originalUpdate();
      const el=document.getElementById("elev"),n=Number(el.value);
      if(n!==requested){requested=n;generation++}
      const req={angle:requested,generation,sceneKey:scene},disp={angle:displayed,sceneKey:scene};
      const actualScene=v56Side==="right"&&Number(document.getElementById("plane").value)===90&&Number(document.getElementById("axial").value)===0&&v73NeckAngleValue()===0&&!document.getElementById("sync").checked;
      if(!actualScene)throw Error("unexpected scene in test-only gate");
      const plan=selectExactDisplayPose({requested:req,displayed:disp,available:ready.map(angle=>({angle,sceneKey:scene,completeExact:true,allRequiredChartsVerified:true})),moving:live&&allowIntermediate,nowMs:performance.now(),lastCommitMs:lastCommit,minimumIntervalMs:100});
      if(plan.action!=="wait"&&isCurrentPoseSelection(plan,{angle:Number(el.value),generation,sceneKey:scene},live&&allowIntermediate)){
        const finalRequest=el.value;
        try{el.value=String(plan.displayedAngle);originalUpdate();displayed=Number(settings.elev);lastCommit=performance.now();}
        finally{el.value=finalRequest;document.getElementById("elevV").textContent=finalRequest+"°";}
        if(displayed!==plan.displayedAngle)throw Error("body pose mismatch");
        trace.push({action:plan.action,requested,displayed,generation,live});
      }
      writeStatus();
    };
    const snapshot=()=>({requested:Number(document.getElementById("elev").value),displayed:Number(settings.elev),generation,live,trace:trace.slice(),direct:window.__labDirect().active,loaded:window.__labDeepMuscles().loaded.length});
    window.__qaPolicy={
      configure(previews,initial,available){
        enabled=false;
        window.__qa.both({elev:initial,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});
        window.__qa.neck(0);
        window.__qa.camera(0);
        const r=window.__qa.renderActualApp();if(r.glError)throw Error("initial GL error");
        requested=displayed=initial;generation=0;live=false;trace=[];ready=available.slice();lastCommit=performance.now()-1000;allowIntermediate=previews;enabled=true;writeStatus();
        return snapshot();
      },
      ready(available){ready=available.slice();update();return snapshot();},
      snapshot,
      capture(){const r=window.__qa.renderActualApp();return {...snapshot(),glError:r.glError,wholeBody:window.__labUpperBody().poses.right.elev};},
      pick(direction,distance=101){
        const rect=canvas.getBoundingClientRect(),h=v621Handles().find(x=>x.id==="elev"&&x.side==="right");
        if(!h)throw Error("right upper-arm handle unavailable");
        const candidates=[.5,.65,.35,.8,.2].map(t=>({x:rect.left+h.a[0]*(1-t)+h.b[0]*t,y:rect.top+h.a[1]*(1-t)+h.b[1]*t}));
        // Keep the whole 101px drag on the actual canvas, not on controls.
        for(const p of candidates){
          const end=p.y+direction*distance,hit=v621Pick(p.x,p.y,false);
          if(hit?.side==="right"&&hit.field==="elev"&&p.y>rect.top+8&&p.y<rect.bottom-8&&end>rect.top+8&&end<rect.bottom-8&&document.elementFromPoint(p.x,p.y)===canvas)return p;
        }
        throw Error("no safe right upper arm drag in current camera");
      },
      reset(){enabled=false;update();}
    };
  });
  async function run(previews,initial,direction,available,distance=101,minTravel=30){
    const begin=await page.evaluate(x=>window.__qaPolicy.configure(x.previews,x.initial,x.available),{previews,initial,available});
    assert.equal(begin.displayed,initial);assert.equal(begin.loaded,17);
    const p=await page.evaluate(x=>window.__qaPolicy.pick(x.direction,x.distance),{direction,distance});
    await page.mouse.move(p.x,p.y);await page.mouse.down();
    assert.equal(await page.evaluate(()=>window.__labDirect().active),"elev");
    const steps=[];let lastDrawn=initial;
    for(let i=1;i<=4;i++){
      await page.mouse.move(p.x,p.y+direction*distance*i/4);await page.waitForTimeout(140);
      let state=await page.evaluate(()=>window.__qaPolicy.snapshot());
      const changed=state.displayed!==lastDrawn;
      if(changed){state=await page.evaluate(()=>window.__qaPolicy.capture());assert.equal(state.glError,0);assert.equal(Number(state.wholeBody),state.displayed);lastDrawn=state.displayed;}
      assert.equal(state.loaded,17);
      if(direction<0){assert(state.displayed>=initial&&state.displayed<=state.requested);}
      else{assert(state.displayed<=initial&&state.displayed>=state.requested);}
      steps.push({requested:state.requested,displayed:state.displayed,live:state.live,renderedChangedPose:changed});
    }
    await page.mouse.up();
    const release=await page.evaluate(()=>window.__qaPolicy.capture());
    assert.equal(release.live,false);assert.equal(release.glError,0);assert(Math.abs(release.requested-initial)>=minTravel,"trusted gesture did not request enough motion");
    assert(!available.includes(release.requested),"target was not withheld");
    assert.notEqual(release.displayed,release.requested,"test final must wait for exact availability");
    await page.evaluate(a=>window.__qaPolicy.ready(a),[...available,release.requested]);
    const final=await page.evaluate(()=>window.__qaPolicy.capture());
    assert.equal(final.displayed,release.requested);assert.equal(final.requested,release.requested);assert.equal(final.glError,0);assert.equal(Number(final.wholeBody),final.displayed);
    assert(final.trace.every(x=>x.action!=="intermediate"||x.live===true),"intermediate after release");
    const image=await page.evaluate(()=>document.querySelector('canvas').toDataURL('image/png'));
    return {previews,initial,direction,available,steps,release,final,finalCanvasSHA:createHash("sha256").update(image).digest("hex")};
  }
  // Plan on a synthetic, deliberately tiny shard manifest. The normal
  // stock-body renderer is real; native candidate decode/network is not.
  const sceneKey="right:p90:ax0:neck0",requiredCharts=["trap","mid","post"],slot=256;
  const frame=a=>({angle:a,sceneKey,manifestVerified:true,completeBracket:true,
   parts:requiredCharts.map((chartId,i)=>({chartId,key:chartId+":"+Math.floor(a/2),rawBytes:[128,64,64][i]}))});
  function near(c){const keys=new Map(c.pinned.map(p=>[p.key,p.rawBytes])),angles=[c.currentAngle],max=c.budgetBytes-c.reserveBytes;
   for(const f of [...c.candidates].sort((a,b)=>Math.abs(a.angle-c.currentAngle)-Math.abs(b.angle-c.currentAngle)||a.angle-b.angle)){
    if(angles.includes(f.angle))continue;const cost=f.parts.filter(p=>!keys.has(p.key)).reduce((s,p)=>s+p.rawBytes,0);
    if([...keys.values()].reduce((s,v)=>s+v,0)+cost>max)continue;for(const p of f.parts)keys.set(p.key,p.rawBytes);angles.push(f.angle);
   }return {angles,bytes:[...keys.values()].reduce((s,v)=>s+v,0)};
  }
  function metric(x){const lag=x.steps.map(s=>Math.abs(s.requested-s.displayed));return {maximumLagDeg:Math.max(...lag),meanLagDeg:lag.reduce((a,b)=>a+b)/lag.length,releaseLagDeg:Math.abs(x.release.requested-x.release.displayed),intermediates:x.final.trace.filter(t=>t.action==="intermediate").length,requested:x.final.requested,finalCanvasSHA:x.finalCanvasSHA}}
  const scenarios=[{name:"wide up",initial:0,direction:-1,distance:101,minTravel:30},{name:"small reverse",initial:40,direction:1,distance:12,minTravel:2}];
  const results=[];
  for(const sc of scenarios){
   const baseline=await run(false,sc.initial,sc.direction,[sc.initial],sc.distance,sc.minTravel),target=baseline.final.requested;
   const cfg={sceneKey,lo:0,hi:90,currentAngle:sc.initial,candidates:Array.from({length:91},(_,i)=>frame(i)).filter(x=>x.angle!==target),requiredCharts,pinned:frame(sc.initial).parts,budgetBytes:slot*12,reserveBytes:slot*2,maxPoses:100};
   const np=near(cfg),sp=planSpreadPrewarm(cfg),hp=planSpreadPrewarm({...cfg,nearRadius:2,localBudgetBytes:slot*4});
   assert(np.bytes===sp.plannedBytes&&sp.plannedBytes===hp.plannedBytes,"same synthetic memory budget");
   const options=[["near",np.angles],["spread",[sc.initial,...sp.selectedAngles]],["hybrid",[sc.initial,...hp.selectedAngles]]];
   const resultsByMode={};
   for(const [name,available] of options){
    const actual=await run(true,sc.initial,sc.direction,available,sc.distance,sc.minTravel);
    assert.equal(actual.final.requested,target,"same trusted pointer input final target");
    resultsByMode[name]={available,steps:actual.steps,release:{requested:actual.release.requested,displayed:actual.release.displayed},metric:metric(actual),liveIntermediateOnly:actual.final.trace.every(t=>t.action!=="intermediate"||t.live===true)};console.log("V077_HYBRID_POINTER_MODE "+JSON.stringify({scenario:sc.name,name,...resultsByMode[name]}));
   }
   const hashes=[baseline.finalCanvasSHA,...Object.values(resultsByMode).map(x=>x.metric.finalCanvasSHA)];
   const receipt={...sc,syntheticBytes:np.bytes,target,baseline:metric(baseline),modes:resultsByMode,finalCanvasExact:new Set(hashes).size===1};results.push(receipt);console.log("V077_HYBRID_POINTER_CASE "+JSON.stringify(receipt));
  }
  assert.deepEqual(errors,[]);
  console.log("V077_HYBRID_POINTER_REPORT "+JSON.stringify({scope:"Actual stock body trusted pointer gesture, synthetic exact chart availability and memory only. Not v0.77 precise charts or physical touch/network speed.",actualAtlas:true,normalBody:true,simulatedAvailability:true,productAccepted:false,realDeviceTested:false,results,errors}));
  await browser.close();if(server)await server.close();process.exit(0);
`;
// The viewer is enclosed in a local script scope, so install the wrapper
// inside the existing QA instrumentation, not in an unrelated evaluate realm.
const installStart="  await page.evaluate(async()=>{\n",installEnd="\n  });\n  async function run(";
const start=block.indexOf(installStart),end=block.indexOf(installEnd,start);
assert(start>=0&&end>start,"pointer installation block changed");
const installBody=block.slice(start+installStart.length,end);
const instrumentMarker="const instrument = String.raw"+String.fromCharCode(96);
assert.equal(code.split(instrumentMarker).length,2,"viewer QA scope changed");
code=code.replace(instrumentMarker,()=>instrumentMarker+"\nwindow.__qaInstallPointerPolicy=async()=>{\n"+installBody+"\n};\n");
const runBlock=block.slice(0,start)+"  await page.evaluate(()=>window.__qaInstallPointerPolicy());\n  async function run("+block.slice(end+installEnd.length);
code='import {planSpreadPrewarm} from "../research/spread-exact-prewarm-plan-v077.mjs";\n'+code.replace(marker,marker+"\n"+runBlock);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-hybrid-pointer"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual pointer test failed");
 assert((r.stdout||"").includes("V077_HYBRID_POINTER_REPORT"),"missing actual pointer receipt");
}finally{unlinkSync(out);}
