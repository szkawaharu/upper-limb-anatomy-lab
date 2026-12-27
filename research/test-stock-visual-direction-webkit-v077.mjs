/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-stock-visual-direction-webkit-qa.mjs";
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
code=code.replace(desktop,'browser.newPage({ viewport:{width:390,height:844},deviceScaleFactor:1,isMobile:true,hasTouch:true })');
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
 await page.evaluate(()=>window.__qa.skipRender(true));
 const cases=[{name:"front-p90-e30-chest",plane:90,angle:30,yaw:Math.PI,highlight:true},{name:"front-p90-e90-chest",plane:90,angle:90,yaw:Math.PI,highlight:true},{name:"front-p90-e180",plane:90,angle:180,yaw:Math.PI,highlight:false},{name:"front-p90-e180-chest",plane:90,angle:180,yaw:Math.PI,highlight:true},{name:"front-p45-e180-chest",plane:45,angle:180,yaw:Math.PI*3/4,highlight:true}],rows=[];
 for(const x of cases){
  const state=await page.evaluate(x=>{
   const by=id=>document.getElementById(id);
   for(const id of ["v56Back","v56Both","deltoid","v60PecClav","v60PecStern","v60PecAbd","v60PecMinor","v60Subclavius","v60DeltAnt","v60DeltMid","v60DeltPost","v59TrapUpper","v59TrapMiddle","v59TrapLower","v59Lat","v58RhomboidMajor","v58RhomboidMinor","v58Levator","v58Serratus","v58Subscap"]){const el=by(id);if(el){el.checked=true;el.dispatchEvent(new Event("change",{bubbles:true}))}}
   for(const id of ["sync","cameraAuto","v572Fit","v58Drag2D"]){const el=by(id);if(el){el.checked=false;el.dispatchEvent(new Event("change",{bubbles:true}))}}
   window.__qa.both({elev:x.angle,plane:x.plane,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);window.__qa.camera(x.yaw);
   by("muscleHighlightSelect").value=x.highlight?"atlas:v60PecAbd":"";by("muscleHighlightSide").value="right";by("muscleHighlightDim").checked=true;by("muscleHighlightOnly").checked=false;by("muscleHighlightSelect").dispatchEvent(new Event("change",{bubbles:true}));
   const r=window.__qa.renderActualApp(),p=window.__labUpperBody().poses.right;
   return {actualAngle:Number(p.elev),actualPlane:Number(p.plane),loaded:window.__labDeepMuscles().loaded.length,glError:r.glError,highlight:window.__labMuscleHighlight()};
  },x);
  assert.equal(state.actualAngle,x.angle);assert.equal(state.actualPlane,x.plane);assert.equal(state.loaded,17);assert.equal(state.glError,0);
  if(x.highlight){assert(state.highlight.parts.includes("v60PecAbd")&&state.highlight.drawn>0&&!state.highlight.only)}
  const jpg=await page.locator("#viewer").screenshot({type:"jpeg",quality:68}),base=jpg.toString("base64"),sha=createHash("sha256").update(jpg).digest("hex");
  for(let k=0;k<base.length;k+=8000)console.log("V077_STOCK_IMAGE "+JSON.stringify({name:x.name,index:k/8000,data:base.slice(k,k+8000)}));
  rows.push({...x,state,sha,bytes:jpg.length,chunks:Math.ceil(base.length/8000)});
 }
 assert(new Set(rows.map(x=>x.sha)).size===rows.length,"actual poses/highlights must produce distinct images");
 assert.deepEqual(errors,[]);
 console.log("V077_STOCK_VISUAL_REPORT "+JSON.stringify({scope:"Actual ordinary original stock WebKit body at selected high elevation poses, full body muscle highlight only (not hiding others); screenshots for visual inspection, no precision candidate or clinical/physical device acceptance.",rows,releaseReady:false,physicalDevice:false}));
 await browser.close();if(server)await server.close();process.exit(0);
`;
code=code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-stock-visual-direction-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual stock visual direction test failed");
 assert((r.stdout||"").includes("V077_STOCK_VISUAL_REPORT"),"missing actual stock visual receipt");
}finally{unlinkSync(out);}
