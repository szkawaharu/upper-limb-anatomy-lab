/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-flat-exact-mesh-webkit-qa.mjs";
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


const instrumentMarker="const instrument = String.raw"+String.fromCharCode(96);
const install="window.__qaInstallFlat=async()=>{\n const {flatNormals,bounds,makeGeometry,updateGeometry,disposeGeometry}=await import(\"./research/flat-exact-mesh-v077.mjs\");\n const ids=[\"v59TrapUpper\",\"v60DeltMid\",\"v60DeltPost\"],original=v73DrawMuscle,records=new Map();let mode=null,draws=[];\n function clear(){for(const v of records.values())disposeGeometry(gl,v.g);records.clear()}\n function verts(P){return Array.from({length:P.length/3},(_,i)=>Array.from(P.subarray(3*i,3*i+3)))}\n v73DrawMuscle=(spec,m)=>{\n  if(!mode||!ids.includes(spec.id)||v56DrawMirror)return original(spec,m);\n  let t=performance.now();const f=v73MuscleState(spec,m,\"right\"),P=Float32Array.from(MuscleDeformation.deform(f)),fieldMs=performance.now()-t,F=f.binding.faces;\n  t=performance.now();let old=records.get(spec.id),g;\n  if(mode===\"legacy\"){if(old)disposeGeometry(gl,old.g);g=gpu(mesh(verts(P),Array.from(F)));records.set(spec.id,{g})}\n  else{if(old)g=updateGeometry(gl,old.g,P,F);else {g=makeGeometry(gl,P,F);records.set(spec.id,{g})}}\n  const prepMs=performance.now()-t;gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);draws.push({id:spec.id,fieldMs,prepMs,vertices:P.length/3,faces:F.length/3});return true;\n };\n window.__qaFlat={\n  setup(){\n   window.__qa.skipRender(true);\n   for(const id of [\"v56Back\",\"v56Both\",\"deltoid\",...V60_ALL.map(s=>s.id)]){const e=$(id);if(e){e.checked=true;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n   for(const id of [\"sync\",\"cameraAuto\",\"v572Fit\",\"v58Drag2D\"]){const e=$(id);if(e){e.checked=false;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n   if(V60_ALL.filter(s=>v58Visible(s)).length!==17)throw Error(\"all 17 must be visible\");\n  },\n  setMode(m){clear();mode=m;draws=[]},\n  pose(a){window.__qa.both({elev:a,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,pronation:0,elbow:0});window.__qa.neck(0);window.__qa.camera(0);return Number(window.__labUpperBody().poses.right.elev)},\n  proof(){return ids.map(id=>{const spec=V60_ALL.find(x=>x.id===id),f=v73MuscleState(spec,v58Meshes.get(id),\"right\"),P=Float32Array.from(MuscleDeformation.deform(f)),F=f.binding.faces,old=mesh(verts(P),Array.from(F)),N=flatNormals(P,F),A=new Uint32Array(new Float32Array(old.normals.flat()).buffer),B=new Uint32Array(N.buffer);let differences=0;\n   for(let k=0;k<A.length;k++)differences+=Number(A[k]!==B[k]);let lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(const p of old.vertices)for(let j=0;j<3;j++){lo[j]=Math.min(lo[j],p[j]);hi[j]=Math.max(hi[j],p[j])}return{id,normalWords:A.length,differences,boxExact:JSON.stringify(bounds(P))===JSON.stringify([lo,hi])}})},\n  capture(){draws=[];const t=performance.now(),r=window.__qa.renderActualApp(),submitted=performance.now()-t;gl.finish();return{draws:draws.slice(),submitted,finish:performance.now()-t,glError:r.glError,angle:Number(window.__labUpperBody().poses.right.elev),loaded:window.__labDeepMuscles().loaded.length}},\n  reset(){mode=null;clear()}\n };\n};";
assert.equal(code.split(instrumentMarker).length,2);code=code.replace(instrumentMarker,()=>instrumentMarker+"\n"+install+"\n");
const block=String.raw`
 await page.evaluate(()=>window.__qaInstallFlat());await page.evaluate(()=>window.__qaFlat.setup());
 const angles=[0,5,10,20,30,41,45,90],proof=[];
 for(const a of angles){assert.equal(await page.evaluate(a=>window.__qaFlat.pose(a),a),a);const p=await page.evaluate(()=>window.__qaFlat.proof());assert(p.every(x=>x.differences===0&&x.boxExact));proof.push({angle:a,rows:p})}
 async function run(mode){
  await page.evaluate(mode=>window.__qaFlat.setMode(mode),mode);const rows=[];
  for(const a of angles){
   assert.equal(await page.evaluate(a=>window.__qaFlat.pose(a),a),a);
   const x=await page.evaluate(()=>window.__qaFlat.capture());assert.equal(x.angle,a);assert.equal(x.loaded,17);assert.equal(x.glError,0);assert.equal(x.draws.length,3);
   const shot=[0,20,41,90].includes(a)?createHash("sha256").update(await page.locator("#viewer").screenshot()).digest("hex"):null;
   rows.push({...x,imageSHA:shot});
  }return rows;
 }
 const legacy=await run("legacy"),reusable=await run("reuse");assert.deepEqual(legacy.map(x=>x.imageSHA),reusable.map(x=>x.imageSHA));
 assert(new Set(legacy.map(x=>x.imageSHA).filter(Boolean)).size===4);
 const median=x=>[...x].sort((a,b)=>a-b)[Math.floor(x.length/2)];
 function summarize(r){return {meshPrepMedianMs:median(r.slice(1).map(x=>x.draws.reduce((s,y)=>s+y.prepMs,0))),wholeRenderMedianMs:median(r.slice(1).map(x=>x.finish)),submittedMedianMs:median(r.slice(1).map(x=>x.submitted))}}
 await page.evaluate(()=>window.__qaFlat.reset());assert.deepEqual(errors,[]);
 console.log("V077_FLAT_EXACT_MESH "+JSON.stringify({scope:"Actual normal original 17-muscle WebKit body, three original CPU fields, 8 poses. Flat normal arithmetic and index-buffer reuse vs original CPU mesh constructor. Exact normal Float32 words, bounds, four matched screenshots. Not precision chart, operation gesture, real device or production.",proof,legacy,reusable,summary:{legacy:summarize(legacy),reusable:summarize(reusable)},releaseReady:false,physicalDevice:false}));
 await browser.close();if(server)await server.close();process.exit(0);
`;
code=code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-flat-exact-mesh-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual flat exact mesh test failed");
 assert((r.stdout||"").includes("V077_FLAT_EXACT_MESH"),"missing actual flat mesh receipt");
}finally{unlinkSync(out);}
