/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-pec-geodesic-origin-webkit-qa.mjs";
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


const rawMarker="window.__qa={";
assert.equal(code.split(rawMarker).length,2,"raw field instrumentation boundary");
code=code.replace(rawMarker,()=>rawMarker+String.raw`
 rawFieldPoints(id,points,owners){
  const spec=V60_ALL.find(s=>s.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,"right"),B=f.binding;
  if(points.length!==owners.length*3)throw Error("raw field dimensions");
  const out=new Array(points.length);
  for(let i=0;i<owners.length;i++){const j=owners[i];if(j<0||j>=B.weights.length)throw Error("raw owner index");const p=[points[3*i],points[3*i+1],points[3*i+2]],q=MuscleDeformation.point(f,p,B.weights[j],B.lane[j],B.material[j]);out[3*i]=q[0];out[3*i+1]=q[1];out[3*i+2]=q[2]}
  return out;
 },
 rawFieldCustom(id,points,attrs){
  const spec=V60_ALL.find(s=>s.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,"right"),B=f.binding;
  if(points.length!==attrs.length)throw Error("attribute dimensions");
  const out=new Array(points.length);
  for(let i=0;i<points.length;i+=3){const p=points.slice(i,i+3),a=attrs.slice(i,i+3),q=MuscleDeformation.point(f,p,a[0],a[1],a[2]);out[i]=q[0];out[i+1]=q[1];out[i+2]=q[2]}
  return out;
 },
`);
const instrumentMarker="const instrument = String.raw"+String.fromCharCode(96),install="window.__qaInstallPecResearch=()=>{\n const original=v73DrawMuscle;let geom=null,shown=0;\n const dispose=()=>{if(geom){for(const k of [\"vbo\",\"nbo\",\"ibo\"])gl.deleteBuffer(geom[k]);geom=null}};\n v73DrawMuscle=(spec,m)=>{if(spec.id!==\"v60PecAbd\"||v56DrawMirror||!geom)return original(spec,m);gl.useProgram(program);drawPart(geom,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);shown++;return true};\n window.__qaPecResearch={\n  set(P,F){dispose();const V=Float32Array.from(P),verts=Array.from({length:V.length/3},(_,i)=>Array.from(V.subarray(3*i,3*i+3)));geom=gpu(mesh(verts,F));shown=0},\n  setup(yaw){window.__qa.skipRender(true);for(const id of [\"v56Back\",\"v56Both\",\"deltoid\",...V60_ALL.map(s=>s.id)]){const e=$(id);if(e){e.checked=true;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}for(const id of [\"sync\",\"cameraAuto\",\"v572Fit\",\"v58Drag2D\"]){const e=$(id);if(e){e.checked=false;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}window.__qa.both({elev:90,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);window.__qa.camera(yaw);$(\"muscleHighlightSelect\").value=\"atlas:v60PecAbd\";$(\"muscleHighlightSide\").value=\"right\";$(\"muscleHighlightDim\").checked=true;$(\"muscleHighlightOnly\").checked=false;$(\"muscleHighlightSelect\").dispatchEvent(new Event(\"change\",{bubbles:true}));if(V60_ALL.filter(x=>v58Visible(x)).length!==17)throw Error(\"all muscles visible gate\");},\n  capture(){shown=0;const r=window.__qa.renderActualApp();return{shown,glError:r.glError,angle:Number(window.__labUpperBody().poses.right.elev),loaded:window.__labDeepMuscles().loaded.length,highlight:window.__labMuscleHighlight()}},\n  clear(){dispose()}\n };\n};";assert.equal(code.split(instrumentMarker).length,2);code=code.replace(instrumentMarker,()=>instrumentMarker+"\n"+install+"\n");
const block=String.raw`
 await page.evaluate(()=>window.__qa.skipRender(true));
 const records=await page.evaluate(()=>window.__qa.exportBindings().filter(x=>x.spec.id==="v60PecAbd").map(({spec,rest,weights,lane,material})=>({spec,rest,weights,lane,material})));assert.equal(records.length,1);
 const mapped=mappedMaterial(records[0],readFileSync(join(cache,"FMA45874.stl")));console.log("V077_PEC_GEODESIC_MAP "+JSON.stringify(mapped.stats));
 const pose=await page.evaluate(({points,owners})=>{window.__qa.both({elev:90,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);const r=window.__qa.renderActualApp(),pec=window.__qa.vertex("v60PecAbd",0),mid=window.__qa.vertex("v60DeltMid",0),trap=window.__qa.vertex("v59TrapUpper",0);return {angle:90,actualAngle:Number(window.__labUpperBody().poses.right.elev),loaded:window.__labDeepMuscles().loaded.length,glError:r.glError,transforms:{humerus:pec.b,scapula:mid.a,clavicle:trap.b},points:window.__qa.rawFieldPoints("v60PecAbd",points,owners)}},{points:mapped.points,owners:mapped.owners});
 const specs=[["humerus","FMA23130.stl"],["scapula","FMA13395.stl"],["clavicle","FMA13322.stl"],["R4","FMA7957.stl"],["R5","FMA8066.stl"],["R6","FMA8175.stl"],["R7","FMA8229.stl"],["R8","FMA8283.stl"],["sternalBody","FMA7487.stl"],["xiphoid","FMA7488.stl"]],bones=specs.map(([name,file])=>({name,buf:existsSync(join(cache,file))?readFileSync(join(cache,file)):null}));
 const result=auditOriginSupport(mapped,pose,bones),images=[];
 if(result.render){
  await page.evaluate(()=>window.__qaInstallPecResearch());
  const D=result.render,orig=Float32Array.from(D.originalWorld),candidate=Float32Array.from(D.candidateWorld),o32=new Uint32Array(orig.buffer),c32=new Uint32Array(candidate.buffer);
  let pinDiff=0;for(let i=0;i<mapped.fixed.length;i++)if(mapped.fixed[i])for(let k=0;k<3;k++)pinDiff+=Number(o32[3*i+k]!==c32[3*i+k]);assert.equal(pinDiff,0);
  for(const [view,yaw] of [["front",Math.PI],["oblique",Math.PI*3/4]]){
   await page.evaluate(y=>window.__qaPecResearch.setup(y),yaw);
   for(const [kind,points] of [["original-raw",D.originalWorld],["hypothesis",D.candidateWorld]]){
    await page.evaluate(({points,F})=>window.__qaPecResearch.set(points,F),{points,F:D.F});const state=await page.evaluate(()=>window.__qaPecResearch.capture());assert(state.shown>0&&state.glError===0&&state.angle===90&&state.loaded===17&&state.highlight.drawn>0);
    const jpg=await page.locator("#viewer").screenshot({type:"jpeg",quality:70}),base=jpg.toString("base64"),sha=createHash("sha256").update(jpg).digest("hex"),name=view+"-"+kind;
    for(let k=0;k<base.length;k+=8000)console.log("V077_PEC_GEODESIC_IMAGE "+JSON.stringify({name,index:k/8000,data:base.slice(k,k+8000)}));
    images.push({name,view,yaw,kind,state,sha,bytes:jpg.length,chunks:Math.ceil(base.length/8000)});
   }
  }
  await page.evaluate(()=>window.__qaPecResearch.clear());
 }
 assert.deepEqual(errors,[]);
 console.log("V077_PEC_GEODESIC_ORIGIN "+JSON.stringify({...result.report,images,renderSHA:result.render?{original:result.render.originalSHA,candidate:result.render.candidateSHA}:null}));
 await browser.close();if(server)await server.close();process.exit(0);
`;
code='import {mappedMaterial,auditOriginSupport} from "../research/pec-geodesic-origin-v077.mjs";\n'+code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-pec-geodesic-origin-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual pec geodesic origin test failed");
 assert((r.stdout||"").includes("V077_PEC_GEODESIC_ORIGIN"),"missing actual pec geodesic origin receipt");
}finally{unlinkSync(out);}
