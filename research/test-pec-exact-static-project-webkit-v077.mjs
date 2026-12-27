/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-pec-exact-static-project-webkit-qa.mjs";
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
const block=String.raw`
 await page.evaluate(()=>window.__qa.skipRender(true));
 const records=await page.evaluate(()=>window.__qa.exportBindings().filter(x=>x.spec.id==="v60PecAbd").map(({spec,rest,weights,lane,material})=>({spec,rest,weights,lane,material})));
 assert.equal(records.length,1);
 const mapped=mappedMaterial(records[0],readFileSync(join(cache,"FMA45874.stl")));console.log("V077_PEC_SOURCE_MAP "+JSON.stringify(mapped.stats));
 const poses=[];
 for(const angle of [0,45,90,135,180]){
  const pose=await page.evaluate(({angle,points,owners})=>{
   window.__qa.both({elev:angle,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);
   const render=window.__qa.renderActualApp(),body=window.__labUpperBody(),pec=window.__qa.vertex("v60PecAbd",0),mid=window.__qa.vertex("v60DeltMid",0),trap=window.__qa.vertex("v59TrapUpper",0);
   return {angle,actualAngle:Number(body.poses.right.elev),loaded:window.__labDeepMuscles().loaded.length,glError:render.glError,transforms:{humerus:pec.b,scapula:mid.a,clavicle:trap.b},points:window.__qa.rawFieldPoints("v60PecAbd",points,owners)};
  },{angle,points:mapped.points,owners:mapped.owners});
  poses.push(pose);
 }
 const specs=[["humerus","FMA23130.stl"],["scapula","FMA13395.stl"],["clavicle","FMA13322.stl"],["R4","FMA7957.stl"],["R5","FMA8066.stl"],["R6","FMA8175.stl"],["R7","FMA8229.stl"],["R8","FMA8283.stl"],["sternalBody","FMA7487.stl"],["xiphoid","FMA7488.stl"]];
 const bones=specs.map(([name,file])=>({name,buf:existsSync(join(cache,file))?readFileSync(join(cache,file)):null}));
 const result=auditPec(mapped,poses,bones);
 assert.deepEqual(errors,[]);
 console.log("V077_PEC_STATIC_PROJECT "+JSON.stringify(result));
 await browser.close();if(server)await server.close();process.exit(0);
`;
code='import {mappedMaterial,auditPec} from "../research/pec-exact-static-project-v077.mjs";\n'+code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-pec-exact-static-project-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual pec exact static project failed");
 assert((r.stdout||"").includes("V077_PEC_STATIC_PROJECT"),"missing actual pec projection receipt");
}finally{unlinkSync(out);}
