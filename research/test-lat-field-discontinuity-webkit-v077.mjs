/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-lat-field-discontinuity-webkit-qa.mjs";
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
 rawFieldAttributeCases(id,samples){
  const spec=V60_ALL.find(s=>s.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,"right"),B=f.binding;
  return samples.map(s=>{
   const ai=[B.weights[s.ownerA],B.lane[s.ownerA],B.material[s.ownerA]],aj=[B.weights[s.ownerB],B.lane[s.ownerB],B.material[s.ownerB]];
   if(ai.some((v,i)=>v!==s.attrsA[i])||aj.some((v,i)=>v!==s.attrsB[i]))throw Error("attribute identity mismatch");
   const evaluate=p=>Array.from({length:8},(_,mask)=>{const a=ai.map((v,k)=>mask&(1<<k)?aj[k]:v);return Array.from(MuscleDeformation.point(f,p,a[0],a[1],a[2]))});
   return {atA:evaluate(s.pA),atB:evaluate(s.pB)};
  })
 },
`);
const block=String.raw`
  await page.evaluate(()=>window.__qa.skipRender(true));
  const records=await page.evaluate(()=>window.__qa.exportBindings().filter(x=>["v59Lat","v60DeltAnt"].includes(x.spec.id)).map(({spec,rest,weights,lane,material})=>({spec,rest,weights,lane,material})));
  assert.equal(records.length,2);
  const samples={};
  for(const r of records){
    const fixed=r.weights.map((w,i)=>w===0?i:-1).filter(i=>i>=0);assert(fixed.length>0);
    samples[r.spec.id]=[fixed[0],fixed[Math.floor(fixed.length/2)],fixed.at(-1)];
  }
  const poses=[];
  for(const angle of [84.0625]){
    const p=await page.evaluate(({angle,samples})=>{
      window.__qa.both({elev:angle,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);
      const render=window.__qa.renderActualApp(),body=window.__labUpperBody();
      const lat=window.__qa.vertex("v59Lat",0),ant=window.__qa.vertex("v60DeltAnt",0),mid=window.__qa.vertex("v60DeltMid",0);
      const grab=id=>samples[id].map(index=>({index,point:Array.from(window.__qa.vertex(id,index).point)}));
      return {angle,actualAngle:Number(body.poses.right.elev),loaded:window.__labDeepMuscles().loaded.length,glError:render.glError,transforms:{lat:lat.a,ant:ant.a,scap:mid.a},samples:{lat:grab("v59Lat"),ant:grab("v60DeltAnt")}};
    },{angle,samples});
    poses.push(p);
  }
  const buffers={lat:readFileSync(join(cache,"FMA13358.stl")),ant:readFileSync(join(cache,"FMA34680.stl")),scap:readFileSync(join(cache,"FMA13395.stl")),clav:readFileSync(join(cache,"FMA13322.stl"))};
  const prep=prepareLatRawField(records,buffers);const rawPosed=await page.evaluate(x=>window.__qa.rawFieldPoints('v59Lat',x.points,x.owners),prep);const prepared=prepareEdgeSamples(records,buffers,prep,rawPosed);const ev=await page.evaluate(x=>window.__qa.rawFieldAttributeCases("v59Lat",x),prepared.samples);const result=auditEdgeDecomposition(prepared,ev,poses[0]);
  assert.deepEqual(errors,[]);
  console.log("V077_LAT_FIELD_DISCONTINUITY "+JSON.stringify({...result,normalViewer:true,atlasLoaded:17,physicalDevice:false}));
  await browser.close();if(server)await server.close();process.exit(0);
`;
code='import {prepareEdgeSamples,auditEdgeDecomposition,prepareLatRawField} from "../research/audit-lat-field-discontinuity-v077.mjs";\n'+code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-lat-field-discontinuity-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual attachment source test failed");
 assert((r.stdout||"").includes("V077_LAT_FIELD_DISCONTINUITY"),"missing actual owner audit receipt");
}finally{unlinkSync(out);}
