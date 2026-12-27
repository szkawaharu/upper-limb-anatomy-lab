/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-direction-stock-screen-webkit-qa.mjs";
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
assert.equal(code.split(rawMarker).length,2);
code=code.replace(rawMarker,()=>rawMarker+String.raw`
 screenAllDirections(){
  const area=(P,i,j,k)=>{const a=3*i,b=3*j,c=3*k,x=P[b]-P[a],y=P[b+1]-P[a+1],z=P[b+2]-P[a+2],u=P[c]-P[a],v=P[c+1]-P[a+1],w=P[c+2]-P[a+2];return Math.hypot(y*w-z*v,z*u-x*w,x*v-y*u)};
  const length=(P,i,j)=>Math.hypot(P[3*i]-P[3*j],P[3*i+1]-P[3*j+1],P[3*i+2]-P[3*j+2]);
  const vol=(P,i,j,k)=>{const a=3*i,b=3*j,c=3*k;return (P[a]*(P[b+1]*P[c+2]-P[b+2]*P[c+1])+P[a+1]*(P[b+2]*P[c]-P[b]*P[c+2])+P[a+2]*(P[b]*P[c+1]-P[b+1]*P[c]))/6};
  if(!window.__qaDirectionRest)window.__qaDirectionRest=new Map();
  return V60_ALL.map(spec=>{
   const m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,"right"),B=f.binding,P=B.rest,F=B.faces,n=P.length/3,Q=MuscleDeformation.deform(f);
   if(Q.length!==P.length||!Q.every(Number.isFinite))throw Error("nonfinite stock field "+spec.id);
   let R=window.__qaDirectionRest.get(spec.id);
   if(!R){
    const fa=new Float64Array(F.length/3),edgeMap=new Map();let V=0,degenerate=0;
    for(let a=0;a<F.length;a+=3){const t=[F[a],F[a+1],F[a+2]],v=area(P,...t);fa[a/3]=v;degenerate+=Number(v<=1e-16);V+=vol(P,...t);
     for(let k=0;k<3;k++){const i=t[k],j=t[(k+1)%3],lo=Math.min(i,j),hi=Math.max(i,j),key=lo*n+hi;let z=edgeMap.get(key);if(!z){z={i:lo,j:hi,L:length(P,lo,hi),count:0};edgeMap.set(key,z)}z.count++}}
    const e=[...edgeMap.values()],eligible=e.filter(x=>x.L/atlasScale>=.5),boundary=e.filter(x=>x.count===1).length,nonManifold=e.filter(x=>x.count>2).length;
    R={fa,eligible,V,degenerate,boundary,nonManifold,closed:boundary===0&&nonManifold===0};window.__qaDirectionRest.set(spec.id,R);
   }
   let areaBad=0,edgeBad=0,minArea=Infinity,maxArea=0,minEdge=Infinity,maxEdge=0,V=0,minAreaFace=null,maxAreaFace=null;
   for(let a=0;a<F.length;a+=3){const i=F[a],j=F[a+1],k=F[a+2];V+=vol(Q,i,j,k);const base=R.fa[a/3];if(base<=1e-16)continue;const ratio=area(Q,i,j,k)/base;if(ratio<minArea){minArea=ratio;minAreaFace=a/3}if(ratio>maxArea){maxArea=ratio;maxAreaFace=a/3}areaBad+=Number(ratio<.5||ratio>2)}
   for(const e of R.eligible){const ratio=length(Q,e.i,e.j)/e.L;minEdge=Math.min(minEdge,ratio);maxEdge=Math.max(maxEdge,ratio);edgeBad+=Number(ratio<.5||ratio>2)}
   return {id:spec.id,vertices:n,faces:F.length/3,eligibleArea:F.length/3-R.degenerate,degenerateRest:R.degenerate,areaBad,minArea,maxArea,minAreaFace,maxAreaFace,eligibleEdges:R.eligible.length,edgeBad,minEdge,maxEdge,closedRestTopology:R.closed,boundaryEdges:R.boundary,nonManifoldEdges:R.nonManifold,volumeRatio:R.closed&&Math.abs(R.V)>1e-12?V/R.V:null};
  });
 },
`);
const block=String.raw`
 await page.evaluate(()=>window.__qa.skipRender(true));
 const rows=[];
 for(const plane of [0,45,90]){
  for(const angle of [0,30,90,135,180]){
   const p=await page.evaluate(({plane,angle})=>{
    window.__qa.both({elev:angle,plane,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);
    const render=window.__qa.renderActualApp(),actual=window.__labUpperBody().poses.right;
    return {plane,angle,actualPlane:Number(actual.plane),actualAngle:Number(actual.elev),loaded:window.__labDeepMuscles().loaded.length,glError:render.glError,muscles:window.__qa.screenAllDirections()};
   },{plane,angle});
   assert.equal(p.actualPlane,plane);assert.equal(p.actualAngle,angle);assert.equal(p.loaded,17);assert.equal(p.glError,0);assert.equal(p.muscles.length,17);
   assert(p.muscles.every(x=>Number.isFinite(x.minArea)&&Number.isFinite(x.maxArea)&&Number.isFinite(x.minEdge)&&Number.isFinite(x.maxEdge)));
   rows.push(p);
  }
 }
 assert.deepEqual(errors,[]);
 const summary=rows.filter(p=>p.angle!==0).map(p=>({plane:p.plane,angle:p.angle,topArea:p.muscles.map(x=>({id:x.id,areaBad:x.areaBad,areaFraction:x.areaBad/x.eligibleArea,edgeBad:x.edgeBad})).sort((a,b)=>b.areaFraction-a.areaFraction).slice(0,5),totalAreaBad:p.muscles.reduce((n,x)=>n+x.areaBad,0),totalEdgeBad:p.muscles.reduce((n,x)=>n+x.edgeBad,0)}));
 console.log("V077_DIRECTION_STOCK_SCREEN "+JSON.stringify({scope:"Exact current original stock CPU field of all17 muscles in actual normal WebKit 15 static poses (plane0/45/90, elevation0/30/90/135/180). Area and edge ratios relative to stock rest, volume only where stock surface closed. Source stock baseline, not precise candidate or clinical, contact, continuous, physical-device validation.",rows,summary,normalViewer:true,physicalDevice:false,releaseReady:false}));
 await browser.close();if(server)await server.close();process.exit(0);
`;
code=code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-direction-stock-screen-webkit"}});
 process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");
 if(r.error)throw r.error;
 assert.equal(r.status,0,"actual direction stock screen failed");
 assert((r.stdout||"").includes("V077_DIRECTION_STOCK_SCREEN"),"missing actual direction screen receipt");
}finally{unlinkSync(out);}
