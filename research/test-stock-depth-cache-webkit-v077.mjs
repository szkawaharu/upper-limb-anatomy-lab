/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-stock-depth-cache-webkit-qa.mjs";
assert(!existsSync(out),"do not overwrite an existing file");
let code=readFileSync(source,"utf8");
const marker='  console.log("Actual atlas loaded");';
assert.equal(code.split(marker).length,2,"actual atlas instrumentation boundary changed");

code=code.replace('import { staticServer } from "./helpers/static-server.mjs";','import { staticServer } from "./helpers/static-server.mjs";');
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


const htmlRead='  const originalHTML=readFileSync("index.html", "utf8");';
assert.equal(code.split(htmlRead).length,2);
const patchHTML=String.raw`
  let originalHTML=readFileSync("index.html","utf8");
  const change=(a,b)=>{if(originalHTML.split(a).length!==2)throw Error("exact app boundary changed: "+a.slice(0,60));originalHTML=originalHTML.replace(a,()=>b)};
  change("canvas.getContext('webgl',{antialias:true,alpha:false,preserveDrawingBuffer:false})||canvas.getContext('experimental-webgl',{antialias:true,alpha:false})","canvas.getContext('webgl2',{antialias:true,alpha:false,preserveDrawingBuffer:false})");
  change("if(longIndex&&!gl.getExtension('OES_element_index_uint'))","if(false)");
  change("function shader(type,src){let s=gl.createShader(type);gl.shaderSource(s,src);", "function shader(type,src){let s=gl.createShader(type);if(type===gl.VERTEX_SHADER)src='#version 300 es\\n'+src.replace(/\\battribute\\b/g,'in').replace(/\\bvarying\\b/g,'out');else src='#version 300 es\\n'+src.replace('precision mediump float;','precision mediump float;out vec4 qaFragColor;').replace(/\\bvarying\\b/g,'in').replace(/\\bgl_FragColor\\b/g,'qaFragColor');gl.shaderSource(s,src);");
  change("if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}","if(settings.rib&&window.__qaTorsoHook)window.__qaTorsoHook();else if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}");
`;
code=code.replace(htmlRead,()=>patchHTML);
const instrumentMarker="const instrument = String.raw"+String.fromCharCode(96);
assert.equal(code.split(instrumentMarker).length,2);
const install="let qaCacheFrames=null,qaStaticKey=null,qaStaticBuffers=null,qaStaticHits=0,qaStaticMisses=0,qaCacheMode=null;\nfunction qaDepthAssert(){if(!(gl instanceof WebGL2RenderingContext)||SOFTWARE||gl.isContextLost())throw Error(\"actual WebGL2 renderer unavailable\")}\nfunction qaDepthCreate(){const w=canvas.width,h=canvas.height;if(qaCacheFrames&&qaCacheFrames.w===w&&qaCacheFrames.h===h)return;\n if(qaCacheFrames){for(const f of [qaCacheFrames.work,qaCacheFrames.cache]){gl.deleteRenderbuffer(f.color);gl.deleteRenderbuffer(f.depth);gl.deleteFramebuffer(f.f)}}\n gl.bindFramebuffer(gl.FRAMEBUFFER,null);const depthBits=gl.getParameter(gl.DEPTH_BITS),fmt=depthBits>=24?gl.DEPTH_COMPONENT24:gl.DEPTH_COMPONENT16;\n const make=()=>{const f=gl.createFramebuffer();gl.bindFramebuffer(gl.FRAMEBUFFER,f);const color=gl.createRenderbuffer(),depth=gl.createRenderbuffer();for(const [b,k,at]of [[color,gl.RGBA8,gl.COLOR_ATTACHMENT0],[depth,fmt,gl.DEPTH_ATTACHMENT]]){gl.bindRenderbuffer(gl.RENDERBUFFER,b);gl.renderbufferStorage(gl.RENDERBUFFER,k,w,h);gl.framebufferRenderbuffer(gl.FRAMEBUFFER,at,gl.RENDERBUFFER,b)}if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error(\"incomplete actual cache framebuffer\");return {f,color,depth}};\n qaCacheFrames={w,h,depthBits,work:make(),cache:make()};qaStaticKey=null;qaStaticBuffers=null;gl.bindFramebuffer(gl.FRAMEBUFFER,null);\n}\nfunction qaTorsoDraw(){\n const a=v57VisibleTorso().map(({g,color,id})=>{const t=v73TorsoPose(id);return {id,g,color,q:t?.q||ID,p:t?sub(t.p,qr(t.q,t.rest)):OR}});\n const key=JSON.stringify({pv,w:canvas.width,h:canvas.height,rib:settings.rib,parts:a.map(x=>[x.id,x.color,x.q,x.p,x.g.count,x.g.indexType])});\n const handles=a.flatMap(x=>[x.g,x.g.vbo,x.g.nbo,x.g.ibo]);\n const hit=key===qaStaticKey&&qaStaticBuffers&&handles.length===qaStaticBuffers.length&&handles.every((x,i)=>x===qaStaticBuffers[i]);\n const {w,h,work,cache}=qaCacheFrames;\n if(!hit){qaStaticMisses++;gl.bindFramebuffer(gl.FRAMEBUFFER,cache.f);gl.viewport(0,0,w,h);gl.clearColor(.053,.091,.145,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);for(const x of a)drawPart(x.g,x.q,x.p,x.color,1,0);qaStaticKey=key;qaStaticBuffers=handles;}\n else qaStaticHits++;\n gl.bindFramebuffer(gl.READ_FRAMEBUFFER,cache.f);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,work.f);gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT,gl.NEAREST);if(gl.getError())throw Error(\"actual cache color/depth blit failed\");gl.bindFramebuffer(gl.FRAMEBUFFER,work.f);gl.viewport(0,0,w,h);\n}\nconst qaDepthImages=new Map();\nwindow.__qaDepthCache={\n caps(){qaDepthAssert();return {webgl2:true,antialias:gl.getContextAttributes().antialias,depthBits:gl.getParameter(gl.DEPTH_BITS),gpu:window.__labDeepMuscles().gpuSkinning,torso:v57VisibleTorso().length}},\n async run(mode,label){\n  qaDepthAssert();if(mode!==\"default\"&&mode!==\"single\"&&mode!==\"cache\")throw Error(\"bad mode\");\n  if(!qaCacheFrames) {gl.bindFramebuffer(gl.FRAMEBUFFER,null);qaOriginalRender();qaDepthCreate()}\n  if(qaCacheFrames.w!==canvas.width||qaCacheFrames.h!==canvas.height)qaDepthCreate();\n  const {w,h,work}=qaCacheFrames;const beforeHits=qaStaticHits,beforeMiss=qaStaticMisses;\n  window.__qaTorsoHook=mode===\"cache\"?qaTorsoDraw:null;\n  gl.bindFramebuffer(gl.FRAMEBUFFER,mode===\"default\"?null:work.f);\n  const t=performance.now();qaOriginalRender();gl.finish();const renderMs=performance.now()-t;\n  if(w!==canvas.width||h!==canvas.height)throw Error(\"unexpected viewport changed during measurement\");\n  const pixels=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,pixels);const glError=gl.getError();if(glError)throw Error(\"actual FBO read \" + glError);\n  gl.bindFramebuffer(gl.FRAMEBUFFER,null);window.__qaTorsoHook=null;const hash=Array.from(new Uint8Array(await crypto.subtle.digest(\"SHA-256\",pixels)),x=>x.toString(16).padStart(2,\"0\")).join(\"\");\n  qaDepthImages.set(label,pixels);return {mode,label,hash,renderMs,w,h,samples:mode===\"default\"?gl.getParameter(gl.SAMPLES):0,depthBits:qaCacheFrames.depthBits,cacheHits:qaStaticHits-beforeHits,cacheMisses:qaStaticMisses-beforeMiss,glError,allVisible:V60_ALL.filter(x=>v58Visible(x)).length,torso:v57VisibleTorso().length,thoraxVisible:settings.rib,pose:window.__labUpperBody().poses};\n },\n diff(a,b){const x=qaDepthImages.get(a),y=qaDepthImages.get(b);if(!x||!y||x.length!==y.length)throw Error(\"actual pixel buffers mismatch\");let different=0,max=0,pixels=0;for(let i=0;i<x.length;i+=4){let any=false;for(let j=0;j<4;j++){let d=Math.abs(x[i+j]-y[i+j]);if(d){different++;any=true;max=Math.max(max,d)}}pixels+=Number(any)}return {different,max,pixels,totalPixels:x.length/4}},\n reset(){qaStaticKey=null;qaStaticBuffers=null}\n};";
code=code.replace(instrumentMarker,()=>instrumentMarker+"\n"+install+"\n");
const block="\n await page.evaluate(()=>{\n  window.__qa.skipRender(true);\n  for(const id of [\"v56Back\",\"v56Both\",\"deltoid\",\"rib\",\"v59TrapUpper\",\"v59TrapMiddle\",\"v59TrapLower\",\"v59Lat\",\"v58RhomboidMajor\",\"v58RhomboidMinor\",\"v58Levator\",\"v58Serratus\",\"v58Subscap\",\"v60PecClav\",\"v60PecStern\",\"v60PecAbd\",\"v60PecMinor\",\"v60Subclavius\",\"v60DeltAnt\",\"v60DeltMid\",\"v60DeltPost\"]){const e=document.getElementById(id);if(e){e.checked=true;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n  for(const id of [\"sync\",\"cameraAuto\",\"v572Fit\",\"v58Drag2D\"]){const e=document.getElementById(id);if(e){e.checked=false;e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n  const quality=document.getElementById(\"v572Quality\");quality.value=\"light\";quality.dispatchEvent(new Event(\"change\",{bubbles:true}));\n  window.__qa.both({elev:0,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);window.__qa.camera(0);window.__qaDepthCache.reset()\n });\n const caps=await page.evaluate(()=>window.__qaDepthCache.caps());console.log(\"V077_ACTUAL_CACHE_CAPS \"+JSON.stringify(caps));\n assert(caps.webgl2&&caps.gpu&&caps.torso===79);\n const rows=[];\n for(const [i,angle,neck,yaw,rib] of [[0,0,0,0,true],[1,15,0,null,true],[2,30,0,null,true],[3,44,0,null,true],[4,30,0,Math.PI/2,true],[5,30,15,null,true],[6,30,15,null,false],[7,30,15,null,true]]){\n  await page.evaluate(({angle,neck,yaw,rib})=>{\n   window.__qa.both({elev:angle,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(neck);if(yaw!==null)window.__qa.camera(yaw);\n   const cb=document.getElementById(\"rib\");if(cb.checked!==rib){cb.checked=rib;cb.dispatchEvent(new Event(\"input\",{bubbles:true}));cb.dispatchEvent(new Event(\"change\",{bubbles:true}))}\n  },{angle,neck,yaw,rib});\n  const normal=await page.evaluate(i=>window.__qaDepthCache.run(\"default\",\"d\"+i),i);\n  const single=await page.evaluate(i=>window.__qaDepthCache.run(\"single\",\"s\"+i),i);\n  const cached=await page.evaluate(i=>window.__qaDepthCache.run(\"cache\",\"c\"+i),i);\n  const diff=await page.evaluate(i=>({cache:window.__qaDepthCache.diff(\"s\"+i,\"c\"+i),antialias:window.__qaDepthCache.diff(\"d\"+i,\"s\"+i)}),i);\n  assert.equal(single.allVisible,17);assert.equal(cached.allVisible,17);assert.equal(single.thoraxVisible,rib);assert.equal(cached.thoraxVisible,rib);assert.deepEqual(single.pose,cached.pose);assert.equal(single.hash,cached.hash);assert.equal(diff.cache.different,0);\n  const row={i,angle,neck,yaw,rib,normal,single,cached,diff};rows.push(row);console.log(\"V077_ACTUAL_CACHE_ROW \"+JSON.stringify(row));\n }\n assert(rows.slice(1,4).every(x=>x.cached.cacheHits===1&&x.cached.cacheMisses===0));\n assert(rows[4].cached.cacheMisses===1);\n assert(rows[6].cached.cacheHits===0&&rows[6].cached.cacheMisses===0);\n assert.deepEqual(errors,[]);\n console.log(\"V077_ACTUAL_STATIC_DEPTH_CACHE \"+JSON.stringify({scope:\"Actual stock WebGL2-adapted renderer, same 17 muscles and exact 79 atlas torso, single-sample baseline vs exact reusable color+depth. MSAA default also compared to single sample; no current WebGL1, physical-device or release acceptance.\",caps,rows,allExact:true,releaseReady:false}));\n await browser.close();if(server)await server.close();process.exit(0);\n";
code=code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:12*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_OUTPUT:"test-results/v077-stock-depth-cache-webkit"}});process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");if(r.error)throw r.error;assert.equal(r.status,0,"actual static depth cache test failed");assert((r.stdout||"").includes("V077_ACTUAL_STATIC_DEPTH_CACHE"),"missing cache receipt")}finally{unlinkSync(out)}
