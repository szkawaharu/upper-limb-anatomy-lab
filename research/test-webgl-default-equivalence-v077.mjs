/** Research-only normal WebKit attachment owner export with exact atlas identity. No production, clinical, physical-device or candidate acceptance. */
import {readFileSync,writeFileSync,unlinkSync,existsSync} from "node:fs";
import {spawnSync} from "node:child_process";
import assert from "node:assert/strict";
const source="tests/browser-v073.mjs",out="tests/.v077-webgl-default-equivalence-qa.mjs";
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
  if(process.env.QA_BACKEND==='webgl2'){
  change("canvas.getContext('webgl',{antialias:true,alpha:false,preserveDrawingBuffer:false})||canvas.getContext('experimental-webgl',{antialias:true,alpha:false})","canvas.getContext('webgl2',{antialias:true,alpha:false,preserveDrawingBuffer:false})");
  change("if(longIndex&&!gl.getExtension('OES_element_index_uint'))","if(false)");
  change("function shader(type,src){let s=gl.createShader(type);gl.shaderSource(s,src);", "function shader(type,src){let s=gl.createShader(type);if(type===gl.VERTEX_SHADER)src='#version 300 es\\n'+src.replace(/\\battribute\\b/g,'in').replace(/\\bvarying\\b/g,'out');else src='#version 300 es\\n'+src.replace('precision mediump float;','precision mediump float;out vec4 qaFragColor;').replace(/\\bvarying\\b/g,'in').replace(/\\bgl_FragColor\\b/g,'qaFragColor');gl.shaderSource(s,src);");
  change("if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}","if(settings.rib&&window.__qaTorsoHook)window.__qaTorsoHook();else if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}");
  }
`;
code=code.replace(htmlRead,()=>patchHTML);
const instrumentMarker="const instrument = String.raw"+String.fromCharCode(96);
assert.equal(code.split(instrumentMarker).length,2);
const install="window.__qaDefaultFrame=async(label)=>{\n if(SOFTWARE||gl.isContextLost())throw Error(\"ordinary GPU renderer unavailable\");\n gl.bindFramebuffer(gl.FRAMEBUFFER,null);\n const t=performance.now();qaOriginalRender();gl.finish();const ms=performance.now()-t;\n const w=canvas.width,h=canvas.height,pixels=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,pixels);const err=gl.getError();if(err)throw Error(\"actual ordinary pixel read \"+err);\n const H=async bytes=>Array.from(new Uint8Array(await crypto.subtle.digest(\"SHA-256\",bytes)),n=>n.toString(16).padStart(2,\"0\")).join(\"\");\n const fields=[];for(const id of [\"v59TrapUpper\",\"v60DeltMid\",\"v60DeltPost\"]){const spec=V60_ALL.find(x=>x.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,\"right\"),v=Float32Array.from(MuscleDeformation.deform(f));fields.push({id,vertices:v.length/3,sha:await H(new Uint8Array(v.buffer))})}\n let b64=\"\";for(let i=0;i<pixels.length;i+=32768)b64+=String.fromCharCode(...pixels.subarray(i,i+32768));\n return {label,w,h,sha:await H(pixels),rgba:btoa(b64),renderMs:ms,webgl2:typeof WebGL2RenderingContext!==\"undefined\"&&gl instanceof WebGL2RenderingContext,samples:gl.getParameter(gl.SAMPLES),depthBits:gl.getParameter(gl.DEPTH_BITS),fields,pose:window.__labUpperBody().poses,camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target.slice()},allVisible:V60_ALL.filter(x=>v58Visible(x)).length,torso:v57VisibleTorso().length,glError:err}\n};";
code=code.replace(instrumentMarker,()=>instrumentMarker+"\n"+install+"\n");
const block="\nawait page.evaluate(()=>{\n window.__qa.skipRender(true);\n for(const id of [\"v56Back\",\"v56Both\",\"deltoid\",\"rib\",\"v59TrapUpper\",\"v59TrapMiddle\",\"v59TrapLower\",\"v59Lat\",\"v58RhomboidMajor\",\"v58RhomboidMinor\",\"v58Levator\",\"v58Serratus\",\"v58Subscap\",\"v60PecClav\",\"v60PecStern\",\"v60PecAbd\",\"v60PecMinor\",\"v60Subclavius\",\"v60DeltAnt\",\"v60DeltMid\",\"v60DeltPost\"]){const e=document.getElementById(id);if(e){e.checked=true;e.dispatchEvent(new Event(\"input\",{bubbles:true}));e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n for(const id of [\"sync\",\"cameraAuto\",\"v572Fit\",\"v58Drag2D\"]){const e=document.getElementById(id);if(e){e.checked=false;e.dispatchEvent(new Event(\"input\",{bubbles:true}));e.dispatchEvent(new Event(\"change\",{bubbles:true}))}}\n const quality=document.getElementById(\"v572Quality\");quality.value=\"light\";quality.dispatchEvent(new Event(\"change\",{bubbles:true}));\n window.__qa.both({elev:0,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(0);window.__qa.camera(0)\n});\nconst rows=[];\nfor(const [label,elev,neck,yaw,quality]of [[\"a0\",0,0,0,\"light\"],[\"a30\",30,0,null,\"light\"],[\"rear90\",90,0,Math.PI,\"light\"],[\"neck15\",44,15,Math.PI/2,\"light\"],[\"idle44\",44,15,null,\"high\"]]){\n await page.evaluate(({elev,neck,yaw,quality})=>{\n const q=document.getElementById(\"v572Quality\");if(q.value!==quality){q.value=quality;q.dispatchEvent(new Event(\"change\",{bubbles:true}))}\n window.__qa.both({elev,plane:90,axial:0,elbow:0,pronation:0},{elev:0,plane:0,axial:0,elbow:0,pronation:0});window.__qa.neck(neck);if(yaw!==null)window.__qa.camera(yaw);\n },{elev,neck,yaw,quality});\n const x=await page.evaluate(label=>window.__qaDefaultFrame(label),label);const buf=Buffer.from(x.rgba,\"base64\");delete x.rgba;\n assert.equal(buf.length,x.w*x.h*4);assert.equal(x.allVisible,17);assert.equal(x.torso,79);assert.equal(x.webgl2,process.env.QA_BACKEND===\"webgl2\");assert.equal(x.glError,0);assert.equal(x.pose.right.elev,elev);\n writeFileSync(join(out,label+\".rgba\"),buf);rows.push(x);console.log(\"V077_DEFAULT_FRAME \"+JSON.stringify(x));\n}\nassert.deepEqual(errors,[]);\nconsole.log(\"V077_DEFAULT_FRAMES \"+JSON.stringify({backend:process.env.QA_BACKEND,rows}));await browser.close();if(server)await server.close();process.exit(0);\n";
code=code.replace(marker,marker+"\n"+block);
writeFileSync(out,code,{flag:"wx"});
try{
 const reports=[],root="test-results/v077-webgl-default-equivalence";
 for(const backend of ["webgl1","webgl2"]){
  const r=spawnSync(process.execPath,[out],{encoding:"utf8",timeout:10*60*1000,maxBuffer:16*1024*1024,env:{...process.env,QA_BACKEND:backend,QA_OUTPUT:root+"/"+backend}});
  process.stdout.write(r.stdout||"");process.stderr.write(r.stderr||"");if(r.error)throw r.error;assert.equal(r.status,0,"actual ordinary WebGL renderer failed: "+backend);const line=r.stdout.split("\n").find(x=>x.startsWith("V077_DEFAULT_FRAMES "));assert(line);reports.push(JSON.parse(line.slice("V077_DEFAULT_FRAMES ".length)));
 }
 const rows=[];
 for(let i=0;i<reports[0].rows.length;i++){
  const a=reports[0].rows[i],b=reports[1].rows[i];assert.equal(a.label,b.label);assert.equal(a.w,b.w);assert.equal(a.h,b.h);
  const x=readFileSync(root+"/webgl1/"+a.label+".rgba"),y=readFileSync(root+"/webgl2/"+a.label+".rgba");assert.equal(x.length,y.length);
  let different=0,pixels=0,max=0;for(let k=0;k<x.length;k+=4){let any=false;for(let j=0;j<4;j++){let d=Math.abs(x[k+j]-y[k+j]);if(d){different++;max=Math.max(max,d);any=true;}}pixels+=Number(any);}
  rows.push({label:a.label,webgl1:a,webgl2:b,poseExact:JSON.stringify(a.pose)===JSON.stringify(b.pose),cameraExact:JSON.stringify(a.camera)===JSON.stringify(b.camera),fieldsExact:JSON.stringify(a.fields)===JSON.stringify(b.fields),differentBytes:different,differentPixels:pixels,maxChannelDiff:max,totalPixels:x.length/4});
 }
 console.log("V077_WEBGL_DEFAULT_EQUIVALENCE "+JSON.stringify({scope:"Actual same original 17 muscles and 79 torso in ordinary default antialiased WebKit render; WebGL1 current context versus adapted shader WebGL2 context, same camera and posture. No actual device or release acceptance.",rows,allPixelExact:rows.every(x=>x.differentBytes===0),allRawExact:rows.every(x=>x.poseExact&&x.cameraExact&&x.fieldsExact),releaseReady:false}));
}finally{unlinkSync(out)}
