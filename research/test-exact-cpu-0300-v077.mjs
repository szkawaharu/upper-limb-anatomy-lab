import fs from 'node:fs';
import path from 'node:path';
import http from 'node:http';
import crypto from 'node:crypto';
import zlib from 'node:zlib';
import assert from 'node:assert/strict';
import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-exact-cpu-0300'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');
fs.mkdirSync(OUT,{recursive:true});
const J=p=>JSON.parse(fs.readFileSync(path.join(ROOT,p),'utf8')),H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const original=fs.readFileSync(path.join(ROOT,'index.html'),'utf8');assert.equal(G(Buffer.from(original)),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const atlasExpected=new Map();
for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const gpuStart=original.indexOf('function gpu(m){'),gpuEnd=original.indexOf('\n',gpuStart);assert(gpuStart>0&&gpuEnd>gpuStart);const from=original.slice(gpuStart,gpuEnd);const fastGPU=from.replace('function gpu(m)','function qaGPUImplementation(m)').replace('new Float32Array(m.vertices.flat())','qaPack(m.vertices)').replace('new Float32Array(m.normals.flat())','qaPack(m.normals)');assert(fastGPU.includes('qaPack(m.vertices)')&&fastGPU.includes('qaPack(m.normals)'));
const HOOK="\nconst qaBaseMesh=mesh,qaBaseGPU=gpu;\nconst qaPack=(rows)=>{const a=new Float32Array(rows.length*3);let i=0;for(let j=0;j<rows.length;j++){const r=rows[j];a[i++]=r[0];a[i++]=r[1];a[i++]=r[2]}return a};\nfunction qaMeshFast(vertices,faces){\n const normals=Array.from({length:vertices.length},()=>[0,0,0]);\n for(let i=0;i<faces.length;i+=3){\n  const ia=faces[i],ib=faces[i+1],ic=faces[i+2],a=vertices[ia],b=vertices[ib],c=vertices[ic];\n  const ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2],vx=c[0]-a[0],vy=c[1]-a[1],vz=c[2]-a[2];\n  const x=uy*vz-uz*vy,y=uz*vx-ux*vz,z=ux*vy-uy*vx;\n  let n=normals[ia];n[0]+=x;n[1]+=y;n[2]+=z;\n  n=normals[ib];n[0]+=x;n[1]+=y;n[2]+=z;\n  n=normals[ic];n[0]+=x;n[1]+=y;n[2]+=z;\n }\n return {vertices,faces,normals:normals.map(norm)}\n}\nconst qaGPUFast=__GPU_FAST__;\nlet qaMode='base',qaProfile=null,qaGeometry=null,qaFrames=null;\nfunction qaStat(name,t){if(!qaProfile)return;const q=qaProfile[name]||(qaProfile[name]={calls:0,ms:0,max:0});const x=performance.now()-t;q.calls++;q.ms+=x;q.max=Math.max(q.max,x)}\nfunction qaTimed(name,fn){return function(...a){if(!qaProfile)return fn.apply(this,a);const t=performance.now();try{return fn.apply(this,a)}finally{qaStat(name,t)}}}\nfunction qaSame(a,b,msg){if(a.length!==b.length)throw Error(msg+' length');for(let i=0;i<a.length;i++)if(!Object.is(a[i],b[i]))throw Error(msg+' index '+i+': '+a[i]+' != '+b[i])}\nmesh=function(vertices,faces){\n const t=performance.now();\n try{\n  if(qaMode==='audit'){\n   const a=qaBaseMesh(vertices,faces),b=qaMeshFast(vertices,faces);\n   if(a.vertices!==b.vertices||a.faces!==b.faces||a.normals.length!==b.normals.length)throw Error('normal input mismatch');\n   for(let i=0;i<a.normals.length;i++)qaSame(a.normals[i],b.normals[i],'normal '+i);\n   qaGeometry.meshCalls++;qaGeometry.normalVertices+=a.normals.length;qaGeometry.faces+=faces.length/3;\n   return b\n  }\n  return qaMode==='fast'?qaMeshFast(vertices,faces):qaBaseMesh(vertices,faces)\n }finally{qaStat('mesh',t)}\n};\ngpu=function(m){\n const t=performance.now();\n try{\n  if(qaMode==='audit'){\n   for(const a of [m.vertices,m.normals]){\n    const b=new Float32Array(a.flat()),c=qaPack(a);\n    qaSame(new Uint32Array(b.buffer),new Uint32Array(c.buffer),'Float32 bit pattern');qaGeometry.packedFloats+=b.length\n   }\n   qaGeometry.gpuCalls++;return qaGPUFast(m)\n  }\n  return qaMode==='fast'?qaGPUFast(m):qaBaseGPU(m)\n }finally{qaStat('gpu',t)}\n};\ncompute=qaTimed('compute',compute);makeRealPose=qaTimed('makeRealPose',makeRealPose);updateRealMuscles=qaTimed('updateRealMuscles',updateRealMuscles);updateScapularMuscles=qaTimed('updateScapularMuscles',updateScapularMuscles);makeHandPose=qaTimed('makeHandPose',makeHandPose);gdynamic=qaTimed('gdynamic',gdynamic);update=qaTimed('update',update);drawScene=qaTimed('drawScene',drawScene);drawArm=qaTimed('drawArm',drawArm);v73DrawMuscle=qaTimed('drawMuscle',v73DrawMuscle);\nconst qaOriginalRender=render;\nrender=function(){const t=performance.now();try{return qaOriginalRender()}finally{qaStat('render',t);if(qaFrames)qaFrames.push({elev:settings.elev,plane:settings.plane,moving:v572Moving,dt:performance.now()-t,time:performance.now()})}};\nconst qb64=a=>{const b=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let t='';for(let i=0;i<b.length;i+=16384)t+=String.fromCharCode(...b.subarray(i,i+16384));return btoa(t)};\nfunction qaSetPose(p){v56ChooseSide(p.side||'left');for(const [k,v]of Object.entries({elev:p.elev,plane:p.plane??90,axial:p.axial??0,elbow:p.elbow??0,pronation:p.pronation??0,wristFlex:p.wristFlex??0,fingerCurl:p.fingerCurl??0})){const x=$(k);x.step='any';x.value=String(v)}update();v572FlushPose()}\nwindow.__qaCPU={\n enable(){\n  for(const spec of V60_ALL)$(spec.id).checked=true;\n  for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;\n  $('cuffOnly').checked=false;$('v62Mode').value='common';medicalFocus=null;$('cameraAuto').checked=false;$('v572Fit').checked=false;update();request();\n  return {visible:V60_ALL.filter(s=>v58Visible(s)&&highlightAllows(s.id)).map(s=>s.id),torso:v57State.parts.length,software:SOFTWARE}\n },\n mode(m){qaMode=m},\n evaluate(p,m){\n  qaMode=m;qaGeometry={meshCalls:0,normalVertices:0,faces:0,gpuCalls:0,packedFloats:0};qaProfile={};const t=performance.now();qaSetPose(p);const ms=performance.now()-t,profile=qaProfile;qaProfile=null;\n  return {mode:m,pose:v56ReadPose(),passed:true,ms,profile,geometry:qaGeometry,diagnostics:JSON.stringify([muscleDiagnostics,v43ForearmDiagnostics,scapularDiagnostics,poseCheck])}\n },\n camera(yaw,zoom,target,pitch=0){state.yaw=yaw*Math.PI/180;state.pitch=pitch;state.zoom=zoom;state.target=target;request()},\n capture(){\n  gl.finish();const t=performance.now();render();gl.finish();const elapsed=performance.now()-t;\n  const w=canvas.width,h=canvas.height,rgba=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,rgba);\n  return {w,h,rgba:qb64(rgba),png:canvas.toDataURL('image/png'),elapsed,glError:gl.getError(),pose:{elev:settings.elev,plane:settings.plane,side:v56Side}}\n },\n prepareGesture(mode){\n  qaMode=mode;$('v572Quality').value='auto';setEdgeWorkspace(true);v56ChooseSide('left');\n  for(const [k,v]of Object.entries({elev:0,plane:90,axial:0,elbow:0,pronation:0,wristFlex:0,fingerCurl:0})){$(k).step='any';$(k).value=String(v)}\n  $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;$('directJointChoice').value='auto';if(!grabMode)$('grabModeToggle').click();\n  v572Moving=false;v572Pending=false;update();state.yaw=2.4504422698000385;state.pitch=.1;state.target=[-.02525276088939632,-1.7834504135985016,-.37325138310752354];state.zoom=7.02;\n  render();gl.finish();const r=canvas.getBoundingClientRect(),x=r.left+241.13467698303992,y=r.top+68,hit=v621Pick(x,y,false);return {x,y,rect:[r.left,r.top,r.width,r.height],hit}\n },\n motionStart(){qaFrames=[];qaProfile={}},\n motionState(){return {elev:settings.elev,requested:+$('elev').value,plane:settings.plane,moving:v572Moving,field:directDrag?.field||null,side:v56Side}},\n motionFinish(){const frames=qaFrames,profile=qaProfile;qaFrames=null;qaProfile=null;return {frames,profile}}\n};".replace('__GPU_FAST__',fastGPU);
const close=original.lastIndexOf('})();');assert(close>0);const diagnostic=original.slice(0,close)+HOOK+'\n'+original.slice(close);
const types={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{
 const url=new URL(req.url,'http://localhost');
 if(url.pathname==='/__qa-exact-cpu.html'){res.writeHead(200,{'Content-Type':'text/html; charset=utf-8'});return res.end(diagnostic)}
 const f=path.resolve(ROOT,'.'+decodeURIComponent(url.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}
 res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)
});
const report={scope:'Actual ordinary WebKit stock-body exact CPU normal/packing rewrite experiment. No source coordinate, normal, triangle order, materials or normal application source are intended to change. Final same pixels required. No adoption/physical device proof. Not physical device, clinical, full-body refitted or release approval.',sources:[],frames:[],cull:[],atlasFallback:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
const rgbDiff=(a,b)=>{assert.equal(a.length,b.length);let pixels=0,over8=0,over16=0,maximum=0;for(let i=0;i<a.length;i+=4){let m=0;for(let k=0;k<3;k++)m=Math.max(m,Math.abs(a[i+k]-b[i+k]));pixels+=m>0;over8+=m>8;over16+=m>16;maximum=Math.max(maximum,m)}return {pixels,over8,over16,maximum,total:a.length/4,exact:pixels===0}};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();
 page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();
 await page.route('**/*.stl',async route=>{
  const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);
  try{
   let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
    if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);const a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());
    b=await fallback.get(name)
   }
   assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));
   if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));
   await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})
  }catch(e){report.errors.push(String(e));await route.abort()}
 });
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-exact-cpu.html',{waitUntil:'domcontentloaded',timeout:120000});
 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qaCPU,{},{timeout:100000});try{await ready()}catch(e){report.startupRetry={reason:String(e),state:await page.evaluate(()=>({loading:document.querySelector('#v63Loading')?.hidden,real:window.__labMuscles?.()?.realReady,loaded:window.__labDeepMuscles?.()?.loaded,qa:!!window.__qaCPU}))};save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}
 report.enabled=await page.evaluate(()=>__qaCPU.enable());assert.equal(report.enabled.visible.length,17);assert.equal(report.enabled.torso,79);assert.equal(report.enabled.software,false);save();





 report.static=[];report.motion=[];report.cpu=[];
 const poses=[{elev:0,plane:90},{elev:45,plane:0,elbow:60,pronation:25},{elev:90,plane:90,axial:20,elbow:95,pronation:-30},{elev:135,plane:45,axial:30,elbow:30,wristFlex:20,fingerCurl:40},{elev:180,plane:90,elbow:0},{elev:60,plane:-45,side:'right',elbow:100,pronation:80}];
 const shot=async()=>{const q=await page.evaluate(()=>__qaCPU.capture()),raw=Buffer.from(q.rgba,'base64'),png=Buffer.from(q.png.split(',')[1],'base64');delete q.rgba;delete q.png;assert.equal(q.glError,0);return {meta:q,raw,png}};
 for(const [i,p] of poses.entries()){
  await page.evaluate(({i})=>__qaCPU.camera([0,90,225,270,315,180][i],i===2?1.8:7,i===2?[-.9,1.75,.1]:[-.025,-1.783,-.373]),{i});
  const a=await page.evaluate(p=>__qaCPU.evaluate(p,'base'),p),x=await shot();
  const b=await page.evaluate(p=>__qaCPU.evaluate(p,'audit'),p),y=await shot();
  const diff=rgbDiff(x.raw,y.raw);const diagnosticsExact=a.diagnostics===b.diagnostics;delete a.diagnostics;delete b.diagnostics;
  const name='pose-'+i;fs.writeFileSync(path.join(OUT,name+'-base.png'),x.png);fs.writeFileSync(path.join(OUT,name+'-fast.png'),y.png);
  report.static.push({i,p,base:a,audit:b,diff,diagnosticsExact,baseSHA:H(x.png),candidateSHA:H(y.png)});save();
  assert(diff.exact&&diagnosticsExact&&b.geometry.meshCalls>0&&b.geometry.gpuCalls>0,'exact geometry/pixels/diagnostics gate');
 }
 report.staticExact=true;save();
 // A/B/B/A, same six target poses, reverse direction alternating to avoid warmup bias.
 for(const [i,mode] of ['base','fast','fast','base'].entries()){
  const a=[];
  for(const p of poses){const x=await page.evaluate(({p,mode})=>__qaCPU.evaluate(p,mode),{p,mode});delete x.diagnostics;a.push(x)}
  report.cpu.push({i,mode,poses:a});save()
 }
 let expected;const trials=['base','fast','fast','base'];
 for(const [i,mode]of trials.entries()){
   const p=await page.evaluate(mode=>__qaCPU.prepareGesture(mode),mode);assert.equal(p.hit?.field,'elev');assert.equal(p.hit?.side,'left');
   await page.evaluate(()=>__qaCPU.motionStart());const t=Date.now();await page.mouse.move(p.x,p.y);await page.mouse.down();const steps=[];
   for(let k=1;k<=8;k++){await page.mouse.move(p.x,p.y-63*k/8);steps.push(await page.evaluate(()=>__qaCPU.motionState()))}
   const release=Date.now();await page.mouse.up();await page.waitForFunction(()=>{const s=__qaCPU.motionState();return !s.moving&&s.elev===180&&s.requested===180},{},{timeout:40000});const end=Date.now();const run=await page.evaluate(()=>__qaCPU.motionFinish());const final=await shot();if(!expected)expected=final.raw;
   const pngFile='gesture-'+i+'-'+mode+'-final.png';fs.writeFileSync(path.join(OUT,pngFile),final.png);const moving=run.frames.filter(f=>f.moving),distinct=new Set(moving.map(f=>f.elev)).size,diff=rgbDiff(expected,final.raw);
   report.motion.push({i,mode,prepare:p,steps,frames:run.frames,profile:run.profile,elapsedMs:end-t,settleMs:end-release,movingFrames:moving.length,distinctMovingAngles:distinct,final:{...final.meta,png:pngFile,pngSHA:H(final.png)},diff});save();assert(diff.exact,'final motion pixels mismatch');
 }
 report.complete=report.errors.length===0&&report.static.length===6&&report.cpu.length===4&&report.motion.length===4;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
