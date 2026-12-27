/** Research-only ordinary WebKit visual/renderer comparison of pinned
 * source-relative charts. No application source, site or publication changes.
 * All candidate coordinates reconstructed from actual browser F32 stock and
 * exact saved bit-deltas; reject on any source/candidate hash mismatch.
 */
import fs from 'node:fs';
import path from 'node:path';
import http from 'node:http';
import crypto from 'node:crypto';
import zlib from 'node:zlib';
import assert from 'node:assert/strict';
import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-adaptive-motion-0200'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');
fs.mkdirSync(OUT,{recursive:true});
const J=p=>JSON.parse(fs.readFileSync(path.join(ROOT,p),'utf8')),H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const lat=J('research/v077-20261228-0000-two-degree-pruned-qualified-portable.json'),delt=J('research/v077-20261228-0000-deltmid-local90-one-interval-qualified.json'),winding=J('research/v077-20261228-0000-rigid-winding-diagnostic.json');
assert(lat.allRelativeModeledPassing&&Object.values(delt.flags).every(Boolean));
const original=fs.readFileSync(path.join(ROOT,'index.html'),'utf8');assert.equal(G(Buffer.from(original)),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const allowed=Object.fromEntries(winding.rows.filter(r=>r.culllable).map(r=>[r.id,r.triangles]));
const atlasExpected=new Map();
for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const HOOK=String.raw`
// Research diagnostic only, ordinary application draw path otherwise unchanged.
const qaOriginalMuscle=v73DrawMuscle,qaOriginalDraw=drawPart,qaEligible=new WeakMap(),qaAllowed=__ALLOW__;
let qaSelected=new Set(Object.keys(qaAllowed)),qaMotionStats=null,qaScale=.85;const qaOriginalRender=render,qaOriginalScale=v572RenderScale;v572RenderScale=function(){const r=qaOriginalScale();return v572Moving&&$('v572Quality').value==='auto'?Math.min(r,qaScale):r};render=function(){const t=performance.now();try{return qaOriginalRender()}finally{if(qaMotionStats)qaMotionStats.push({elev:settings.elev,plane:settings.plane,moving:v572Moving,dt:performance.now()-t,w:canvas.width,h:canvas.height,time:performance.now()})}};
let qaGeom=null,qaSpec=null,qaAngle=null,qaTrial='normal',qaCount=0,qaCull=false,qaCullDraws=0,qaCullTriangles=0,qaFullColors=true;
const qb64=a=>{const b=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let t='';for(let i=0;i<b.length;i+=16384)t+=String.fromCharCode(...b.subarray(i,i+16384));return btoa(t)};
function qaDepthOK(g,q,p){
 const a=mm(pv,mat4(q,p)),[lo,hi]=g.box;
 for(const x of [lo[0],hi[0]])for(const y of [lo[1],hi[1]])for(const z of [lo[2],hi[2]]){
  const cz=a[2]*x+a[6]*y+a[10]*z+a[14],cw=a[3]*x+a[7]*y+a[11]*z+a[15];
  if(!Number.isFinite(cz)||!Number.isFinite(cw)||cw<=0||cz<-.9999*cw||cz>.9999*cw)return false;
 }return true
}
drawPart=function(g,q,p,color,alpha,kind,skin=null){
 if(!g)return qaOriginalDraw(g,q,p,color,alpha,kind,skin);
 if(qaCull&&!SOFTWARE&&kind===0&&alpha===1&&!skin&&!v56DrawMirror&&qaEligible.has(g)&&qaSelected.has(qaEligible.get(g))&&qaDepthOK(g,q,p)){
  qaCullDraws++;qaCullTriangles+=g.count/3;gl.frontFace(gl.CCW);gl.cullFace(gl.BACK);gl.enable(gl.CULL_FACE);
  try{return qaOriginalDraw(g,q,p,color,alpha,kind,skin)}finally{gl.disable(gl.CULL_FACE)}
 }
 return qaOriginalDraw(g,q,p,color,alpha,kind,skin)
};
v73DrawMuscle=function(spec,m){
 if(qaTrial!=='normal'&&spec.id===qaSpec&&v56DrawMirror&&settings.elev===qaAngle&&qaGeom){
  gl.useProgram(program);qaCount++;const color=qaFullColors?highlightColor(spec.id,[.67,.26,.30]):[.23,.49,.81];drawPart(qaGeom,ID,OR,color,1,1);return true
 }
 return qaOriginalMuscle(spec,m)
};
window.__qaMidnight={
 enable(){
  for(const spec of V60_ALL)$(spec.id).checked=true;
  for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('v62Mode').value='common';medicalFocus=null;$('cameraAuto').checked=false;$('v572Fit').checked=false;
  update();request();for(const p of v57State.parts)if(qaAllowed[p.id]===p.g.count/3)qaEligible.set(p.g,p.id);
  return {visible:V60_ALL.filter(s=>v58Visible(s)&&highlightAllows(s.id)).map(s=>s.id),torso:v57State.parts.length,eligible:v57State.parts.filter(p=>qaEligible.has(p.g)).map(p=>({id:p.id,triangles:p.g.count/3})),mismatch:v57State.parts.filter(p=>qaAllowed[p.id]&&qaAllowed[p.id]!==p.g.count/3).map(p=>p.id),software:SOFTWARE};
 },
 pose(e,plane=90){
  qaCull=false;qaTrial='normal';v56ChooseSide('left');for(const [k,v]of Object.entries({elev:e,plane,axial:0,elbow:0,pronation:0})){const x=$(k);x.step='any';x.value=String(v)}update();v572FlushPose();return {angle:settings.elev,plane:settings.plane,side:v56Side,scale:atlasScale,bones:Object.fromEntries(['clavicle','scapula','humerus'].map(k=>[k,v58Anchor(k)]))}
 },
 export(id,source=false){
  const spec=V60_ALL.find(x=>x.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,v56Side),B=f.binding,p=MuscleDeformation.deform(f);
  return {id,positions:qb64(p),...(source?{rest:qb64(B.rest),faces:qb64(B.faces),weights:qb64(B.weights),lane:qb64(B.lane),material:qb64(B.material)}:{})}
 },
 camera(yaw,zoom=1.9,target=[-.9053688,1.0096252,.19512658],pitch=0){
  state.yaw=yaw*Math.PI/180;state.pitch=pitch;state.zoom=zoom;state.target=target;request()
 },
 load(id,e,b64,trial,fullColors=true){
  const b=atob(b64),raw=new Uint8Array(b.length);for(let i=0;i<b.length;i++)raw[i]=b.charCodeAt(i);
  const v=new Float32Array(raw.buffer),m=v58Meshes.get(id).common;
  if(v.length!==m.rest.length)throw Error('size mismatch');if(qaGeom)for(const k of ['vbo','nbo','ibo'])gl.deleteBuffer(qaGeom[k]);
  const p=[];for(let i=0;i<v.length;i+=3)p.push([v[i],v[i+1],v[i+2]]);
  qaGeom=gpu(mesh(p,Array.from(m.faces)));qaSpec=id;qaAngle=e;qaTrial=trial;qaFullColors=fullColors;qaCull=false;request();
  return {vertices:p.length,bytes:raw.length}
 },
 normal(cull=false){qaTrial='normal';qaCull=cull;request()},
 select(ids){qaSelected=new Set(ids);request()},
 prepareGesture(scale,ids){
  qaTrial='normal';qaCull=false;qaScale=scale;qaSelected=new Set(ids);$('v572Quality').value='auto';
  setEdgeWorkspace(true);v56ChooseSide('left');for(const [k,v]of Object.entries({elev:0,plane:90,axial:0,elbow:0,pronation:0})){$(k).step='any';$(k).value=String(v)}
  $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;$('directJointChoice').value='auto';if(!grabMode)$('grabModeToggle').click();
  v572Moving=false;v572Pending=false;update();state.yaw=2.4504422698000385;state.pitch=.1;state.target=[-.02525276088939632,-1.7834504135985016,-.37325138310752354];state.zoom=7.02;
  render();gl.finish();const r=canvas.getBoundingClientRect(),x=r.left+241.13467698303992,y=r.top+68,hit=v621Pick(x,y,false);return {x,y,rect:[r.left,r.top,r.width,r.height],hit}
 },
 motionStart(){qaMotionStats=[]},
 motionState(){return {elev:settings.elev,requested:+$('elev').value,plane:settings.plane,moving:v572Moving,field:directDrag?.field||null,side:v56Side}},
 motionFinish(){const r=qaMotionStats;qaMotionStats=null;return r},

 capture(){
  qaCount=0;qaCullDraws=0;qaCullTriangles=0;gl.finish();const t=performance.now();render();gl.finish();const elapsed=performance.now()-t;
  const w=canvas.width,h=canvas.height,rgba=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,rgba);
  return {w,h,rgba:qb64(rgba),png:canvas.toDataURL('image/png'),elapsed,glError:gl.getError(),count:qaCount,cullDraws:qaCullDraws,cullTriangles:qaCullTriangles,pose:{elev:settings.elev,plane:settings.plane,side:v56Side},camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target},visible:V60_ALL.filter(s=>v58Visible(s)&&highlightAllows(s.id)).length,torso:v57State.parts.length,pv:Array.from(pv)}
 }
};
`.replace('__ALLOW__',JSON.stringify(allowed));
const close=original.lastIndexOf('})();');assert(close>0);const diagnostic=original.slice(0,close)+HOOK+'\n'+original.slice(close);
const types={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{
 const url=new URL(req.url,'http://localhost');
 if(url.pathname==='/__qa-midnight.html'){res.writeHead(200,{'Content-Type':'text/html; charset=utf-8'});return res.end(diagnostic)}
 const f=path.resolve(ROOT,'.'+decodeURIComponent(url.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}
 res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)
});
const report={scope:'Actual headless WebKit six full-body ordinary stock pointer gestures at moving framebuffer ceilings .85, .6, .45. Final normal-resolution frame and all bones/muscles remain original. No adoption/physical device proof. Not physical device, clinical, full-body refitted or release approval.',sources:[],frames:[],cull:[],atlasFallback:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
const rgbDiff=(a,b)=>{assert.equal(a.length,b.length);let pixels=0,over8=0,over16=0,maximum=0;for(let i=0;i<a.length;i+=4){let m=0;for(let k=0;k<3;k++)m=Math.max(m,Math.abs(a[i+k]-b[i+k]));pixels+=m>0;over8+=m>8;over16+=m>16;maximum=Math.max(maximum,m)}return {pixels,over8,over16,maximum,total:a.length/4,exact:pixels===0}};
const reconstruct=(stock,row)=>{
 const buf=Buffer.from(stock,'base64');assert.equal(H(buf),row.stockSHA);
 const out=Buffer.from(buf),delta=zlib.inflateSync(Buffer.from(row.data,'base64'));assert.equal(delta.length%16,0);
 for(let i=0;i<delta.length;i+=16){const v=delta.readUInt32LE(i);assert(v*12+12<=out.length);delta.copy(out,v*12,i+4,i+16)}
 assert.equal(H(out),row.candidateSHA);return out;
};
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
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-midnight.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qaMidnight,{},{timeout:420000});
 report.enabled=await page.evaluate(()=>__qaMidnight.enable());assert.equal(report.enabled.visible.length,17);assert.equal(report.enabled.torso,79);assert.equal(report.enabled.software,false);assert.deepEqual(report.enabled.mismatch,[]);save();


 report.motion=[];let expected;
 const shot=async()=>{const q=await page.evaluate(()=>__qaMidnight.capture()),raw=Buffer.from(q.rgba,'base64'),png=Buffer.from(q.png.split(',')[1],'base64');delete q.rgba;delete q.png;assert.equal(q.glError,0);return {meta:q,raw,png}};
 for(const [i,scale]of [.85,.6,.45,.45,.6,.85].entries()){
   const p=await page.evaluate(scale=>__qaMidnight.prepareGesture(scale,[]),scale);assert.equal(p.hit?.field,'elev');assert.equal(p.hit?.side,'left');
   await page.evaluate(()=>__qaMidnight.motionStart());const t=Date.now();await page.mouse.move(p.x,p.y);await page.mouse.down();const steps=[];
   for(let k=1;k<=8;k++){await page.mouse.move(p.x,p.y-63*k/8);steps.push(await page.evaluate(()=>__qaMidnight.motionState()))}
   const release=Date.now();await page.mouse.up();await page.waitForFunction(()=>{const s=__qaMidnight.motionState();return !s.moving&&s.elev===180&&s.requested===180},{},{timeout:40000});const end=Date.now();const frames=await page.evaluate(()=>__qaMidnight.motionFinish());const final=await shot();if(!expected)expected=final.raw;
   const pngFile='trial-'+i+'-scale-'+scale+'-final.png';fs.writeFileSync(path.join(OUT,pngFile),final.png);const moving=frames.filter(f=>f.moving),distinct=new Set(moving.map(f=>f.elev)).size,exact=rgbDiff(expected,final.raw);
   report.motion.push({i,scale,prepare:p,steps,frames,elapsedMs:end-t,settleMs:end-release,movingFrames:moving.length,distinctMovingAngles:distinct,final:{...final.meta,png:pngFile,pngSHA:H(final.png)},diff:exact});save();
   console.log('V077_ADAPTIVE_MOTION '+JSON.stringify({i,scale,elapsedMs:end-t,settleMs:end-release,frames:frames.length,distinctMovingAngles:distinct,diff:exact}));
 }
 report.complete=report.errors.length===0&&report.motion.length===6;save();console.log('V077_ADAPTIVE_MOTION_DONE '+JSON.stringify({motion:report.motion.map(x=>({scale:x.scale,elapsedMs:x.elapsedMs,settleMs:x.settleMs,diff:x.diff,distinctMovingAngles:x.distinctMovingAngles})),errors:report.errors,complete:report.complete}));assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
