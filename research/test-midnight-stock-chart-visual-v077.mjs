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
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-midnight-visual'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');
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
const qaOriginalMuscle=v73DrawMuscle,qaOriginalDraw=drawPart,qaEligible=new WeakSet(),qaAllowed=__ALLOW__;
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
 if(qaCull&&!SOFTWARE&&kind===0&&alpha===1&&!skin&&!v56DrawMirror&&qaEligible.has(g)&&qaDepthOK(g,q,p)){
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
  update();request();for(const p of v57State.parts)if(qaAllowed[p.id]===p.g.count/3)qaEligible.add(p.g);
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
const report={scope:'Actual ordinary source rendering on independent headless WebKit, same body and original app path. CPU stock and candidate use identical geometry rendering; separate normal GPU comparison. Not physical device, clinical, full-body refitted or release approval.',sources:[],frames:[],cull:[],atlasFallback:[],errors:[],releaseReady:false};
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
 const plans=[...([80.5,81,81.5,82,82.5].map(angle=>({id:'v59Lat',angle,row:lat.rows.find(x=>x.angle===angle),source:lat.sourceHashes.find(x=>x.angle===angle),views:angle===81.5?[315,270]:[315]}))),...delt.rows.map(row=>({id:'v60DeltMid',angle:row.angle,row,source:delt.source.find(x=>x.angle===row.angle),views:row.angle===90?[225,270,315]:[225]}))];
 for(const p of plans){
  assert(p.row&&p.source);const pose=await page.evaluate(e=>__qaMidnight.pose(e),p.angle);assert.equal(pose.angle,p.angle);
  const stock={};for(const id of report.enabled.visible){const q=await page.evaluate(id=>__qaMidnight.export(id),id);stock[id]=q.positions;assert.equal(H(Buffer.from(q.positions,'base64')),p.source.files[id],'source hash mismatch '+p.angle+' '+id)}
  const cand=reconstruct(stock[p.id],p.row);
  report.sources.push({id:p.id,angle:p.angle,pose,hashes:p.source.files,candidateSHA:H(cand),validatedStockArrays:17});save();
  for(const yaw of p.views){
   await page.evaluate(y=>__qaMidnight.camera(y),yaw);
   const capture=async(label)=>{
    const q=await page.evaluate(()=>__qaMidnight.capture()),rgba=Buffer.from(q.rgba,'base64'),png=Buffer.from(q.png.split(',')[1],'base64');delete q.rgba;delete q.png;
    assert.equal(q.glError,0);assert.equal(q.visible,17);assert.equal(q.torso,79);assert.equal(q.pose.elev,p.angle);assert.equal(rgba.length,q.w*q.h*4);
    const filename=p.id+'-'+p.angle+'-yaw'+yaw+'-'+label+'.png';fs.writeFileSync(path.join(OUT,filename),png);return {meta:{...q,png:filename,pngSHA:H(png),rawSHA:H(rgba)},rgba}
   };
   await page.evaluate(()=>__qaMidnight.normal(false));const normal=await capture('normal');
   await page.evaluate(({id,e,b})=>__qaMidnight.load(id,e,b,'stock'),{id:p.id,e:p.angle,b:stock[p.id]});const a=await capture('stock');
   await page.evaluate(({id,e,b})=>__qaMidnight.load(id,e,b,'candidate'),{id:p.id,e:p.angle,b:cand.toString('base64')});const b=await capture('candidate');
   assert(a.meta.count>0&&b.meta.count===a.meta.count);assert.deepEqual(a.meta.pose,b.meta.pose);assert.deepEqual(a.meta.camera,b.meta.camera);assert.deepEqual(a.meta.pv,b.meta.pv);
   const diff=rgbDiff(a.rgba,b.rgba);if(p.row.stockSHA===p.row.candidateSHA)assert(diff.exact,'zero correction must match stock screen');
   report.frames.push({id:p.id,angle:p.angle,yaw,normal:normal.meta,stock:a.meta,candidate:b.meta,normalVsStock:rgbDiff(normal.rgba,a.rgba),candidateVsStock:diff});save();
   console.log('V077_MIDNIGHT_VISUAL '+JSON.stringify({id:p.id,angle:p.angle,yaw,normalVsStock:rgbDiff(normal.rgba,a.rgba),candidateVsStock:diff}));
  }
 }
 // Actual same-model render A/B (separate from shape candidate). No speed
 // acceptance from static GPU timings; only exact screen and observed times.
 for(const [angle,yaw,zoom,target] of [[0,0,7,[-.025,-1.783,-.373]],[45,90,7,[-.025,-1.783,-.373]],[90,225,2,[-.905,1.009,.195]],[90,270,2,[-.905,1.009,.195]]]){
  await page.evaluate(({e,y,z,t})=>{__qaMidnight.pose(e);__qaMidnight.camera(y,z,t)}, {e:angle,y:yaw,z:zoom,t:target});
  let ref;
  for(const mode of [false,true,true,false]){
   await page.evaluate(m=>__qaMidnight.normal(m),mode);const q=await page.evaluate(()=>__qaMidnight.capture());assert.equal(q.glError,0);const b=Buffer.from(q.rgba,'base64');delete q.rgba;delete q.png;if(!ref)ref=b;
   report.cull.push({angle,yaw,mode,...q,diff:rgbDiff(ref,b)});save()
  }
 }
 report.complete=report.sources.length===plans.length&&report.errors.length===0;
 report.cullAllPixelExact=report.cull.filter(x=>x.mode).every(x=>x.diff.exact);
 save();console.log('V077_MIDNIGHT_DONE '+JSON.stringify({sources:report.sources.length,frames:report.frames.length,cullAllPixelExact:report.cullAllPixelExact,errors:report.errors,complete:report.complete}));assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
