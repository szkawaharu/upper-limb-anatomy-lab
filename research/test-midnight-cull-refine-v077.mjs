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
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-midnight-cull-refine'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');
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
let qaSelected=new Set(Object.keys(qaAllowed)),qaMotionStats=null;const qaOriginalRender=render;render=function(){const t=performance.now();try{return qaOriginalRender()}finally{if(qaMotionStats)qaMotionStats.push({elev:settings.elev,plane:settings.plane,moving:v572Moving,dt:performance.now()-t})}};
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
 prepareGesture(cull,ids){
  qaTrial='normal';qaCull=cull;qaSelected=new Set(ids);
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

 const all=report.enabled.eligible.map(x=>x.id);assert.equal(all.length,71);
 report.search=[];report.confirm=[];report.motion=[];report.shoulder=[];
 const views=[[0,0,7,[-.025,-1.783,-.373]],[45,90,7,[-.025,-1.783,-.373]],[90,225,2,[-.905,1.009,.195]],[90,270,2,[-.905,1.009,.195]],[90,225,1.15,[-.9,1.75,.1]],[90,270,1.15,[-.9,1.75,.1]],[135,315,3,[-.7,1.2,.1]]];
 const shot=async()=>{
  const q=await page.evaluate(()=>__qaMidnight.capture()),b=Buffer.from(q.rgba,'base64');delete q.rgba;delete q.png;assert.equal(q.glError,0);return {meta:q,raw:b}
 };
 const setView=async(v)=>{await page.evaluate(({e,y,z,t})=>{__qaMidnight.pose(e);__qaMidnight.camera(y,z,t);__qaMidnight.normal(false)},{e:v[0],y:v[1],z:v[2],t:v[3]})};
 let safe=all.slice();const excluded=new Set();
 for(const v of views.slice(0,4)){
  await setView(v);const base=await shot();
  const test=async(ids)=>{
   await page.evaluate(ids=>{__qaMidnight.select(ids);__qaMidnight.normal(true)},ids);const x=await shot(),d=rgbDiff(base.raw,x.raw);report.search.push({view:v,ids,diff:d,elapsed:x.meta.elapsed,cullTriangles:x.meta.cullTriangles});save();return d.exact
  };
  async function split(ids){if(!ids.length)return;if(await test(ids))return;if(ids.length===1){excluded.add(ids[0]);return}const m=Math.floor(ids.length/2);await split(ids.slice(0,m));await split(ids.slice(m))}
  await split(safe);safe=safe.filter(id=>!excluded.has(id));
  // Verify safe combination; if interactions produce a residual, split again
  // with the exact same base, then require exact confirmation separately.
  if(safe.length&&!(await test(safe)))await split(safe);
  safe=safe.filter(id=>!excluded.has(id));
  console.log('V077_CULL_SEARCH '+JSON.stringify({view:v,excluded:[...excluded],safe:safe.length}));
 }
 // Confirm selected subset over seven matched static pose/view combinations
 // including close shoulder and above-head. Never claim untested views.
 for(const v of views){
  await setView(v);const base=await shot();
  for(const mode of [false,true,true,false]){
   await page.evaluate(({m,ids})=>{__qaMidnight.select(ids);__qaMidnight.normal(m)},{m:mode,ids:safe});
   const x=await shot();report.confirm.push({view:v,mode,elapsed:x.meta.elapsed,cullDraws:x.meta.cullDraws,cullTriangles:x.meta.cullTriangles,diff:rgbDiff(base.raw,x.raw)});save()
  }
 }
 report.safeIds=safe;report.excluded=[...excluded];report.confirmExact=report.confirm.every(x=>x.diff.exact);save();
 console.log('V077_CULL_CONFIRM '+JSON.stringify({safe:safe.length,excluded:report.excluded,exact:report.confirmExact,rows:report.confirm.map(x=>({view:x.view,mode:x.mode,elapsed:x.elapsed,diff:x.diff,cullTriangles:x.cullTriangles}))}));
 if(report.confirmExact&&safe.length>0){
  try{let expected;
  for(const [i,mode]of [false,true,true,false].entries()){
   const p=await page.evaluate(({mode,ids})=>__qaMidnight.prepareGesture(mode,ids),{mode,ids:safe});
   if(p.hit?.field!=='elev'||p.hit?.side!=='left'){report.motion.push({i,mode,blocked:true,prepare:p});break}
   await page.evaluate(()=>__qaMidnight.motionStart());const t=Date.now();await page.mouse.move(p.x,p.y);await page.mouse.down();const steps=[];
   for(let k=1;k<=8;k++){await page.mouse.move(p.x,p.y-63*k/8);steps.push(await page.evaluate(()=>__qaMidnight.motionState()))}
   const release=Date.now();await page.mouse.up();await page.waitForFunction(()=>{const s=__qaMidnight.motionState();return !s.moving&&s.elev===180&&s.requested===180},{},{timeout:40000});const end=Date.now();const frames=await page.evaluate(()=>__qaMidnight.motionFinish());const final=await shot();if(!expected)expected=final.raw;
   report.motion.push({i,mode,prepare:p,steps,frames,elapsedMs:end-t,settleMs:end-release,final:final.meta,diff:rgbDiff(expected,final.raw)});save();console.log('V077_CULL_MOTION '+JSON.stringify({i,mode,elapsedMs:end-t,settleMs:end-release,frames:frames.length,diff:rgbDiff(expected,final.raw)}))
  }
  }catch(e){report.motionError=String(e);save();console.log('V077_CULL_MOTION_BLOCKED '+String(e));}
 }
 // Shoulder-centered visual comparison of separate middle-deltoid source
 // candidate, instead of torso crop. Exact 17 source array identities.
 const row=delt.rows.at(-1),source=delt.source.at(-1),angle=row.angle,pose=await page.evaluate(e=>__qaMidnight.pose(e),angle),stock={};
 for(const id of report.enabled.visible){const q=await page.evaluate(id=>__qaMidnight.export(id),id);stock[id]=q.positions;assert.equal(H(Buffer.from(q.positions,'base64')),source.files[id])}
 const cand=reconstruct(stock.v60DeltMid,row);for(const yaw of [225,270,315]){
  await page.evaluate(y=>__qaMidnight.camera(y,1.15,[-.9,1.75,.1]),yaw);
  const take=async(label)=>{const q=await page.evaluate(()=>__qaMidnight.capture()),rgba=Buffer.from(q.rgba,'base64'),png=Buffer.from(q.png.split(',')[1],'base64');delete q.rgba;delete q.png;assert.equal(q.glError,0);const filename='mid-90-shoulder-'+yaw+'-'+label+'.png';fs.writeFileSync(path.join(OUT,filename),png);return {raw:rgba,meta:{...q,png:filename,sha:H(png)}}};
  await page.evaluate(()=>__qaMidnight.normal(false));const normal=await take('normal');
  await page.evaluate(b=>__qaMidnight.load('v60DeltMid',90,b,'stock',false),stock.v60DeltMid);const a=await take('stock');
  await page.evaluate(b=>__qaMidnight.load('v60DeltMid',90,b,'candidate',false),cand.toString('base64'));const b=await take('candidate');assert(a.meta.count>0&&a.meta.count===b.meta.count);assert.deepEqual(a.meta.camera,b.meta.camera);
  report.shoulder.push({yaw,pose,normal:normal.meta,stock:a.meta,candidate:b.meta,diff:rgbDiff(a.raw,b.raw)});save()
 }
 report.complete=report.errors.length===0&&report.shoulder.length===3;
 save();console.log('V077_CULL_REFINE_DONE '+JSON.stringify({safe:safe.length,excluded:report.excluded,staticExact:report.confirmExact,motion:report.motion.map(x=>({mode:x.mode,blocked:x.blocked,elapsedMs:x.elapsedMs,diff:x.diff,frames:x.frames?.length})),shoulder:report.shoulder.map(x=>({yaw:x.yaw,diff:x.diff})),errors:report.errors,complete:report.complete}));assert(report.complete);

}finally{save();if(browser)await browser.close();server.close()}
