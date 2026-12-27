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
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-rigid-batch-lod-0230b'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');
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

let qaProfile=null,qaBatchMode=false,qaDrawing=false,qaBatchCache=new Map(),qaBatchInfo=[];
const qaStats=(name,t)=>{if(!qaProfile)return;const q=qaProfile[name]||(qaProfile[name]={calls:0,ms:0,max:0});const d=performance.now()-t;q.calls++;q.ms+=d;q.max=Math.max(q.max,d)};
const qaTimed=(name,fn)=>function(...args){if(!qaProfile)return fn.apply(this,args);const t=performance.now();try{return fn.apply(this,args)}finally{qaStats(name,t)}};
compute=qaTimed('compute',compute);makeRealPose=qaTimed('makeRealPose',makeRealPose);updateRealMuscles=qaTimed('updateRealMuscles',updateRealMuscles);updateScapularMuscles=qaTimed('updateScapularMuscles',updateScapularMuscles);makeHandPose=qaTimed('makeHandPose',makeHandPose);
gdynamic=qaTimed('gdynamic',gdynamic);gpu=qaTimed('gpu',gpu);update=qaTimed('update',update);
v56RefreshOther=qaTimed('refreshOther',v56RefreshOther);drawArm=qaTimed('drawArm',drawArm);v73DrawMuscle=qaTimed('drawMuscle',v73DrawMuscle);v73MuscleState=qaTimed('muscleState',v73MuscleState);drawPart=qaTimed('drawPart',drawPart);v73DrawHead=qaTimed('drawHead',v73DrawHead);
const qaVisibleTorso=v57VisibleTorso,qaOriginalScene=drawScene;
function qaPartKey(parts){return parts.map(p=>p.id).join('|')}
function qaFixed(p){return v73TorsoPose(p.id)===null&&window.__qaCapturedTorso?.has(p.id)&&p.color?.length===3}
function qaBuildBatches(parts){
 const key=qaPartKey(parts);if(qaBatchCache.has(key))return qaBatchCache.get(key);
 const out=[],stats=[];let group=[];
 const flush=()=>{
  if(group.length===1){out.push(group[0]);group=[];return}
  if(!group.length)return;
  const vertices=[],normals=[],faces=[];let exactTriangles=0;
  for(const p of group){
   const m=window.__qaCapturedTorso.get(p.id),off=vertices.length;
   if(m.faces.length!==p.g.count||m.vertices.length!==m.normals.length)throw Error('batch source mismatch '+p.id);
   for(let i=0;i<m.vertices.length;i++){vertices.push(m.vertices[i]);normals.push(m.normals[i])}
   for(const i of m.faces){if(i<0||i>=m.vertices.length)throw Error('invalid index');faces.push(off+i)}
   exactTriangles+=p.g.count/3;
  }
  if(faces.length!==exactTriangles*3)throw Error('triangle count mismatch');
  const g=gpu({vertices,normals,faces}),id='qa-rigid-batch-'+qaBatchInfo.length+'-'+out.length;
  out.push({id,g,color:group[0].color});
  stats.push({id,parts:group.map(x=>x.id),triangles:exactTriangles,vertices:vertices.length,gpuBytes:vertices.length*24+faces.length*(g.indexType===gl.UNSIGNED_INT?4:2)});
  group=[];
 };
 for(const p of parts){
  if(!qaFixed(p)){flush();out.push(p);continue}
  if(group.length&&group[0].color.some((v,i)=>v!==p.color[i]))flush();
  group.push(p);
 }
 flush();qaBatchCache.set(key,out);qaBatchInfo.push({key,originalDraws:parts.length,batchDraws:out.length,groups:stats,originalTriangles:parts.reduce((n,p)=>n+p.g.count/3,0),batchTriangles:out.reduce((n,p)=>n+p.g.count/3,0)});return out
}
v57VisibleTorso=function(){const p=qaVisibleTorso();return qaDrawing&&qaBatchMode?(qaBatchCache.get(qaPartKey(p))||p):p};
drawScene=function(){const t=performance.now(),old=qaDrawing;qaDrawing=true;try{return qaOriginalScene()}finally{qaDrawing=old;qaStats('drawScene',t)}};

let qaLodMode=false,qaLodParts=new Map(),qaLodInfo=[];
function qaLodMesh(m,cell){
 const representatives=[],mapping=new Uint32Array(m.vertices.length),grid=new Map();let maxDistance=0;
 for(let i=0;i<m.vertices.length;i++){
  const p=m.vertices[i],key=p.map(x=>Math.floor(x/cell)).join(':');let j=grid.get(key);
  if(j===undefined){j=representatives.length;grid.set(key,j);representatives.push(p)}
  mapping[i]=j;maxDistance=Math.max(maxDistance,len(sub(p,representatives[j])))
 }
 const faces=[],seen=new Set(),edges=new Map();let degenerate=0;
 for(let i=0;i<m.faces.length;i+=3){
  const a=m.faces[i],b=m.faces[i+1],c=m.faces[i+2],A=mapping[a],B=mapping[b],C=mapping[c];
  if(A===B||A===C||B===C){degenerate++;continue}
  const key=[A,B,C].sort((x,y)=>x-y).join(':');if(seen.has(key))return null;seen.add(key);
  const before=cross(sub(m.vertices[b],m.vertices[a]),sub(m.vertices[c],m.vertices[a]));
  const after=cross(sub(representatives[B],representatives[A]),sub(representatives[C],representatives[A]));
  if(len(after)<1e-12||dot(before,after)<=0)return null;
  faces.push(A,B,C);
  for(const [u,v] of [[A,B],[B,C],[C,A]]){
   const key=Math.min(u,v)+':'+Math.max(u,v);const e=edges.get(key)||[0,0];e[0]++;e[1]+=u<v?1:-1;edges.set(key,e)
  }
 }
 if(!faces.length||faces.length>m.faces.length*.85||[...edges.values()].some(x=>x[0]!==2||x[1]!==0))return null;
 const topology=(n,fs)=>{const par=Int32Array.from({length:n},(_,i)=>i),used=new Uint8Array(n);const find=i=>{while(par[i]!==i){par[i]=par[par[i]];i=par[i]}return i};const join=(a,b)=>{const u=find(a),v=find(b);if(u!==v)par[u]=v};for(let i=0;i<fs.length;i+=3){const a=fs[i],b=fs[i+1],c=fs[i+2];used[a]=used[b]=used[c]=1;join(a,b);join(b,c)}const roots=new Set();let count=0;for(let i=0;i<n;i++)if(used[i]){count++;roots.add(find(i))}return {vertices:count,components:roots.size,euler:count-fs.length/6}};
 const oldTopo=topology(m.vertices.length,m.faces),newTopo=topology(representatives.length,faces);if(oldTopo.components!==newTopo.components||oldTopo.euler!==newTopo.euler)return null;
 const out=mesh(representatives,faces);return {data:out,maxDistanceMm:maxDistance/atlasScale,degenerate,triangles:faces.length/3,original:m.faces.length/3,vertices:representatives.length,oldTopo,newTopo}
}
function qaBuildLod(){
 const t=performance.now();let original=0,candidate=0,bytes=0;for(const p of v57State.parts){
  original+=p.g.count/3;
  if(!qaFixed(p)||!p.color||qaAllowed[p.id]!==p.g.count/3){candidate+=p.g.count/3;continue}
  const m=window.__qaCapturedTorso.get(p.id);let out=null;
  for(const mm0 of [.7,.45]){const z=qaLodMesh(m,mm0*atlasScale);if(z&&z.maxDistanceMm<=1.22){out=z;break}}
  if(!out){candidate+=p.g.count/3;continue}
  const g=gpu(out.data);qaLodParts.set(p.id,g);candidate+=out.triangles;bytes+=out.vertices*24+out.triangles*3*(g.indexType===gl.UNSIGNED_INT?4:2);
  qaLodInfo.push({id:p.id,maxDistanceMm:out.maxDistanceMm,originalTriangles:out.original,lodTriangles:out.triangles,collapsedDegenerate:out.degenerate,closedManifold:true,survivingOrientationPreserved:true,oldTopology:out.oldTopo,newTopology:out.newTopo})
 }
 return {buildMs:performance.now()-t,originalTriangles:original,lodTriangles:candidate,gpuBytes:bytes,parts:qaLodInfo}
}
v57VisibleTorso=function(){const p=qaVisibleTorso();if(!qaDrawing)return p;if(qaLodMode&&v572Moving)return p.map(x=>qaLodParts.has(x.id)?{...x,g:qaLodParts.get(x.id)}:x);return qaBatchMode?(qaBatchCache.get(qaPartKey(p))||p):p};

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
 prepareGesture(mode,ids){
  qaTrial='normal';qaCull=false;qaScale=.85;qaBatchMode=mode==='batch';qaLodMode=mode==='lod';qaSelected=new Set(ids);$('v572Quality').value='auto';
  setEdgeWorkspace(true);v56ChooseSide('left');for(const [k,v]of Object.entries({elev:0,plane:90,axial:0,elbow:0,pronation:0})){$(k).step='any';$(k).value=String(v)}
  $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;$('directJointChoice').value='auto';if(!grabMode)$('grabModeToggle').click();
  v572Moving=false;v572Pending=false;update();state.yaw=2.4504422698000385;state.pitch=.1;state.target=[-.02525276088939632,-1.7834504135985016,-.37325138310752354];state.zoom=7.02;
  render();gl.finish();const r=canvas.getBoundingClientRect(),x=r.left+241.13467698303992,y=r.top+68,hit=v621Pick(x,y,false);return {x,y,rect:[r.left,r.top,r.width,r.height],hit}
 },
 prepareBatch(){const t=performance.now(),captured=window.__qaCapturedTorso?.size||0;const original=$('v57TorsoLayer').value;for(const v of ['all','ribs','spine','cartilage']){$('v57TorsoLayer').value=v;qaBuildBatches(qaVisibleTorso())}$('v57TorsoLayer').value=original;request();return {captured,buildMs:performance.now()-t,info:qaBatchInfo}},
 batchMode(enabled){qaBatchMode=enabled;qaLodMode=false;qaCull=false;qaTrial='normal';request()},
 lodSetup(){return qaBuildLod()},
 mode(mode,moving=false){qaBatchMode=mode==='batch';qaLodMode=mode==='lod';qaCull=false;qaTrial='normal';v572Moving=moving;request()},
 layer(v){$('v57TorsoLayer').value=v;$('v57TorsoLayer').dispatchEvent(new Event('change',{bubbles:true}));request()},
 profileStart(){qaProfile={}},
 profileFinish(){const q=qaProfile;qaProfile=null;return q},
 motionStart(){qaMotionStats=[];qaProfile={}},
 motionState(){return {elev:settings.elev,requested:+$('elev').value,plane:settings.plane,moving:v572Moving,field:directDrag?.field||null,side:v56Side}},
 motionFinish(){const r=qaMotionStats,q=qaProfile;qaMotionStats=null;qaProfile=null;return {frames:r,profile:q}},

 capture(){
  qaCount=0;qaCullDraws=0;qaCullTriangles=0;gl.finish();const t=performance.now();render();gl.finish();const elapsed=performance.now()-t;
  const w=canvas.width,h=canvas.height,rgba=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,rgba);
  return {w,h,rgba:qb64(rgba),png:canvas.toDataURL('image/png'),elapsed,glError:gl.getError(),count:qaCount,cullDraws:qaCullDraws,cullTriangles:qaCullTriangles,pose:{elev:settings.elev,plane:settings.plane,side:v56Side},camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target},visible:V60_ALL.filter(s=>v58Visible(s)&&highlightAllows(s.id)).length,torso:v57State.parts.length,pv:Array.from(pv)}
 }
};
`.replace('__ALLOW__',JSON.stringify(allowed));
const parseStart=original.indexOf('function v57ParseSTL('),parseEnd=original.indexOf('async function v57FetchEntry',parseStart);assert(parseStart>0&&parseEnd>parseStart);const parse=original.slice(parseStart,parseEnd);const from='return mesh(vertices,faces);',to='const qaMesh=mesh(vertices,faces);if(V57_MANIFEST.some(e=>e.id===entry.id&&e.file===entry.file)){(window.__qaCapturedTorso??=new Map()).set(entry.id,qaMesh)}return qaMesh;';assert(parse.includes(from));const captured=original.slice(0,parseStart)+parse.replace(from,to)+original.slice(parseEnd);const close=captured.lastIndexOf('})();');assert(close>0);const diagnostic=captured.slice(0,close)+HOOK+'\n'+captured.slice(close);
const types={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{
 const url=new URL(req.url,'http://localhost');
 if(url.pathname==='/__qa-midnight.html'){res.writeHead(200,{'Content-Type':'text/html; charset=utf-8'});return res.end(diagnostic)}
 const f=path.resolve(ROOT,'.'+decodeURIComponent(url.pathname));if(!f.startsWith(ROOT+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);return res.end()}
 res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)
});
const report={scope:'Actual headless WebKit stock-body motion profiling and exact rigid consecutive torso batch experiment. No source coordinate, triangle order, materials or normal application source are changed. Final same pixels required. No adoption/physical device proof. Not physical device, clinical, full-body refitted or release approval.',sources:[],frames:[],cull:[],atlasFallback:[],errors:[],releaseReady:false};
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
 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qaMidnight,{},{timeout:100000});try{await ready()}catch(e){report.startupRetry={reason:String(e),state:await page.evaluate(()=>({loading:document.querySelector('#v63Loading')?.hidden,real:window.__labMuscles?.()?.realReady,loaded:window.__labDeepMuscles?.()?.loaded,qa:!!window.__qaMidnight}))};save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}
 report.enabled=await page.evaluate(()=>__qaMidnight.enable());assert.equal(report.enabled.visible.length,17);assert.equal(report.enabled.torso,79);assert.equal(report.enabled.software,false);assert.deepEqual(report.enabled.mismatch,[]);save();




 report.batch=await page.evaluate(()=>__qaMidnight.prepareBatch());save();
 report.static=[];report.motion=[];
 const shot=async()=>{const q=await page.evaluate(()=>__qaMidnight.capture()),raw=Buffer.from(q.rgba,'base64'),png=Buffer.from(q.png.split(',')[1],'base64');delete q.rgba;delete q.png;assert.equal(q.glError,0);return {meta:q,raw,png}};
 const views=[[0,0,7,[-.025,-1.783,-.373]],[90,225,1.15,[-.9,1.75,.1]]];
 const setView=async(v)=>page.evaluate(({e,y,z,t})=>{__qaMidnight.pose(e);__qaMidnight.camera(y,z,t);__qaMidnight.mode('base',false)},{e:v[0],y:v[1],z:v[2],t:v[3]});
 for(const [i,v]of views.entries()){
  await setView(v);const a=await shot();
  for(const [j,mode]of ['base','batch','batch','base'].entries()){
   await page.evaluate(m=>{__qaMidnight.mode(m,false);__qaMidnight.profileStart()},mode);const x=await shot();const profile=await page.evaluate(()=>__qaMidnight.profileFinish());const diff=rgbDiff(a.raw,x.raw);report.static.push({i,j,mode,view:v,elapsed:x.meta.elapsed,profile,diff});save()
  }
 }
 report.filtered=[];
 for(const layer of ['ribs','spine','cartilage']){
  await page.evaluate(v=>{__qaMidnight.layer(v);__qaMidnight.mode('base',false)},layer);const a=await shot();await page.evaluate(()=>__qaMidnight.mode('batch',false));const b=await shot();report.filtered.push({layer,diff:rgbDiff(a.raw,b.raw)});save()
 }
 await page.evaluate(()=>{__qaMidnight.layer('all');__qaMidnight.mode('base',false)});
 const staticExact=report.static.every(x=>x.diff.exact)&&report.filtered.every(x=>x.diff.exact);report.staticExact=staticExact;save();console.log('V077_BATCH_STATIC_2 '+JSON.stringify({staticExact,elapsed:report.static.map(x=>({mode:x.mode,elapsed:x.elapsed,diff:x.diff})),filtered:report.filtered}));
 report.lod=await page.evaluate(()=>__qaMidnight.lodSetup());save();report.lodMoving=[];
 const lodViews=[[0,0,7,[-.025,-1.783,-.373]],[45,90,7,[-.025,-1.783,-.373]],[90,225,1.15,[-.9,1.75,.1]],[90,270,1.15,[-.9,1.75,.1]],[135,315,3,[-.7,1.2,.1]]];
 const silhouette=(a,b,w,h)=>{
  let removed=0,added=0,maxAway=0,over1=0;const am=new Uint8Array(w*h),bm=new Uint8Array(w*h);
  for(let i=0;i<am.length;i++){am[i]=Math.abs(a[4*i]-14)+Math.abs(a[4*i+1]-23)+Math.abs(a[4*i+2]-37)>8?1:0;bm[i]=Math.abs(b[4*i]-14)+Math.abs(b[4*i+1]-23)+Math.abs(b[4*i+2]-37)>8?1:0}
  for(let i=0;i<am.length;i++)if(am[i]!==bm[i]){
   if(am[i])removed++;else added++;const target=am[i]?bm:am,x=i%w,y=Math.floor(i/w);let best=9;
   for(let dy=-2;dy<=2;dy++)for(let dx=-2;dx<=2;dx++){const xx=x+dx,yy=y+dy;if(xx>=0&&xx<w&&yy>=0&&yy<h&&target[yy*w+xx])best=Math.min(best,Math.max(Math.abs(dx),Math.abs(dy)))}
   if(best>1)over1++;maxAway=Math.max(maxAway,best);
  }
  return {removed,added,over1,maxAway};
 };
 if(report.lod.lodTriangles<report.lod.originalTriangles)for(const [i,v]of lodViews.entries()){
  await setView(v);await page.evaluate(()=>__qaMidnight.mode('base',true));const a=await shot();await page.evaluate(()=>__qaMidnight.mode('lod',true));const b=await shot();assert.equal(a.meta.w,b.meta.w);assert.equal(a.meta.h,b.meta.h);
  const diff=rgbDiff(a.raw,b.raw),sil=silhouette(a.raw,b.raw,a.meta.w,a.meta.h);const scene='lod-moving-'+i;fs.writeFileSync(path.join(OUT,scene+'-stock.png'),a.png);fs.writeFileSync(path.join(OUT,scene+'-candidate.png'),b.png);
  report.lodMoving.push({i,view:v,elapsedStock:a.meta.elapsed,elapsedLod:b.meta.elapsed,diff,silhouette:sil,stockPNG:scene+'-stock.png',lodPNG:scene+'-candidate.png'});save()
 }
 report.lodVisualGate=report.lodMoving.length===lodViews.length&&report.lodMoving.every(x=>x.silhouette.over1===0&&x.diff.over16/x.diff.total<=.003);save();console.log('V077_LOD_STATIC '+JSON.stringify({lod:report.lod,visualGate:report.lodVisualGate,views:report.lodMoving}));
 let expected;const trials=staticExact?['base','batch','batch','base']:['base','base'];
 if(report.lodVisualGate)trials.push('lod','base','lod');
 for(const [i,mode]of trials.entries()){
   const p=await page.evaluate(mode=>__qaMidnight.prepareGesture(mode,[]),mode);assert.equal(p.hit?.field,'elev');assert.equal(p.hit?.side,'left');
   await page.evaluate(()=>__qaMidnight.motionStart());const t=Date.now();await page.mouse.move(p.x,p.y);await page.mouse.down();const steps=[];
   for(let k=1;k<=8;k++){await page.mouse.move(p.x,p.y-63*k/8);steps.push(await page.evaluate(()=>__qaMidnight.motionState()))}
   const release=Date.now();await page.mouse.up();await page.waitForFunction(()=>{const s=__qaMidnight.motionState();return !s.moving&&s.elev===180&&s.requested===180},{},{timeout:40000});const end=Date.now();const run=await page.evaluate(()=>__qaMidnight.motionFinish());const final=await shot();if(!expected)expected=final.raw;
   const pngFile='gesture-'+i+'-'+mode+'-final.png';fs.writeFileSync(path.join(OUT,pngFile),final.png);const moving=run.frames.filter(f=>f.moving),distinct=new Set(moving.map(f=>f.elev)).size,diff=rgbDiff(expected,final.raw);
   report.motion.push({i,mode,prepare:p,steps,frames:run.frames,profile:run.profile,elapsedMs:end-t,settleMs:end-release,movingFrames:moving.length,distinctMovingAngles:distinct,final:{...final.meta,png:pngFile,pngSHA:H(final.png)},diff});save();console.log('V077_BATCH_MOTION_2 '+JSON.stringify({i,mode,elapsedMs:end-t,settleMs:end-release,frames:run.frames.length,distinctMovingAngles:distinct,diff,profile:run.profile}));
 }
 report.complete=report.errors.length===0&&report.static.length===8&&report.filtered.length===3&&report.motion.length===trials.length;save();console.log('V077_BATCH_DONE_2 '+JSON.stringify({staticExact,lodVisualGate:report.lodVisualGate,motion:report.motion.map(x=>({mode:x.mode,elapsedMs:x.elapsedMs,settleMs:x.settleMs,diff:x.diff,distinctMovingAngles:x.distinctMovingAngles})),errors:report.errors,complete:report.complete}));assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
