// Research only: verify the development branch's actual loaded engine. No production code changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';

const browserName='webkit';const out='test-results/v077-rigid-chunk-clip-20261226';mkdirSync(out,{recursive:true});
const instrument=String.raw`
window.__qaShortCanvas=()=>{render();const q=gl.getError();if(q!==0)throw Error('canvas readback GL '+q);return canvas.toDataURL('image/png')};window.__qaInputRecords=[];for(const type of ['pointerdown','pointermove','pointerup','pointercancel'])canvas.addEventListener(type,e=>window.__qaInputRecords.push({type,pointerType:e.pointerType,trusted:e.isTrusted,x:e.clientX,y:e.clientY}),true);
window.__qaPoleEdge={
 ready(){return {real:realReady,hand:handReady,thorax:v57State.mode,loaded:v58Meshes.size,expected:V60_ALL.length,software:SOFTWARE,overlay:$('v63Loading').hidden,headVisible:$('v73HeadVisible').checked,autoFit:$('cameraAuto').checked,autoProtect:$('v572Fit').checked}},
 configure(elev,yaw,plane=0,draw=true){v56ChooseSide('right');disableCameraAuto();state.yaw=yaw;state.pitch=.12;state.zoom=6;
  for(const [k,v] of Object.entries({elev,plane,elbow:41,axial:12,pronation:27}))$(k).value=String(v);
  if(!$('v58Drag2D').checked)$('v58Drag2D').click();if(twistMode)setTwistMode(false);$('directJointChoice').value='elev';
  if(!grabMode)$('grabModeToggle').click();if($('v73HeadVisible').checked)$('v73HeadVisible').click();
  v572FlushPose();update();if(draw)render();
 },
 point(avail,sign,pointerSafe=false){const r=canvas.getBoundingClientRect(),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom);
  const y=sign<0?top+avail+1:bottom-avail-1,endY=y+sign*avail;
  if(y<=top||y>=bottom||endY<=top||endY>=bottom)return null;
  for(const f of [.5,.35,.65,.2,.8,.1,.9]){const x=left+(right-left)*f;
   if(!pointerSafe||((document.elementFromPoint(x,y)===canvas)&&(document.elementFromPoint(x,endY)===canvas)&&!v73RouteHead(x,y).head))return {x,y,endY,top,bottom}}
  return null;
 },
 read(){return {elev:Number($('elev').value),plane:Number($('plane').value),elbow:Number($('elbow').value),axial:Number($('axial').value),pronation:Number($('pronation').value),cameraAuto:$('cameraAuto').checked,protect:$('v572Fit').checked,grab:grabMode,active:!!directDrag,gl:gl.getError(),snapshotElev:settings.elev}},
 trace(elev,yaw,available){this.configure(elev,yaw,0,false);const sign=elev===0?-1:1,p=this.point(available,sign);if(!p)throw Error('canvas travel unavailable');
  const start=this.read(),d={field:'elev',side:'right',origin:[p.x,p.y],last:[p.x,p.y],anchorPose:v622Pose(),directionLock:null,accum:0,planeAccum:0};
  let maxOnePixel=0,previous=elev,values=[],elapsed=performance.now();
  for(let i=1;i<=available;i++){d.last=[p.x,p.y+sign*i];v622Drag(d,0,sign);const e=Number($('elev').value);maxOnePixel=Math.max(maxOnePixel,Math.abs(e-previous));previous=e;values.push(e);}
  const end=this.read();elapsed=performance.now()-elapsed;
  d.last=d.origin.slice();v622Drag(d,0,0,true);const returned=this.read();
  return {elev,yaw,available,start,end,returned,maxOnePixel,values,elapsed,scope:'direct source solver with real rig, no pointer timing claim'};
 }
};

window.__qaIntegratedVersion=()=>v71DragEngine?.version;
window.__qaChunkClipTest=function(elev,both,moving,yaw,zoom){
 const original=drawPart,oldMoving=v572Moving; $('v56Both').checked=both;window.__qaPoleEdge.configure(elev,yaw,90,false);state.zoom=zoom;v572Moving=moving;
 const immutable=new Set([...Object.values(realMesh),...Object.values(handMesh),...v57State.parts.map(p=>p.g)]);let stats=[],eligible=0,skipped=0,splitDraws=0,fullySkipped=0,processed=0;
 function outside(b,m){
  const [lo,hi]=b;if(lo.some((x,i)=>x>hi[i]))return false;
  for(let k=0;k<3;k++)for(const sign of [-1,1]){
   const c=[0,1,2,3].map(i=>sign*m[i*4+k]-m[i*4+3]);let low=c[3],sum=Math.abs(c[3]);
   for(let i=0;i<3;i++){low+=c[i]*(c[i]>=0?lo[i]:hi[i]);sum+=Math.abs(c[i])*Math.max(Math.abs(lo[i]),Math.abs(hi[i]))}
   if(low>1e-4*(1+sum))return true;
  }return false;
 }
 const originalGL=gl.drawElements;
 function pilot(g,q,p,color,alpha,kind,skin=null){
  if(!g||skin||SOFTWARE||alpha!==1||!immutable.has(g))return original(g,q,p,color,alpha,kind,skin);
  const chunks=window.__qaChunkBoxes.get(g);if(!chunks||chunks.length<2)return original(g,q,p,color,alpha,kind,skin);
  let model=mat4(q,p);if(v56DrawMirror)model=mm(v56ReflectionMatrix(),model);
  const matrix=new Float32Array(mm(pv,model));if(!Array.from(matrix).every(Number.isFinite))return original(g,q,p,color,alpha,kind,skin);
  let runs=[];for(const c of chunks){if(outside(c.box,matrix)){skipped+=c.count;continue}const r=runs.at(-1);if(r&&r.first+r.count===c.first)r.count+=c.count;else runs.push({first:c.first,count:c.count})}
  eligible++;processed+=g.count;
  if(runs.length===1&&runs[0].count===g.count)return original(g,q,p,color,alpha,kind,skin);
  if(!runs.length)fullySkipped++;splitDraws+=runs.length-1;
  const old=gl.drawElements;let call=0;
  gl.drawElements=function(mode,count,type,offset){call++;if(call!==1||mode!==gl.TRIANGLES||count!==g.count||offset!==0)throw Error('unexpected draw contract');const width=type===gl.UNSIGNED_INT?4:type===gl.UNSIGNED_SHORT?2:0;if(!width)throw Error('index type');for(const r of runs)old.call(this,mode,r.count,type,r.first*width)};
  try{const ret=original(g,q,p,color,alpha,kind,skin);if(call!==1)throw Error('missing original call');return ret}finally{gl.drawElements=old}
 }
 const snap=()=>JSON.stringify({pose:v622Pose(),settings,side:v56Side,both:$('v56Both').checked,yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target});
 const exact=snap();
 function sample(tag,use){
  drawPart=use?pilot:original;skipped=splitDraws=fullySkipped=eligible=processed=0;let draws=0,indices=0;
  const old=gl.drawElements;gl.drawElements=function(...a){draws++;indices+=a[1];return old.apply(this,a)};
  let renderMs,waitMs,png;try{let t=performance.now();render();renderMs=performance.now()-t;t=performance.now();gl.finish();waitMs=performance.now()-t;png=canvas.toDataURL('image/png')}finally{gl.drawElements=old}
  if(gl.getError())throw Error('chunk clip GL error '+tag);if(snap()!==exact)throw Error('pose or camera changed');return {tag,use,renderMs,waitMs,draws,indices,skipped,splitDraws,fullySkipped,eligible,processed,w:canvas.width,h:canvas.height,png};
 }
 try{
  stats=[sample('baseline',false),sample('pilot',true),sample('baseline-after',false)];
  const expected=stats[0],trial=stats[1];const pixelExact=stats.every(x=>x.png===expected.png);
  if(expected.indices-trial.indices!==trial.skipped||trial.draws-expected.draws!==trial.splitDraws)throw Error('unexpected draw or index change');
  return {elev,both,moving,yaw,zoom,pixelExact,chunkBuildMs:window.__qaChunkBuildMs,stats};
 }finally{drawPart=original;v572Moving=oldMoving;gl.drawElements=originalGL}
};

`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 html=once(html,'return {vbo,nbo,ibo,count:m.faces.length,box,indexType}}',`const g={vbo,nbo,ibo,count:m.faces.length,box,indexType};if(g.count>=1536){const started=performance.now(),chunks=[],step=768;for(let first=0;first<g.count;first+=step){const count=Math.min(step,g.count-first),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(let j=first;j<first+count;j++){const p=m.vertices[m.faces[j]];for(let k=0;k<3;k++){const v=Math.fround(p[k]);lo[k]=Math.min(lo[k],v);hi[k]=Math.max(hi[k],v)}}chunks.push({first,count,box:[lo,hi]})}(window.__qaChunkBoxes??=new WeakMap()).set(g,chunks);window.__qaChunkBuildMs=(window.__qaChunkBuildMs||0)+(performance.now()-started)}return g}`);
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const result={scope:'Research: conservative homogeneous clip-plane exclusion for wholly offscreen rigid meshes. No geometry or shader changes; exact pixel gate.',releaseEligible:false,readiness:null,profiles:[],assetLog};
const persist=()=>writeFileSync(out+'/result.json',JSON.stringify(result,null,2)+'\n');persist();
const server=await staticServer(),browser=await (browserName==='webkit'?webkit:chromium).launch(browserName==='webkit'?{headless:true}:{headless:true,args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']});
try{
 const context=await browser.newContext({...devices['iPhone 13'],ignoreHTTPSErrors:true});try{
  const page=await context.newPage(),errors=[],assetFailures=[],html=readFileSync(new URL('../index.html',import.meta.url),'utf8');const cdp=browserName==='chromium'?await context.newCDPSession(page):null;
  page.on('pageerror',e=>{errors.push(String(e));console.log('pageerror '+String(e))});
  await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{await route.fulfill({body:await getAsset(name),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){assetFailures.push(String(e));console.log('asset error '+String(e));await route.abort()}});
  await page.route(server.url+'*',route=>route.fulfill({body:hooked(html),contentType:'text/html'}));
  await page.goto(server.url,{waitUntil:'domcontentloaded',timeout:120000});
  for(let attempt=0;attempt<10;attempt++){
   try{await page.waitForFunction(()=>{const q=window.__qaPoleEdge?.ready();return q&&q.real&&q.hand&&q.thorax==='atlas'&&q.loaded===q.expected&&q.overlay&&!q.software},null,{timeout:30000});break}catch(e){
    const q=await page.evaluate(()=>({ready:window.__qaPoleEdge?.ready()??null,status:document.getElementById('v63LoadDetail')?.textContent,title:document.getElementById('v63LoadTitle')?.textContent}));result.loading=q;result.pageErrors=errors;result.assetFailures=assetFailures;persist();console.log('Loading '+JSON.stringify({q,assetCount:Object.keys(assetLog).length,errors,assetFailures}));if(attempt===9||errors.length)throw e;
   }
  }
  result.readiness=await page.evaluate(()=>window.__qaPoleEdge.ready());result.version=await page.evaluate(()=>window.__qaIntegratedVersion());assert.equal(result.version,'0.77.0-short-edge');assert.equal(result.readiness.autoFit,false);assert.equal(result.readiness.autoProtect,false);persist();console.log('Actual atlas ready '+JSON.stringify(result.readiness));

  for(const args of [[0,false,false,Math.PI,6],[45,true,true,Math.PI,6],[90,true,false,Math.PI/2,6],[90,true,true,0,3.5],[45,true,true,Math.PI,2.5],[180,true,false,Math.PI/2,3.5]]){
   const r=await page.evaluate(q=>window.__qaChunkClipTest(...q),args);
   for(const q of r.stats){const png=Buffer.from(q.png.split(',')[1],'base64');delete q.png;q.sha256=createHash('sha256').update(png).digest('hex');if(q.tag==='baseline'||q.tag==='pilot')writeFileSync(out+'/'+args.join('-')+'-'+q.tag+'.png',png)}
   result.profiles.push(r);persist();console.log('Rigid chunk clip trial '+JSON.stringify(r));assert(r.pixelExact,'candidate not pixel-exact');
  }
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();assert.deepEqual(errors,[]);assert.deepEqual(assetFailures,[]);assert.equal(result.profiles.length,6);
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
