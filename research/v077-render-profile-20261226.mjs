// Research only: verify the development branch's actual loaded engine. No production code changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';

const browserName='webkit';const out='test-results/v077-render-profile-20261226';mkdirSync(out,{recursive:true});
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
window.__qaProfile=function(elev,both){
 $('v56Both').checked=both;
 window.__qaPoleEdge.configure(elev,Math.PI,0,false);
 render();gl.finish();const before=canvas.toDataURL('image/png');const stats={},restore=[];
 const add=(key,t)=>{const a=stats[key]??(stats[key]={n:0,ms:0,max:0});a.n++;a.ms+=t;a.max=Math.max(a.max,t)};
 const timed=(fn,key)=>function(...args){const t=performance.now();try{return fn.apply(this,args)}finally{add(typeof key==='function'?key(args):key,performance.now()-t)}};
 const table=[
  ['render',()=>render,v=>render=v],['update',()=>update,v=>update=v],['drawScene',()=>drawScene,v=>drawScene=v],['drawArm',()=>drawArm,v=>drawArm=v],['drawPart',()=>drawPart,v=>drawPart=v],
  ['v58DrawDeep',()=>v58DrawDeep,v=>v58DrawDeep=v],['v73DrawMuscle',()=>v73DrawMuscle,v=>v73DrawMuscle=v],['v73MuscleState',()=>v73MuscleState,v=>v73MuscleState=v],
  ['v56RefreshOther',()=>v56RefreshOther,v=>v56RefreshOther=v],['v56WithOther',()=>v56WithOther,v=>v56WithOther=v],['v73DrawHead',()=>v73DrawHead,v=>v73DrawHead=v],
  ['labels',()=>labels,v=>labels=v],['highlightStatus',()=>highlightStatus,v=>highlightStatus=v],['renderRadialAudit',()=>renderRadialAudit,v=>renderRadialAudit=v],['updateDirectionGuide',()=>updateDirectionGuide,v=>updateDirectionGuide=v],
  ['v572FlushPose',()=>v572FlushPose,v=>v572FlushPose=v],['updateRealMuscles',()=>updateRealMuscles,v=>updateRealMuscles=v],['updateScapularMuscles',()=>updateScapularMuscles,v=>updateScapularMuscles=v],
  ['v76DrawRigDiagnostics',()=>v76DrawRigDiagnostics,v=>v76DrawRigDiagnostics=v],['v76DrawSurfaceDiagnostics',()=>v76DrawSurfaceDiagnostics,v=>v76DrawSurfaceDiagnostics=v]
 ];
 function install(name,get,set){const original=get();if(typeof original!=='function')return;const wrapped=timed(original,name);set(wrapped);restore.push(()=>set(original));if(name==='v73DrawMuscle'){const fn=get();set(timed(fn,a=>'muscle:'+a[0].id));}}
 for(const [name,get,set] of table)install(name,get,set);
 const descriptorMethods=['draw','cpuGeometry'];if(v73Renderer){for(const name of descriptorMethods){const original=v73Renderer[name];if(typeof original!=='function')continue;try{const wrapped=timed(original,'renderer:'+name);v73Renderer[name]=wrapped;if(v73Renderer[name]===wrapped)restore.push(()=>v73Renderer[name]=original)}catch{}}}
 const glMethods=['drawElements','drawArrays','bufferData','bufferSubData','bindBuffer','uniformMatrix4fv','uniform1f','uniform3fv','vertexAttribPointer','useProgram','enableVertexAttribArray','disableVertexAttribArray'];for(const name of glMethods){const original=gl[name];if(typeof original!=='function')continue;const wrapped=timed(original,'gl:'+name);try{gl[name]=wrapped;if(gl[name]===wrapped)restore.push(()=>gl[name]=original)}catch{}}
 let renderMs,finishMs,readbackMs,after;
 try{
  let t=performance.now();render();renderMs=performance.now()-t;t=performance.now();gl.finish();finishMs=performance.now()-t;t=performance.now();after=canvas.toDataURL('image/png');readbackMs=performance.now()-t;
 }finally{for(const r of restore.reverse())r()}
 if(before!==after)throw Error('instrumented repeat changed canvas');if(gl.getError()!==0)throw Error('profile GL error');
 if($('v56Both').checked!==both)throw Error('side visibility changed');return {elev,both,renderMs,finishMs,readbackMs,stats,canvas:before,engine:v73Renderer?.backend||'uninitialized',scope:'inclusive nested timings, do not sum parent and child; repeat cached frame, GL finish wait is not GPU timestamp'};
};

`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const result={scope:'Tracked development actual ordinary source atlas WebKit synchronous CPU and GL finish wait decomposition. Not physical device or FPS claim.',releaseEligible:false,readiness:null,profiles:[],assetLog};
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

  for(const both of [false,true])for(const elev of [0,45,90]){
   const p=await page.evaluate(([e,b])=>window.__qaProfile(e,b),[elev,both]);
   const png=Buffer.from(p.canvas.split(',')[1],'base64');delete p.canvas;assert(png.length>10000);p.canvasSHA=createHash('sha256').update(png).digest('hex');result.profiles.push(p);persist();
   console.log('Render profile '+JSON.stringify(p));
  }
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();assert.deepEqual(errors,[]);assert.deepEqual(assetFailures,[]);assert.equal(result.profiles.length,6);
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
