// Research only: verify the development branch's actual loaded engine. No production code changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';

const browserName='webkit';const out='test-results/v077-index-locality-20261226';mkdirSync(out,{recursive:true});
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
window.__qaIndexLocalityTest=function(elev,both,moving){
 const orig=drawPart,oldMoving=v572Moving;
 $('v56Both').checked=both;window.__qaPoleEdge.configure(elev,Math.PI,0,false);v572Moving=moving;
 const cache=new WeakMap(),buffers=[],meshRows=[];
 function misses(a,n,k=32){
  const ts=new Int32Array(n);let clock=k+1,miss=0;
  for(let i=0;i<a.length;i++){const v=a[i];if(clock-ts[v]>k){miss++;ts[v]=clock++}}
  return miss;
 }
 function reorder(a,n,k=32){
  const nt=a.length/3;if(!Number.isInteger(nt))throw Error('nontriangular indices');
  const deg=new Uint32Array(n);for(const v of a){if(v>=n)throw Error('index bounds');deg[v]++}
  const start=new Uint32Array(n+1);for(let i=0;i<n;i++)start[i+1]=start[i]+deg[i];
  const cur=start.slice(0,n),adj=new Uint32Array(a.length);for(let i=0;i<a.length;i++)adj[cur[a[i]]++]=(i/3)|0;
  const live=deg.slice(),done=new Uint8Array(nt),ts=new Int32Array(n),out=new Uint32Array(a.length),dead=[];let at=0,clock=k+1,scan=0,v=0;
  while(at<out.length){
   const nearby=[];
   if(v>=0&&live[v])for(let j=start[v];j<start[v+1];j++){
    const t=adj[j];if(done[t])continue;done[t]=1;
    for(let i=0;i<3;i++){const q=a[3*t+i];out[at++]=q;nearby.push(q);dead.push(q);live[q]--;if(clock-ts[q]>k)ts[q]=clock++}
   }
   let best=-1,score=-1;for(const q of nearby){if(!live[q])continue;const age=clock-ts[q],p=age+2*live[q]<=k?age:0;if(p>score){best=q;score=p}}
   while(best<0&&dead.length){const q=dead.pop();if(live[q])best=q}
   while(best<0&&scan<n){if(live[scan])best=scan;scan++}
   if(best<0&&at<out.length)throw Error('lost triangles');v=best;
  }
  if(done.some(x=>x!==1)||live.some(x=>x!==0))throw Error('index permutation incomplete');
  return out;
 }
 function get(g){
  if(cache.has(g))return cache.get(g);
  const m=window.__qaMeshInfo?.get(g);if(!m||m.indices.length<20000){cache.set(g,null);return null}
  const t=performance.now(),a=m.indices,u=reorder(a,m.vertices),b0=misses(a,m.vertices),b1=misses(u,m.vertices);
  const row={indices:a.length,vertices:m.vertices,oldMisses:b0,newMisses:b1,preparedMs:performance.now()-t,used:b1<=.95*b0};meshRows.push(row);
  if(!row.used){cache.set(g,null);return null}
  const p=gl.createBuffer();gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,p);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,g.indexType===gl.UNSIGNED_INT?u:new Uint16Array(u),gl.STATIC_DRAW);buffers.push(p);cache.set(g,p);return p;
 }
 let altered=0,indices=0;
 function pilot(g,q,p,color,alpha,kind,skin=null){
  if(!g||skin||SOFTWARE||alpha!==1)return orig(g,q,p,color,alpha,kind,skin);
  const alt=get(g);if(!alt)return orig(g,q,p,color,alpha,kind,skin);
  const old=g.ibo;altered++;indices+=g.count;g.ibo=alt;try{return orig(g,q,p,color,alpha,kind,skin)}finally{g.ibo=old}
 }
 function sample(tag,use){
  drawPart=use?pilot:orig;altered=indices=0;let draws=0;
  const old=gl.drawElements;gl.drawElements=function(...a){draws++;return old.apply(this,a)};
  let renderMs,waitMs,png;try{let t=performance.now();render();renderMs=performance.now()-t;t=performance.now();gl.finish();waitMs=performance.now()-t;png=canvas.toDataURL('image/png')}finally{gl.drawElements=old}
  if(gl.getError())throw Error('GL failure');return {tag,use,draws,altered,indices,renderMs,waitMs,png};
 }
 try{
  const stats=[sample('baseline-warm',false),sample('pilot-prepare',true),sample('baseline',false),sample('pilot-warm',true),sample('baseline-after',false)];
  const pixelExact=stats.every(x=>x.png===stats[0].png),drawExact=stats.every(x=>x.draws===stats[0].draws);
  return {elev,both,moving,pixelExact,drawExact,meshRows,stats};
 }finally{drawPart=orig;v572Moving=oldMoving;for(const x of buffers)gl.deleteBuffer(x)}
};

`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 html=once(html,'return {vbo,nbo,ibo,count:m.faces.length,box,indexType}}','const g={vbo,nbo,ibo,count:m.faces.length,box,indexType};(window.__qaMeshInfo??=new WeakMap()).set(g,{indices:Uint32Array.from(m.faces),vertices:m.vertices.length});return g}');
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const result={scope:'Research: exact triangle index permutation only for eligible rigid actual atlas meshes. Vertex coordinates, normal arrays, topology and winding unchanged. Actual canvas identity gate, no physical-device or production claim.',releaseEligible:false,readiness:null,profiles:[],assetLog};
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

  for(const args of [[0,false,false],[45,true,true],[90,true,false]]){
   const r=await page.evaluate(q=>window.__qaIndexLocalityTest(...q),args);
   for(const q of r.stats){const png=Buffer.from(q.png.split(',')[1],'base64');delete q.png;q.sha256=createHash('sha256').update(png).digest('hex');if(q.tag==='baseline'||q.tag==='pilot-warm')writeFileSync(out+'/'+args.join('-')+'-'+q.tag+'.png',png)}
   result.profiles.push(r);persist();console.log('Index locality '+JSON.stringify(r));assert(r.pixelExact,'candidate not pixel-exact');assert(r.drawExact,'draw count changed');
  }
  result.pageErrors=errors;result.assetFailures=assetFailures;persist();assert.deepEqual(errors,[]);assert.deepEqual(assetFailures,[]);assert.equal(result.profiles.length,3);
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
