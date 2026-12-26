// Research only: verify the development branch's actual loaded engine. No production code changes.
import { webkit, chromium, devices } from 'playwright';
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';

const browserName='chromium';const out='test-results/v077-integrated-touch-20261226';mkdirSync(out,{recursive:true});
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
`;
function once(s,a,b){assert.equal(s.split(a).length,2,'source marker');return s.replace(a,b)}
function hooked(html){
 return once(html,'})();\n</script></body></html>',instrument+'\n})();\n</script></body></html>');
}
const raw='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cdn='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map(),assetLog={};async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const p=(async()=>{let last;for(const base of [raw,raw,cdn])try{const r=await fetch(base+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error(String(r.status));const b=Buffer.from(await r.arrayBuffer());assetLog[name]={bytes:b.length,sha256:createHash('sha256').update(b).digest('hex'),source:base===raw?'raw':'cdn'};return b}catch(e){last=e}throw Error(name+': '+last)})();cache.set(name,p);p.catch(()=>cache.delete(name));}return cache.get(name)}
const result={scope:'Tracked development entry point, ordinary source atlas and iPhone profile Chromium trusted CDP touch. No engine swap, no physical device. Prior separate WebKit and pure regression are not repeated.',releaseEligible:false,readiness:null,pointer:[],assetLog};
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

  const mode=cdp?'trusted CDP touch':'trusted WebKit mouse';
  async function pointFor(available){const p=await page.evaluate(a=>{window.__qaPoleEdge.configure(0,Math.PI);window.__qaInputRecords.length=0;return window.__qaPoleEdge.point(a,-1,true)},available);assert(p,'no accessible edge path');return p}
  async function touch(type,x,y){await cdp.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'||type==='touchCancel'?[]:[{x,y,id:0}]})}
  async function pointer(available,tag,steps=6,cancel=false){
   const p=await pointFor(available);const opened=Date.now();
   if(cdp)await touch('touchStart',p.x,p.y);else{await page.mouse.move(p.x,p.y);await page.mouse.down()}
   assert((await page.evaluate(()=>window.__qaPoleEdge.read())).active,'direct pointer not captured');
   const finish=cancel?p.y-20:p.endY;
   if(cdp){for(let i=1;i<=steps;i++)await touch('touchMove',p.x,p.y+(finish-p.y)*i/steps)}
   else await page.mouse.move(p.x,finish,{steps});
   const beforeEnd=await page.evaluate(()=>window.__qaPoleEdge.read());
   if(cdp)await touch(cancel?'touchCancel':'touchEnd',p.x,finish);else await page.mouse.up();
   await page.waitForFunction(()=>{const q=window.__qaPoleEdge.read();return !q.active&&q.elev===q.snapshotElev},null,{timeout:90000});
   const end=await page.evaluate(()=>window.__qaPoleEdge.read()),events=await page.evaluate(()=>window.__qaInputRecords.slice());assert.equal(end.gl,0);assert.equal(end.cameraAuto,false);assert.equal(end.protect,false);
   assert(events.some(x=>x.type==='pointerdown'&&x.trusted&&x.pointerType==='touch'),'trusted touch not confirmed');assert(events.some(x=>x.type==='pointermove'&&x.trusted&&x.pointerType==='touch'),'trusted movement not confirmed');if(!cancel)assert(events.some(x=>x.type==='pointerup'&&x.trusted&&x.pointerType==='touch'),'trusted release not confirmed');assert.equal(end.elbow,41);assert.equal(end.axial,12);assert.equal(end.pronation,27);
   if(cancel){assert(cdp);assert.equal(end.elev,beforeEnd.elev,'cancellation moved pose');assert(events.some(x=>x.type==='pointercancel'&&x.trusted),'trusted cancel not observed')}
   const png=Buffer.from((await page.evaluate(()=>window.__qaShortCanvas())).split(',')[1],'base64');assert(png.length>10000,'unexpected blank canvas readback');if(!cancel)writeFileSync(out+'/'+tag+'-'+available+'.png',png);
   return {available,steps,cancel,beforeEnd,end,events,elapsedMs:Date.now()-opened,canvasSha256:createHash('sha256').update(png).digest('hex')}
  }
  result.browser=browserName;result.input=mode;
  for(const [tag,available,steps,cancel] of [['cancel',40,4,true],['sparse',40,1,false],['short80',80,6,false],['wide160',160,6,false]]){
   const q=await pointer(available,tag,steps,cancel);result.pointer.push({tag,...q});persist();
   console.log('Integrated trusted touch '+JSON.stringify({tag,available,end:q.end.elev,before:q.beforeEnd.elev,hash:q.canvasSha256,events:q.events.length,elapsed:q.elapsedMs}));
   if(cancel){assert.equal(q.end.elev,q.beforeEnd.elev);assert(q.end.elev>0&&q.end.elev<180,'cancel must occur mid-gesture')}
   else assert.equal(q.end.elev,180);
  }
  const end=result.pointer.filter(x=>!x.cancel);assert(end.every(x=>x.canvasSha256===end[0].canvasSha256),'same final pose canvas differs');
  result.pageErrors=errors;result.assetFailures=assetFailures;result.actualIntegratedTouchPassed=result.pointer.length===4;persist();assert.deepEqual(errors,[]);assert.deepEqual(assetFailures,[]);console.log('Integrated touch passed '+JSON.stringify({version:result.version,conditions:result.pointer.map(x=>({tag:x.tag,elev:x.end.elev,hash:x.canvasSha256,events:x.events.length}))}));
 }finally{await context.close()}
}finally{await browser.close();await server.close()}
