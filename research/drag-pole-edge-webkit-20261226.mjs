// Research-only WebKit integration trial; real atlas must be loaded. The trusted
// pointer phase is mouse in an iPhone-sized WebKit context, NOT real touch/iPhone.
import { webkit, devices } from 'playwright';
import { mkdirSync, writeFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import { staticServer } from '../tests/helpers/static-server.mjs';
import { makeBaseline, makePilot } from './drag-pole-edge-20261226.mjs';
const out='test-results/drag-pole-edge-20261226';
mkdirSync(out,{recursive:true});
const instrument=String.raw`
window.__qaPoleEdge={
 ready(){return {real:realReady,hand:handReady,thorax:v57State.mode,loaded:v58Meshes.size,expected:V60_ALL.length,software:SOFTWARE,overlay:$('v63Loading').hidden,headVisible:$('v73HeadVisible').checked,autoFit:$('cameraAuto').checked,autoProtect:$('v572Fit').checked}},
 configure(elev,yaw,plane=0){v56ChooseSide('right');disableCameraAuto();state.yaw=yaw;state.pitch=.12;state.zoom=6;
  for(const [k,v] of Object.entries({elev,plane,elbow:41,axial:12,pronation:27}))$(k).value=String(v);
  if(!$('v58Drag2D').checked)$('v58Drag2D').click();if(twistMode)setTwistMode(false);$('directJointChoice').value='elev';
  if(!grabMode)$('grabModeToggle').click();if($('v73HeadVisible').checked)$('v73HeadVisible').click();
  v572FlushPose();update();render();
 },
 point(avail,sign,pointerSafe=false){const r=canvas.getBoundingClientRect(),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom);
  const y=sign<0?top+avail+1:bottom-avail-1,endY=y+sign*avail;
  if(y<=top||y>=bottom||endY<=top||endY>=bottom)return null;
  for(const f of [.5,.35,.65,.2,.8,.1,.9]){const x=left+(right-left)*f;
   if(!pointerSafe||((document.elementFromPoint(x,y)===canvas)&&(document.elementFromPoint(x,endY)===canvas)&&!v73RouteHead(x,y).head))return {x,y,endY,top,bottom}}
  return null;
 },
 read(){return {elev:Number($('elev').value),plane:Number($('plane').value),elbow:Number($('elbow').value),axial:Number($('axial').value),pronation:Number($('pronation').value),cameraAuto:$('cameraAuto').checked,protect:$('v572Fit').checked,grab:grabMode,active:!!directDrag,gl:gl.getError(),snapshotElev:settings.elev}},
 trace(elev,yaw,available){this.configure(elev,yaw);const sign=elev===0?-1:1,p=this.point(available,sign);if(!p)throw Error('canvas travel unavailable');
  const start=this.read(),d={field:'elev',side:'right',origin:[p.x,p.y],last:[p.x,p.y],anchorPose:v622Pose(),directionLock:null,accum:0,planeAccum:0};
  let maxOnePixel=0,previous=elev,values=[],elapsed=performance.now();
  for(let i=1;i<=available;i++){d.last=[p.x,p.y+sign*i];v622Drag(d,0,sign);const q=this.read();if(q.gl!==0)throw Error('GL error in solver trace: '+q.gl);maxOnePixel=Math.max(maxOnePixel,Math.abs(q.elev-previous));previous=q.elev;values.push(q.elev);}
  const end=this.read();elapsed=performance.now()-elapsed;
  d.last=d.origin.slice();v622Drag(d,0,0,true);const returned=this.read();v572FlushPose();update();render();
  return {elev,yaw,available,start,end,returned,maxOnePixel,values,elapsed,scope:'direct source solver with real rig, no pointer timing claim'};
 }
};
`;
function addHook(html){const needle='})();\n</script></body></html>';assert.equal(html.split(needle).length,2);return html.replace(needle,instrument+'\n'+needle)}
const source='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/';
const cache=new Map();
async function getAsset(name){if(!/^[A-Za-z0-9_.-]+\.stl$/i.test(name))throw Error('unexpected STL name');if(!cache.has(name)){const promise=(async()=>{for(let i=0;i<2;i++){const res=await fetch(source+name,{signal:AbortSignal.timeout(60000)});if(res.ok)return Buffer.from(await res.arrayBuffer())}throw Error('asset unavailable: '+name)})();cache.set(name,promise);promise.catch(()=>cache.delete(name));}return cache.get(name)}
const server=await staticServer(),browser=await webkit.launch({headless:true});
const result={scope:'real source rig in ordinary app, WebKit iPhone profile; internal mathematical traces and trusted mouse; not physical touch, not newer native-muscle atlas acceptance',releaseEligible:false,modes:{}};
try{
 for(const [mode,input] of [['baseline',makeBaseline()],['pilot',makePilot()]]){
  const context=await browser.newContext({...devices['iPhone 13'],ignoreHTTPSErrors:true});
  try{
   const page=await context.newPage(),errors=[],assetFailures=[];
   page.on('pageerror',e=>errors.push(String(e)));
   await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1);try{await route.fulfill({body:await getAsset(name),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){assetFailures.push(String(e));await route.abort()}});
   await page.route('**/joint-drag-v073.js*',route=>route.fulfill({body:input.helper,contentType:'application/javascript'}));
   await page.route(server.url+'*',route=>route.fulfill({body:addHook(input.index),contentType:'text/html'}));
   await page.goto(server.url,{waitUntil:'domcontentloaded',timeout:120000});
   await page.waitForFunction(()=>{const q=window.__qaPoleEdge?.ready();return q&&q.real&&q.hand&&q.thorax==='atlas'&&q.loaded===q.expected&&q.overlay&&!q.software},null,{timeout:420000});
   const readiness=await page.evaluate(()=>window.__qaPoleEdge.ready());assert.equal(readiness.autoFit,false);assert.equal(readiness.autoProtect,false);
   const traces=[];
   for(const elev of [0,180])for(const yaw of [0,Math.PI/2,Math.PI])for(const available of [40,60,80]){
    const t=await page.evaluate(([e,y,a])=>window.__qaPoleEdge.trace(e,y,a),[elev,yaw,available]);
    assert.equal(t.returned.elev,elev);assert.equal(t.returned.plane,t.start.plane);
    for(const k of ['elbow','axial','pronation'])assert.equal(t.end[k],t.start[k]);assert.equal(t.end.gl,0);traces.push(t);
   }
   const pointer=[];
   for(const available of [40,60,80]){
    const point=await page.evaluate(a=>{window.__qaPoleEdge.configure(0,Math.PI);return window.__qaPoleEdge.point(a,-1,true)},available);
    if(!point){pointer.push({available,skipped:'no accessible canvas path in current mobile layout'});continue}
    const started=Date.now();await page.mouse.move(point.x,point.y);await page.mouse.down();const active=await page.evaluate(()=>window.__qaPoleEdge.read());
    if(!active.active){await page.mouse.up();pointer.push({available,skipped:'direct drag did not capture trusted mouse'});continue}
    await page.mouse.move(point.x,point.endY,{steps:10});await page.mouse.up();
    await page.waitForFunction(()=>{const q=window.__qaPoleEdge.read();return !q.active&&q.elev===q.snapshotElev},null,{timeout:120000});
    const end=await page.evaluate(()=>window.__qaPoleEdge.read());
    pointer.push({available,end,elapsedMs:Date.now()-started});
    assert.equal(end.gl,0);assert.equal(end.cameraAuto,false);assert.equal(end.protect,false);
    await page.screenshot({path:out+'/'+mode+'-edge-'+available+'.png',timeout:120000});
   }
   assert.deepEqual(errors,[]);
   result.modes[mode]={readiness,traces,pointer,assetFailures};
   writeFileSync(out+'/webkit.json',JSON.stringify(result,null,2)+'\n');
  }finally{await context.close()}
 }
 const B=result.modes.baseline.traces,P=result.modes.pilot.traces;
 result.mathComparison={baselineFull:B.filter(t=>t.end.elev===(t.elev===0?180:0)).length,pilotFull:P.filter(t=>t.end.elev===(t.elev===0?180:0)).length,baselineMax:Math.max(...B.map(t=>t.maxOnePixel)),pilotMax:Math.max(...P.map(t=>t.maxOnePixel))};
 // The proposal is only worthwhile if the actual source solver reaches the same
 // or better endpoints with lower jump. Any failure leaves research unadopted.
 result.actualSolverPassed=result.mathComparison.pilotFull===P.length&&result.mathComparison.pilotMax<result.mathComparison.baselineMax;
 writeFileSync(out+'/webkit.json',JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify(result.mathComparison));
 assert.equal(result.actualSolverPassed,true);
}finally{await browser.close();await server.close()}
