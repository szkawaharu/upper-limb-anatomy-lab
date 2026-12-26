// Research-only ordinary WebKit trusted mouse grab replay on stock atlas.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync,mkdirSync,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
import {webkit,devices} from 'playwright';
import {staticServer} from '../tests/helpers/static-server.mjs';
const out='test-results/v077-grab-normal',cache='/tmp/upper-limb-v077-grab-atlas';
mkdirSync(out,{recursive:true});mkdirSync(cache,{recursive:true});
const index=readFileSync('index.html','utf8'),source=readFileSync('research/torso-exact-normal-accumulation-20261227.mjs','utf8');
const sha=b=>createHash('sha256').update(b).digest('hex');
const original=index.split('\n').find(x=>x.startsWith('function mesh(vertices,faces)'));assert.ok(original);
const scalar=source.slice(source.indexOf('export function exactScalarNormalsMesh'),source.indexOf('/**\n * Research-only exact torso STL parser experiment')).replace('export function','function');
assert.ok(scalar.includes('exactScalarNormalsMesh'));
let html=index.replace(original,original.replace('function mesh(','function qaBaseMesh(')+'\n'+scalar+'\nfunction mesh(vertices,faces){return (qaScalarMode?exactScalarNormalsMesh:qaBaseMesh)(vertices,faces)}');
assert.equal(html.split('function render(){').length,2);
html=html.replace('function render(){','function qaBaseRender(){');
const instrument=`
var qaScalarMode=false,qaTraceActive=false,qaTraceRows=[],qaTraceStart=0;
function render(){
 if(!qaTraceActive){qaBaseRender();return}
 const t=performance.now();qaBaseRender();qaTraceRows.push({t:performance.now()-qaTraceStart,ms:performance.now()-t,elev:settings.elev,plane:settings.plane,requested:Number($('elev').value),moving:v572Moving});
}
window.__qaGrab={
 ready(){return {realReady,handReady,deep:v58Meshes.size,torso:v57State.parts.length,torsoExpected:V57_MANIFEST.length,head:window.__labCervicalV073?.(),software:SOFTWARE}},
 prepare(mode,scenario){
  qaScalarMode=mode==='scalar';qaTraceActive=false;
  v56ChooseSide('right');for(const [k,v] of Object.entries({elev:0,plane:90,axial:0,elbow:0,pronation:0})){const x=$(k);x.step='any';x.value=String(v)}
  $('v58Drag2D').checked=true;$('directJointChoice').value='elev';
  if(!grabMode)$('grabModeToggle').click();if(twistMode)setTwistMode(false);
  $('cameraAuto').checked=false;autoFit=false;state.yaw=225*Math.PI/180;state.pitch=.1;update();fitPose();render();
  const rect=canvas.getBoundingClientRect(),left=Math.max(0,rect.left)+8,right=Math.min(innerWidth,rect.right)-8,top=Math.max(0,rect.top)+8,bottom=Math.min(innerHeight,rect.bottom)-8;
  const pose=v622Pose(),prev=v622Project(v622Point(pose,'elev'),'right'),next=v622Project(v622Point({...pose,elev:15},'elev'),'right');
  let dx=next[0]-prev[0],dy=next[1]-prev[1],m=Math.hypot(dx,dy);if(m<1e-6)throw Error('projection direction missing');dx/=m;dy/=m;
  const GH=shoulderPoseFor(pose.elev,pose.plane,pose.axial,pose.sync,true).GH,EL=v622Point(pose,'elev'),mid=projectForPicking(GH.map((v,i)=>(v+EL[i])/2));if(!mid)throw Error('arm projection missing');
  let p=[rect.left+mid[0],rect.top+mid[1]];
  const distance=scenario==='edge40'?40:80;
  const available=q=>Math.min(dx>1e-6?(right-q[0])/dx:dx< -1e-6?(left-q[0])/dx:Infinity,dy>1e-6?(bottom-q[1])/dy:dy< -1e-6?(top-q[1])/dy:Infinity);
  if(scenario==='edge40'){const center=[(left+right)/2,(top+bottom)/2];const lim=available(center);p=[center[0]+dx*(lim-distance-2),center[1]+dy*(lim-distance-2)];}
  const reasons=[];
  function valid(q){
   const end=[q[0]+dx*distance,q[1]+dy*distance];
   if(q[0]<left||q[0]>right||q[1]<top||q[1]>bottom||end[0]<left||end[0]>right||end[1]<top||end[1]>bottom){reasons.push({q,reason:'outside visible canvas'});return false}
   const el=document.elementFromPoint(q[0],q[1]),h=v73RouteHead(q[0],q[1]),pick=v621Pick(q[0],q[1],false);
   const ok=el===canvas&&!h.head&&!h.overlap&&pick?.field==='elev'&&pick?.side==='right'&&(scenario==='edge40'||h.arm?.field==='elev');
   if(!ok)reasons.push({q,element:el?.id||el?.tagName,head:h.head,overlap:h.overlap,arm:h.arm,pick});return ok;
  }
  let best=null;
  const centers=[p];
  if(scenario==='arm80'){
   for(const h of v621Handles().filter(h=>h.side==='right'&&h.id==='elev'))for(const t of [.15,.3,.5,.7,.85])centers.push([rect.left+h.a[0]*(1-t)+h.b[0]*t,rect.top+h.a[1]*(1-t)+h.b[1]*t]);
  }
  outer:for(const center of centers)for(const along of [0,-12,12,-24,24])for(const shift of [0,8,-8,16,-16,24,-24,36,-36,48,-48]){
   const q=[center[0]+dx*along-dy*shift,center[1]+dy*along+dx*shift];if(valid(q)){best=q;break outer}
  }
  if(!best)throw Error('no unobstructed grab path '+scenario+' '+JSON.stringify({p,dx,dy,left,right,top,bottom,loadingHidden:$('v63Loading').hidden,reasons:reasons.slice(0,16),candidates:reasons.length}));
  qaTraceRows=[];qaTraceStart=performance.now();qaTraceActive=true;
  return {start:best,end:[best[0]+dx*distance,best[1]+dy*distance],distance,rejectedStartCandidates:reasons.length,engine:v71DragEngine?.version,viewport:{left,right,top,bottom},camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target.slice()}};
 },
 status(){return {field:directDrag?.field||null,side:directDrag?.side||null,elev:settings.elev,plane:settings.plane,requested:Number($('elev').value),pending:v572Pending,moving:v572Moving,neck:v73NeckAngle};},
 finish(){
  qaTraceActive=false;v572FlushPose();render();gl.finish();const pixels=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,pixels);
  let data='';for(let i=0;i<pixels.length;i+=32768)data+=String.fromCharCode(...pixels.subarray(i,i+32768));
  return {trace:qaTraceRows.slice(),final:this.status(),rig:JSON.stringify({realPose,handPose,settings,state:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target}}),pixels:btoa(data),width:canvas.width,height:canvas.height,glError:gl.getError()};
 }
};
`;
assert.equal((html.match(/\}\)\(\);\s*<\/script>/g)||[]).length,1);html=html.replace(/\}\)\(\);\s*<\/script>/,()=>instrument+'})();</script>');
const atlasRef='2c83c698788cff57f6317bddcf712e7acfbea7d8';
const line=index.split('\n').find(x=>x.startsWith('const V57_MANIFEST=Object.freeze(')),expected=new Map(JSON.parse(line.slice('const V57_MANIFEST=Object.freeze('.length,line.lastIndexOf(')'))).map(e=>[e.file,e]));
const receipts=new Map(),active=new Map();
async function asset(file){
 assert.match(file,/^[A-Za-z0-9_.-]+\.stl$/i);if(active.has(file))return active.get(file);
 const task=(async()=>{const path=join(cache,file);let bytes;if(existsSync(path))bytes=readFileSync(path);else{const r=await fetch('https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/'+atlasRef+'/assets/BodyParts3D_data/stl/'+file,{signal:AbortSignal.timeout(90000)});assert.ok(r.ok,file+' '+r.status);bytes=Buffer.from(await r.arrayBuffer());writeFileSync(path,bytes);}
 const gitSHA=createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex'),e=expected.get(file);if(e){assert.equal(bytes.length,e.bytes,file);assert.equal(gitSHA,e.sha,file);}receipts.set(file,{bytes:bytes.length,gitSHA,manifestVerified:!!e});return bytes;})();
 active.set(file,task);try{return await task;}finally{active.delete(file);}
}
const server=await staticServer(),browser=await webkit.launch({headless:true}),ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage(),errors=[],bad=[];
page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)bad.push([r.status(),r.url()]);});
await page.route('**/*.stl',async r=>{const file=new URL(r.request().url()).pathname.split('/').at(-1);try{await r.fulfill({body:await asset(file),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}});}catch(e){errors.push('atlas '+file+' '+e);await r.abort();}});
await page.route(/\/index\.html(?:\?.*)?$/,r=>r.fulfill({body:html,contentType:'text/html'}));
try{
 await page.goto(server.url,{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>{const r=window.__qaGrab?.ready();return !!r&&r.realReady&&r.handReady&&r.deep===17&&r.torso===r.torsoExpected&&r.head?.skullParts===22&&r.head?.neckMuscles===6&&!r.software;},null,{timeout:420000});
 await page.locator('#v63LoadShow').click({timeout:1500}).catch(()=>{});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden===true,null,{timeout:90000});
 const ready=await page.evaluate(()=>window.__qaGrab.ready()),rows=[];
 for(const scenario of ['arm80','edge40']){
  let baseline=null;
  for(const mode of ['base','scalar','scalar','base']){
   const plan=await page.evaluate(({mode,scenario})=>window.__qaGrab.prepare(mode,scenario),{mode,scenario});
   if(baseline)assert.deepEqual(plan.start,baseline.plan.start,'start camera/path changed');
   await page.mouse.move(...plan.start);const started=Date.now();await page.mouse.down();
   const active=await page.evaluate(()=>window.__qaGrab.status());assert.equal(active.field,'elev','trusted shoulder grab not activated');
   await page.mouse.move(...plan.end,{steps:8});await page.mouse.up();
   await page.waitForFunction(()=>{const p=window.__qaGrab.status();return !p.field&&!p.pending&&!p.moving;},null,{timeout:30000});
   const elapsedMs=Date.now()-started,v=await page.evaluate(()=>window.__qaGrab.finish());assert.equal(v.glError,0);
   const pixels=Buffer.from(v.pixels,'base64');assert.equal(pixels.length,v.width*v.height*4);
   const row={scenario,mode,plan,active,elapsedMs,final:v.final,trace:v.trace,rigSHA:sha(v.rig),pixelSHA:sha(pixels),width:v.width,height:v.height};
   if(!baseline)baseline=row;else{row.finalAngleExact=row.final.requested===baseline.final.requested&&row.final.elev===baseline.final.elev&&row.final.plane===baseline.final.plane&&row.final.neck===baseline.final.neck;row.rigExact=row.rigSHA===baseline.rigSHA;row.pixelsExact=row.pixelSHA===baseline.pixelSHA;}
   rows.push(row);writeFileSync(join(out,'progress.json'),JSON.stringify({ready,rows,errors,bad},null,2));
   await page.locator('#viewer').screenshot({path:join(out,scenario+'-'+rows.length+'.png')});
  }
 }
 const exact=rows.every(r=>r.mode==='base'&&r.finalAngleExact===undefined||r.finalAngleExact&&r.rigExact&&r.pixelsExact),passed=exact&&errors.length===0&&bad.length===0;
 const result={scope:'Ordinary WebKit iPhone equivalent, trusted mouse grab gestures on stock model. Trace measures render function submissions, not actual screen-presented touch FPS. Not private refined chart or physical device.',sourceSHA:sha(index),fixtureSHA:sha(html),ready,rows,errors,bad,assets:[...receipts].map(([file,r])=>({file,...r})),exact,passed};
 writeFileSync(join(out,'result.json'),JSON.stringify(result,null,2));console.log('WEBKIT_GRAB_NORMAL_RESULT '+JSON.stringify(result));assert.equal(passed,true,'final rig or image difference');
}finally{await browser.close();await server.close();}
