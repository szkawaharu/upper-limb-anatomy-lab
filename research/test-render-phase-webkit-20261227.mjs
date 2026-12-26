// Research-only ordinary WebKit phase timing; stock atlas, no production edits.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync,mkdirSync,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
import {webkit,devices} from 'playwright';
import {staticServer} from '../tests/helpers/static-server.mjs';
const out='test-results/v077-render-phase',cache='/tmp/upper-limb-v077-render-phase-atlas';
mkdirSync(out,{recursive:true});mkdirSync(cache,{recursive:true});
const index=readFileSync('index.html','utf8'),sha=b=>createHash('sha256').update(b).digest('hex');
let html=index;
function replaceOnce(a,b){assert.equal(html.split(a).length,2,'phase anchor changed: '+a.slice(0,100));html=html.replace(a,b);}
replaceOnce('function drawScene(){','function drawScene(){qaPhase("scene_setup");');
replaceOnce('if(settings.rib)for(const {g,color,id} of v57VisibleTorso())','qaPhase("torso");if(settings.rib)for(const {g,color,id} of v57VisibleTorso())');
replaceOnce('v56RefreshOther();\n v73DrawHead();v76DrawSurfaceDiagnostics();','qaPhase("other_pose");v56RefreshOther();\n qaPhase("head_neck");v73DrawHead();qaPhase("surface_diagnostics");v76DrawSurfaceDiagnostics();');
replaceOnce('function drawArm(){let a=motion();','function drawArm(){qaPhase("arm_bones_hand");let a=motion();');
const armStart=html.indexOf('function drawArm(){'),armEnd=html.indexOf('// Canvas2D fallback:',armStart);assert.ok(armStart>=0&&armEnd>armStart);
let arm=html.slice(armStart,armEnd);
const prefix='if(settings.scapularMuscles||settings.muscles||settings.deltoid';
assert.equal(arm.split(prefix).length,2);
arm=arm.replace(prefix,'qaPhase("arm_dynamic_muscles");'+prefix);
assert.ok(arm.includes('v56DrawBack();v58DrawDeep();v571DrawJointCenters();'));
arm=arm.replace('v56DrawBack();v58DrawDeep();v571DrawJointCenters();','qaPhase("arm_back");v56DrawBack();qaPhase("arm_deep_muscles");v58DrawDeep();qaPhase("joint_markers");v571DrawJointCenters();qaPhase("arm_translucent_tail");');
html=html.slice(0,armStart)+arm+html.slice(armEnd);
replaceOnce('v56WithOther(()=>{drawArm();v76DrawRigDiagnostics()})','v56WithOther(()=>{drawArm();qaPhase("arm_rig_diagnostics");v76DrawRigDiagnostics()})');
replaceOnce("v56DrawMirror=v56Side==='left';drawArm();v76DrawRigDiagnostics();","v56DrawMirror=v56Side==='left';drawArm();qaPhase(\"arm_rig_diagnostics\");v76DrawRigDiagnostics();");
replaceOnce('if(SOFTWARE)drawSoftware();','qaPhase("frame_tail");if(SOFTWARE)drawSoftware();');
const instrument=`
var qaProfileActive=false,qaPhaseRows=[],qaPhaseCurrent=null,qaStartTime=0;
function qaPhase(name){
 if(!qaProfileActive)return;
 gl.finish();const t=performance.now();
 if(qaPhaseCurrent){qaPhaseCurrent.ms=t-qaStartTime;qaPhaseRows.push(qaPhaseCurrent);}
 qaPhaseCurrent={name,drawCalls:0,triangleIndices:0,arrayTriangleVertices:0};qaStartTime=t;
}
function qaProfileFinish(){
 if(!qaProfileActive)return;
 gl.finish();const t=performance.now();
 if(qaPhaseCurrent){qaPhaseCurrent.ms=t-qaStartTime;qaPhaseRows.push(qaPhaseCurrent);}
 qaPhaseCurrent=null;qaProfileActive=false;
}
let qaCounterAvailable=false;
function qaInstallDrawCounters(){
 if(qaCounterAvailable)return;
 const de=gl.drawElements,da=gl.drawArrays;
 const ee=function(mode,count,type,offset){if(qaProfileActive&&qaPhaseCurrent){qaPhaseCurrent.drawCalls++;if(mode===gl.TRIANGLES)qaPhaseCurrent.triangleIndices+=count;}return de.call(this,mode,count,type,offset)};
 const aa=function(mode,first,count){if(qaProfileActive&&qaPhaseCurrent){qaPhaseCurrent.drawCalls++;if(mode===gl.TRIANGLES)qaPhaseCurrent.arrayTriangleVertices+=count;}return da.call(this,mode,first,count)};
 try{gl.drawElements=ee;gl.drawArrays=aa;qaCounterAvailable=gl.drawElements===ee&&gl.drawArrays===aa;}catch(e){qaCounterAvailable=false}
}
window.__qaPhase={
 ready(){return {realReady,handReady,deep:v58Meshes.size,torso:v57State.parts.length,torsoExpected:V57_MANIFEST.length,torsoMode:v57State.mode,head:window.__labCervicalV073?.(),software:SOFTWARE};},
 async pose(e,plane,yaw){
  qaInstallDrawCounters();
  for(const [k,v] of Object.entries({elev:e,plane,axial:0,elbow:0,pronation:0})){const el=$(k);el.step='any';el.value=String(v)}
  update();state.yaw=yaw;state.pitch=.1;fitPose();const rig=JSON.stringify({realPose,handPose,settings,state:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target}});
  const rows=[];let base=null;
  for(const mode of ['base','profile','profile','base']){
   gl.finish();qaPhaseRows=[];qaPhaseCurrent=null;qaProfileActive=mode==='profile';const t=performance.now();if(qaProfileActive){qaPhaseCurrent={name:'render_setup',drawCalls:0,triangleIndices:0,arrayTriangleVertices:0};qaStartTime=t}
   render();if(qaProfileActive)qaProfileFinish();else gl.finish();const ms=performance.now()-t;
   const pixels=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,pixels);
   const err=gl.getError();if(err!==0)throw Error('readPixels GL '+err);
   if(!base){base=pixels;if(!base.some((x,j)=>j%4!==3&&x!==0))throw Error('empty pixels')}
   let mismatch=0,maxDiff=0;if(base.length!==pixels.length)throw Error('pixel length');
   for(let i=0;i<pixels.length;i++){if(base[i]!==pixels[i]){mismatch++;maxDiff=Math.max(maxDiff,Math.abs(base[i]-pixels[i]));}}
   const sameRig=rig===JSON.stringify({realPose,handPose,settings,state:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target}});
   rows.push({mode,ms,mismatch,maxDiff,sameRig,width:canvas.width,height:canvas.height,phases:qaPhaseRows.slice()});
  }
  const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',base))).map(x=>x.toString(16).padStart(2,'0')).join('');
  return {angle:e,plane,yaw,rows,basePixelSHA:hash,counterAvailable:qaCounterAvailable};
 }
};
`;
assert.equal((html.match(/\}\)\(\);\s*<\/script>/g)||[]).length,1);
html=html.replace(/\}\)\(\);\s*<\/script>/,()=>instrument+'})();</script>');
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
 await page.waitForFunction(()=>{const r=window.__qaPhase?.ready();return !!r&&r.realReady&&r.handReady&&r.deep===17&&r.torso===r.torsoExpected&&r.head?.skullParts===22&&r.head?.neckMuscles===6&&!r.software;},null,{timeout:420000});
 await page.locator('#v63LoadShow').click({timeout:1000}).catch(()=>{});
 const ready=await page.evaluate(()=>window.__qaPhase.ready()),poses=[];

 for(const [e,p,y]of [[0,90,225],[30,0,180],[65.625,90,225],[90,90,270]]){
  const r=await page.evaluate(([e,p,y])=>window.__qaPhase.pose(e,p,y*Math.PI/180),[e,p,y]);poses.push(r);
  writeFileSync(join(out,'progress.json'),JSON.stringify({ready,poses,errors,bad},null,2));
  await page.locator('#viewer').screenshot({path:join(out,'pose-'+e+'-'+p+'.png')});
 }
 const exact=poses.every(p=>p.rows.every(r=>r.mismatch===0&&r.sameRig)),passed=exact&&errors.length===0&&bad.length===0;
 const result={scope:'Ordinary WebKit iPhone equivalent, same-rig diagnostic phase synchronization. Timings mix CPU submission and GPU wait; artificial phase finishes change scheduling. Stock atlas, no private refined-chart or physical device acceptance.',sourceSHA:sha(index),fixtureSHA:sha(html),ready,poses,errors,bad,assets:[...receipts].map(([file,r])=>({file,...r})),exact,passed};
 writeFileSync(join(out,'result.json'),JSON.stringify(result,null,2));console.log('WEBKIT_RENDER_PHASE_RESULT '+JSON.stringify(result));assert.equal(passed,true,'exact pixel or rig difference in profiling');
}finally{await browser.close();await server.close();}
