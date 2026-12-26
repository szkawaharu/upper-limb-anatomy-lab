// Research-only ordinary WebKit comparison against the existing checkout.
// Stock public atlas/rig, not private calibrated P90 correction. No deploy.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync,mkdirSync,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
import {webkit,devices} from 'playwright';
import {staticServer} from '../tests/helpers/static-server.mjs';
const out='test-results/v077-normal-webkit',cache='/tmp/upper-limb-v077-normal-atlas';
mkdirSync(out,{recursive:true});mkdirSync(cache,{recursive:true});
const index=readFileSync('index.html','utf8'),candidate=readFileSync('research/torso-exact-normal-accumulation-20261227.mjs','utf8').replace(/export function /g,'function ');
const sha=b=>createHash('sha256').update(b).digest('hex');
const line=index.split('\n').filter(s=>s.startsWith('function mesh(vertices,faces)'));
assert.equal(line.length,1);
const mm=line[0],start=index.indexOf('function v57ParseSTL(buffer,entry){'),end=index.indexOf('async function v57FetchEntry(entry){',start);
assert.ok(start>=0&&end>start);
const parse=index.slice(start,end);
const statsHook=`
const qaNormalMode=new URL(location.href).searchParams.get('qaNormalMode')||'base';
const qaNormalStats={mesh:{n:0,ms:0},parse:{n:0,ms:0}};
const qaMeshOriginal=${mm.replace('function mesh(','function qaBaseMesh(')};
${candidate}
function mesh(vertices,faces){const t=performance.now();const result=(qaNormalMode==='base'?qaMeshOriginal:exactScalarNormalsMesh)(vertices,faces);qaNormalStats.mesh.n++;qaNormalStats.mesh.ms+=performance.now()-t;return result;}
`;
const parseHook=`
${parse.replace('function v57ParseSTL(','function qaBaseParseSTL(')}
let qaCombinedParser=null;
function v57ParseSTL(buffer,entry){
 const t=performance.now();
 if(qaNormalMode==='combined'&&!qaCombinedParser)qaCombinedParser=makeTorsoParser({atlasToWorld,mesh,sub,cross,len});
 const result=(qaNormalMode==='combined'?qaCombinedParser:qaBaseParseSTL)(buffer,entry);
 qaNormalStats.parse.n++;qaNormalStats.parse.ms+=performance.now()-t;return result;
}
`;
const instrument=`
window.__qaNormal={
 ready(){return {realReady,handReady,deep:v58Meshes.size,torso:v57State.parts.length,torsoExpected:V57_MANIFEST.length,torsoMode:v57State.mode,head:window.__labCervicalV073?.(),software:SOFTWARE};},
 loadStats(){return JSON.parse(JSON.stringify(qaNormalStats))},
 pose(e,plane,yaw,prior){
  const start=performance.now();
  for(const [k,v] of Object.entries({elev:e,plane,axial:0,elbow:0,pronation:0})){const el=$(k);el.step='any';el.value=String(v)}
  update();
  if(prior){Object.assign(state,prior);state.target=prior.target.slice()}else{state.yaw=yaw;state.pitch=.1;fitPose();}
  const updated=performance.now();render();gl.finish();const finish=performance.now();
  const pixels=new Uint8Array(canvas.width*canvas.height*4);
  gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,pixels);
  let data='';for(let i=0;i<pixels.length;i+=32768)data+=String.fromCharCode(...pixels.subarray(i,i+32768));
  return {width:canvas.width,height:canvas.height,pixels:btoa(data),glError:gl.getError(),camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target.slice()},rig:JSON.stringify({realPose,handPose,settings}),updateMs:updated-start,renderAndFinishMs:finish-updated,stats:JSON.parse(JSON.stringify(qaNormalStats))};
 }
};
`;
assert.equal((index.match(/\}\)\(\);\s*<\/script>/g)||[]).length,1,'unexpected closure marker');
const html=index.replace(mm,statsHook).replace(parse,parseHook).replace(/\}\)\(\);\s*<\/script>/,()=>instrument+'})();</script>');
assert.ok(html.includes('window.__qaNormal'));
const sourceRef='2c83c698788cff57f6317bddcf712e7acfbea7d8';
const manifestLine=index.split('\n').find(x=>x.startsWith('const V57_MANIFEST=Object.freeze('));
const manifest=JSON.parse(manifestLine.slice('const V57_MANIFEST=Object.freeze('.length,manifestLine.lastIndexOf(')')));
const expected=new Map(manifest.map(e=>[e.file,e]));
const server=await staticServer(),browser=await webkit.launch({headless:true});
const active=new Map(),assetReceipts=new Map();
async function atlas(file){
 assert.match(file,/^[A-Za-z0-9_.-]+\.stl$/i);
 if(active.has(file))return active.get(file);
 const task=(async()=>{
  const path=join(cache,file);let bytes;
  if(existsSync(path))bytes=readFileSync(path);
  else{const r=await fetch('https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/'+sourceRef+'/assets/BodyParts3D_data/stl/'+file,{signal:AbortSignal.timeout(90000)});assert.ok(r.ok,file+' '+r.status);bytes=Buffer.from(await r.arrayBuffer());writeFileSync(path,bytes);}
  const gitSHA=createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex'),expect=expected.get(file);
  if(expect){assert.equal(bytes.length,expect.bytes,file);assert.equal(gitSHA,expect.sha,file);}
  assetReceipts.set(file,{file,bytes:bytes.length,gitSHA,manifestVerified:!!expect});
  return bytes;
 })();active.set(file,task);try{return await task;}finally{active.delete(file);}
}
const poses=[[0,90,225],[30,90,225],[65.625,90,225],[90,90,270],[0,0,180]],runs=[],baseRows=[];
try {
 for(const mode of ['base','scalar','combined']){
  const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage(),errors=[],bad=[];
  page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)bad.push([r.status(),r.url()]);});
  await page.route('**/*.stl',async r=>{const file=new URL(r.request().url()).pathname.split('/').at(-1);try{await r.fulfill({body:await atlas(file),contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}});}catch(e){errors.push('atlas '+file+' '+e);await r.abort();}});
  await page.route(/\/index\.html(?:\?.*)?$/,r=>r.fulfill({body:html,contentType:'text/html'}));
  const start=Date.now();await page.goto(server.url+'?qaNormalMode='+mode,{waitUntil:'domcontentloaded',timeout:120000});
  await page.waitForFunction(()=>{const r=window.__qaNormal?.ready();return !!r&&r.realReady&&r.handReady&&r.deep===17&&r.torso===r.torsoExpected&&r.head?.skullParts===22&&r.head?.neckMuscles===6&&!r.software;},null,{timeout:420000});
  await page.locator('#v63LoadShow').click({timeout:1000}).catch(()=>{});
  const ready=await page.evaluate(()=>window.__qaNormal.ready()),loadStats=await page.evaluate(()=>window.__qaNormal.loadStats());
  const rows=[];
  for(let i=0;i<poses.length;i++){
   const [e,p,y]=poses[i],prior=mode==='base'?null:baseRows[i].camera;
   const v=await page.evaluate(({e,p,y,prior})=>window.__qaNormal.pose(e,p,y*Math.PI/180,prior),{e,p,y,prior});
   const pixels=Buffer.from(v.pixels,'base64');assert.equal(pixels.length,v.width*v.height*4);assert.equal(v.glError,0);assert.ok(pixels.some((x,j)=>j%4!==3&&x!==0),'empty pixels');
   const row={angle:e,plane:p,yaw:y,width:v.width,height:v.height,pixelSHA:sha(pixels),rigSHA:sha(v.rig),camera:v.camera,updateMs:v.updateMs,renderAndFinishMs:v.renderAndFinishMs,stats:v.stats};
   if(mode==='base')baseRows.push(row);
   else{const b=baseRows[i];row.cameraExact=JSON.stringify(b.camera)===JSON.stringify(row.camera);row.rigExact=b.rigSHA===row.rigSHA;row.pixelsExact=b.pixelSHA===row.pixelSHA;}
   rows.push(row);
   await page.locator('#viewer').screenshot({path:join(out,mode+'-'+i+'.png')});
  }
  runs.push({mode,ready,elapsedMs:Date.now()-start,loadStats,rows,errors,bad});writeFileSync(join(out,'progress.json'),JSON.stringify({runs,assets:[...assetReceipts.values()]},null,2));await context.close();
 }
 const exact=runs.slice(1).every(r=>r.rows.every(x=>x.cameraExact&&x.rigExact&&x.pixelsExact));
 const passed=exact&&runs.every(r=>r.errors.length===0&&r.bad.length===0);
 const result={scope:'Ordinary WebKit iPhone-equivalent, stock checkout atlas only. Exact rendering/rig comparison, programmatic poses; not physical device or private calibrated chart, no production adoption.',sourceSHA:sha(index),fixtureSHA:sha(html),runs,assets:[...assetReceipts.values()],pixelsAndRigExact:exact,passed};
 writeFileSync(join(out,'result.json'),JSON.stringify(result,null,2));console.log('WEBKIT_NORMAL_RESULT '+JSON.stringify(result));
 assert.equal(passed,true,'exact browser comparison failed; inspect progress/result');
}finally{await browser.close();await server.close();}
