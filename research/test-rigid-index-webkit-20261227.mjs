// Research-only ordinary WebKit paired render-buffer test; stock atlas.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync,mkdirSync,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
import {webkit,devices} from 'playwright';
import {staticServer} from '../tests/helpers/static-server.mjs';
const out='test-results/v077-rigid-index',cache='/tmp/upper-limb-v077-rigid-index-atlas';
mkdirSync(out,{recursive:true});mkdirSync(cache,{recursive:true});
const index=readFileSync('index.html','utf8'),candidate=readFileSync('research/rigid-render-index-order-20261227.mjs','utf8').replace(/export function /g,'function ');
const sha=b=>createHash('sha256').update(b).digest('hex');
const needle='const meshData=await v63ReadAtlas(base,entry.file,entry.bytes,b=>v57ParseSTL(b,entry)),g=gpu(meshData);';
assert.equal(index.split(needle).length,2,'source loader changed');
const loader=needle+'g.qaSourceFaces=new Uint32Array(meshData.faces);g.qaVertexCount=meshData.vertices.length;';
const instrument=`
${candidate}
function qaExactTriangles(a,b){
 if(a.length!==b.length)throw Error('index length');const d=new Map();
 for(let i=0;i<a.length;i+=3){const k=a[i]+','+a[i+1]+','+a[i+2];d.set(k,(d.get(k)||0)+1)}
 for(let i=0;i<b.length;i+=3){const k=b[i]+','+b[i+1]+','+b[i+2],n=d.get(k)||0;if(!n)throw Error('ordered triangle/winding changed');if(n===1)d.delete(k);else d.set(k,n-1)}
 if(d.size)throw Error('missing triangles');
}
window.__qaOrder={
 ready(){return {realReady,handReady,deep:v58Meshes.size,torso:v57State.parts.length,torsoExpected:V57_MANIFEST.length,torsoMode:v57State.mode,head:window.__labCervicalV073?.(),software:SOFTWARE};},
 prepare(){
  const rows=[],start=performance.now();
  for(const p of v57State.parts){
   const g=p.g,src=g.qaSourceFaces;if(!src||src.length!==g.count)throw Error('source indices missing');
   const t=performance.now(),alt=reorderRigidRenderFaces(src,g.qaVertexCount,32);qaExactTriangles(src,alt);
   const before=cacheMissCount(src,32,'lru'),after=cacheMissCount(alt,32,'lru');
   g.qaBaseIbo=g.ibo;g.qaAltIbo=gl.createBuffer();const data=g.indexType===gl.UNSIGNED_INT?new Uint32Array(alt):new Uint16Array(alt);gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,g.qaAltIbo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,data,gl.STATIC_DRAW);
   const err=gl.getError();if(err!==0)throw Error('alternate buffer GL '+err);
   rows.push({id:p.id,group:p.group,faces:src.length/3,vertices:g.qaVertexCount,before,after,bytes:data.byteLength,exact:true,elapsedMs:performance.now()-t});
  }
  return {rows,elapsedMs:performance.now()-start};
 },
 setMode(mode){for(const p of v57State.parts){const g=p.g;g.ibo=mode==='alt'?g.qaAltIbo:g.qaBaseIbo;}request()},
 async pose(e,plane,yaw){
  for(const [k,v] of Object.entries({elev:e,plane,axial:0,elbow:0,pronation:0})){const el=$(k);el.step='any';el.value=String(v)}
  update();state.yaw=yaw;state.pitch=.1;fitPose();const rig=JSON.stringify({realPose,handPose,settings,state:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target}});
  const rows=[];let base=null;
  for(const mode of ['base','alt','alt','base']){
   this.setMode(mode);gl.finish();const t=performance.now();render();gl.finish();const ms=performance.now()-t;
   const pixels=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,pixels);
   const err=gl.getError();if(err!==0)throw Error('readPixels GL '+err);
   if(!base){base=pixels;if(!base.some((x,j)=>j%4!==3&&x!==0))throw Error('empty pixels')}
   let mismatch=0,maxDiff=0;if(base.length!==pixels.length)throw Error('pixel length');
   for(let i=0;i<pixels.length;i++){if(base[i]!==pixels[i]){mismatch++;maxDiff=Math.max(maxDiff,Math.abs(base[i]-pixels[i]));}}
   const sameRig=rig===JSON.stringify({realPose,handPose,settings,state:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target}});
   rows.push({mode,ms,mismatch,maxDiff,sameRig,width:canvas.width,height:canvas.height});
  }
  this.setMode('base');
  const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',base))).map(x=>x.toString(16).padStart(2,'0')).join('');
  return {angle:e,plane,yaw,rows,basePixelSHA:hash};
 }
};
`;
assert.equal((index.match(/\}\)\(\);\s*<\/script>/g)||[]).length,1);
const html=index.replace(needle,loader).replace(/\}\)\(\);\s*<\/script>/,()=>instrument+'})();</script>');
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
 await page.waitForFunction(()=>{const r=window.__qaOrder?.ready();return !!r&&r.realReady&&r.handReady&&r.deep===17&&r.torso===r.torsoExpected&&r.head?.skullParts===22&&r.head?.neckMuscles===6&&!r.software;},null,{timeout:420000});
 await page.locator('#v63LoadShow').click({timeout:1000}).catch(()=>{});
 const ready=await page.evaluate(()=>window.__qaOrder.ready()),preparation=await page.evaluate(()=>window.__qaOrder.prepare()),poses=[];
 writeFileSync(join(out,'preparation.json'),JSON.stringify({ready,preparation},null,2));
 for(const [e,p,y]of [[0,90,225],[30,0,180],[65.625,90,225],[90,90,270]]){
  const r=await page.evaluate(([e,p,y])=>window.__qaOrder.pose(e,p,y*Math.PI/180),[e,p,y]);poses.push(r);
  writeFileSync(join(out,'progress.json'),JSON.stringify({ready,preparation,poses,errors,bad},null,2));
  await page.locator('#viewer').screenshot({path:join(out,'pose-'+e+'-'+p+'.png')});
 }
 const exact=poses.every(p=>p.rows.every(r=>r.mismatch===0&&r.sameRig)),passed=exact&&errors.length===0&&bad.length===0;
 const result={scope:'Ordinary WebKit iPhone equivalent, paired render-only index buffer switch within each stock pose. No private refined-chart or physical device acceptance. Source index order preserved for other purposes.',sourceSHA:sha(index),fixtureSHA:sha(html),ready,preparation,poses,errors,bad,assets:[...receipts].map(([file,r])=>({file,...r})),exact,passed};
 writeFileSync(join(out,'result.json'),JSON.stringify(result,null,2));console.log('WEBKIT_RIGID_INDEX_RESULT '+JSON.stringify(result));assert.equal(passed,true,'exact pixel or rig difference; no adoption');
}finally{await browser.close();await server.close();}
