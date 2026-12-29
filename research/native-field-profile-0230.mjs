// Actual JS engines; isolate field, normals and GPU uploads from full scene.
// Do not infer device FPS. Candidate sqrt normals must match exact Float32.
import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import assert from 'node:assert/strict';import crypto from 'node:crypto';import {webkit,chromium} from 'playwright';
const dir='/tmp/native-lat-field0200',result='test-results/v077-native-field-profile-0230';fs.mkdirSync(result,{recursive:true});
const data=new Map;for(const f of fs.readdirSync(dir))data.set(f,fs.readFileSync(path.join(dir,f)));
const original=fs.readFileSync('research/20261230-0200/native_lat_field_unrolled0200.mjs','utf8'),find='Math.hypot(a[i],a[i+1],a[i+2])';assert.equal(original.split(find).length,2);
data.set('native_lat_field_unrolled0200.mjs',Buffer.from(original));data.set('sqrt.mjs',Buffer.from(original.replace(find,'Math.sqrt(a[i]*a[i]+a[i+1]*a[i+1]+a[i+2]*a[i+2])')));data.set('native-lat-gpu-0230.mjs',fs.readFileSync('research/20261230-0230/native-lat-gpu-0230.mjs'));data.set('refs.json',fs.readFileSync('research/20261230-0230/field-reference-hashes0200.json'));
const server=http.createServer((req,res)=>{const n=path.basename(new URL(req.url,'http://localhost').pathname);if(n==='page'){res.writeHead(200,{'Content-Type':'text/html'});return res.end('<!doctype html><canvas width=32 height=32></canvas>')}const b=data.get(n);if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':n.endsWith('.mjs')?'application/javascript':n.endsWith('.json')?'application/json':'application/octet-stream'});res.end(b)});
const name=process.env.QA_BROWSER||'webkit';let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await(name==='webkit'?webkit:chromium).launch({headless:true});const page=await browser.newPage();await page.goto('http://127.0.0.1:'+server.address().port+'/page');
 const report=await page.evaluate(async()=>{
  const H=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join(''),m=await(await fetch('/manifest.json')).json(),read=async k=>{const f=m.files[k],b=await(await fetch('/'+f.file)).arrayBuffer();if(await H(b)!==f.sha256)throw Error(k+' SHA fail');const C={'<f8':Float64Array,'<f4':Float32Array,'<u4':Uint32Array}[f.dtype];return new C(b)};
  const d={bones90:m.bones90,bulkOffset:m.bulkOffset};for(const k of ['Y','W','X','pins','owners','sourceIndex','sourceFloat32','faces','bulk'])d[k]=await read(k);for(const k of ['D','r3','e2','e3','r4','e87','r5','r6','r8']){d[k]={index:await read(k+'_index')};for(const s of ['static','velocity'])if(m.files[k+'_'+s])d[k][s]=await read(k+'_'+s)}
  d.expectedBones=await(await fetch('/expected-bones.json')).json();const refs=await(await fetch('/refs.json')).json();
  const {evaluateNativeLat,nativeLatNormals}=await import('/native_lat_field_unrolled0200.mjs'),{nativeLatNormals:sqrtNormals}=await import('/sqrt.mjs'),{NativeLatGpuField}=await import('/native-lat-gpu-0230.mjs');
  const stat=a=>{a=a.slice().sort((x,y)=>x-y);return {min:a[0],median:a[(a.length-1)>>1],p95:a[Math.ceil(.95*a.length)-1],max:a.at(-1)}};
  let f,n0,n1,rows=[],normalMismatch=0;for(let j=0;j<5;j++){f=evaluateNativeLat(d,d.expectedBones[87],87,f);n0=nativeLatNormals(f.f32,d.faces,n0);n1=sqrtNormals(f.f32,d.faces,n1)}
  for(const [i,r]of refs.entries()){
   let t=performance.now();f=evaluateNativeLat(d,d.expectedBones[r.angle],r.angle,f);const fieldMs=performance.now()-t;if(await H(f.f32)!==r.sha)throw Error('position '+r.angle);
   let hms,sms;for(const mode of i%2?['sqrt','base']:['base','sqrt']){t=performance.now();if(mode==='base'){n0=nativeLatNormals(f.f32,d.faces,n0);hms=performance.now()-t}else{n1=sqrtNormals(f.f32,d.faces,n1);sms=performance.now()-t}}
   const a=new Uint32Array(n0.normals.buffer),b=new Uint32Array(n1.normals.buffer);let mismatch=0;for(let j=0;j<a.length;j++)if(a[j]!==b[j])mismatch++;
   normalMismatch+=mismatch;rows.push({angle:r.angle,fieldMs,normalMs:hms,sqrtMs:sms,normalMismatch:mismatch});
  }
  const gl=document.querySelector('canvas').getContext('webgl',{antialias:true,alpha:false});if(!gl)throw Error('WebGL1 unavailable');if(!gl.getExtension('OES_element_index_uint'))throw Error('uint32 unavailable');const runtime=new NativeLatGpuField(gl,d),upload=[];let glms=0,subms=0,allocms=0;
  for(const n of ['bufferData','bufferSubData','getError','createBuffer']){const old=gl[n];gl[n]=function(...a){const t=performance.now();try{return old.apply(this,a)}finally{const v=performance.now()-t;glms+=v;if(n==='bufferSubData')subms+=v;if(n==='bufferData'||n==='createBuffer')allocms+=v}}}
  for(const r of refs){glms=0;subms=0;allocms=0;const t=performance.now(),g=runtime.update(d.expectedBones[r.angle],r.angle,{side:'right',plane:90,sync:true});const totalMs=performance.now()-t;if(!g||!runtime.ready||await H(runtime.last.f32)!==r.sha)throw Error('runtime '+r.angle);upload.push({angle:r.angle,totalMs,glms,subms,allocms})}
  return {scope:'Actual isolated browser 97 known lat poses, no same-body frame or device FPS claim; separately verified candidate sqrt exactness',rows,upload,summary:{positionExact:rows.length,normalMismatch,sqrtExact:normalMismatch===0,field:stat(rows.map(x=>x.fieldMs)),normal:stat(rows.map(x=>x.normalMs)),sqrt:stat(rows.map(x=>x.sqrtMs)),glCall:stat(upload.map(x=>x.glms)),sub:stat(upload.map(x=>x.subms)),runtime:stat(upload.map(x=>x.totalMs)),backend:gl.getParameter(gl.VERSION)},releaseReady:false};
 });
 fs.writeFileSync(path.join(result,'receipt.json'),JSON.stringify(report,null,2));console.log(JSON.stringify(report.summary));assert.equal(report.summary.positionExact,97)
}finally{if(browser)await browser.close();server.close()}
