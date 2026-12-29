// Research-only exact existing native lat poses; verifies all pinned frame SHA.
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';import assert from 'node:assert/strict';const {evaluateNativeLat}=await import(path.resolve(process.cwd(),'research/20261230-0200/native_lat_field_unrolled0200.mjs'));
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),dir='/tmp/native-lat0530',out='/tmp/latposes0530';fs.mkdirSync(out,{recursive:true});
const m=JSON.parse(fs.readFileSync(path.join(dir,'manifest.json'))),read=k=>{const f=m.files[k],b=fs.readFileSync(path.join(dir,f.file));assert.equal(H(b),f.sha256);const C={'<f8':Float64Array,'<f4':Float32Array,'<u4':Uint32Array}[f.dtype];return new C(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))};
const d={bones90:m.bones90,bulkOffset:m.bulkOffset};
for(const k of ['Y','W','X','pins','owners','sourceIndex','sourceFloat32','faces','bulk'])d[k]=read(k);
for(const k of ['D','r3','e2','e3','r4','e87','r5','r6','r8']){d[k]={index:read(k+'_index')};for(const s of ['static','velocity'])if(m.files[k+'_'+s])d[k][s]=read(k+'_'+s)}

const refs=JSON.parse(fs.readFileSync('research/20261230-0230/field-reference-hashes0200.json')),rig=JSON.parse(fs.readFileSync('/tmp/rig1280530.json')),R=new Map(rig.rows.map(r=>[r.elev,r.bones]));let f;
const endpoint=refs.map(r=>{const b=fs.readFileSync(path.join(out,r.angle+'.f32'));assert.equal(H(b),r.sha);return {angle:r.angle,v:new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))}}).sort((a,b)=>a.angle-b.angle);
const rec={scope:'Exact native lat field at 288 analytic quarter poses, comparing source-known endpoint chords. Sampled only.',rows:[],maxDeviationMm:0,releaseReady:false};
for(let i=0;i<96;i++){let a=endpoint[i],b=endpoint[i+1],mx=0;for(let j=1;j<=3;j++){let t=j/4,e=a.angle+t/32;f=evaluateNativeLat(d,R.get(e),e,f);let v=f.f32;for(let k=0;k<v.length;k+=3){const x=v[k]-(a.v[k]*(1-t)+b.v[k]*t),y=v[k+1]-(a.v[k+1]*(1-t)+b.v[k+1]*t),z=v[k+2]-(a.v[k+2]*(1-t)+b.v[k+2]*t),q=Math.sqrt(x*x+y*y+z*z)/.00555;mx=Math.max(mx,q);if(q>rec.maxDeviationMm){rec.maxDeviationMm=q;rec.maxAt={angle:e,vertex:k/3}}}}rec.rows.push({start:a.angle,end:b.angle,maxMm:mx})}
rec.complete=true;fs.writeFileSync('../../work0600/stage/research/20261230-0600/lat-quarter-deviation0600.json',JSON.stringify(rec,null,2));console.log(rec.maxDeviationMm,rec.maxAt);
