// Research-only exact existing native lat poses; verifies all pinned frame SHA.
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {evaluateNativeLat} from '../20261230-0200/native_lat_field_unrolled0200.mjs';
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),dir='/tmp/native-lat0530',out='/tmp/latposes0530';fs.mkdirSync(out,{recursive:true});
const m=JSON.parse(fs.readFileSync(path.join(dir,'manifest.json'))),read=k=>{const f=m.files[k],b=fs.readFileSync(path.join(dir,f.file));assert.equal(H(b),f.sha256);const C={'<f8':Float64Array,'<f4':Float32Array,'<u4':Uint32Array}[f.dtype];return new C(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))};
const d={bones90:m.bones90,bulkOffset:m.bulkOffset};
for(const k of ['Y','W','X','pins','owners','sourceIndex','sourceFloat32','faces','bulk'])d[k]=read(k);
for(const k of ['D','r3','e2','e3','r4','e87','r5','r6','r8']){d[k]={index:read(k+'_index')};for(const s of ['static','velocity'])if(m.files[k+'_'+s])d[k][s]=read(k+'_'+s)}
const refs=JSON.parse(fs.readFileSync('research/20261230-0230/field-reference-hashes0200.json')),rig=JSON.parse(fs.readFileSync(path.join(dir,'expected-bones.json')));let f;
for(const r of refs){f=evaluateNativeLat(d,rig[String(r.angle)],r.angle,f);const b=Buffer.from(f.f32.buffer,f.f32.byteOffset,f.f32.byteLength);assert.equal(H(b),r.sha);fs.writeFileSync(path.join(out,r.angle+'.f32'),b)}
const b=Buffer.from(d.faces.buffer,d.faces.byteOffset,d.faces.byteLength);assert.equal(H(b),'2418f315928ce002cf3e18abb768ffe835a3d6b8c57db4f1915da4716bc6faff');fs.writeFileSync(path.join(out,'faces.u32'),b);console.log('Exact lat 97 frames and full topology verified');
