// Exact reconstruction of the three historical endpoint meshes and the verified native lat field at 90 only.
// All prior archive, position, face and runtime reference hashes must match; no new source copies.
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';import zlib from 'node:zlib';import path from 'node:path';
import {evaluateNativeLat} from './20261230-0200/native_lat_field_unrolled0200.mjs';
const H=b=>crypto.createHash('sha256').update(b).digest('hex');
const parts=fs.readdirSync('research').filter(n=>/^v077-20261228-1730-actual-native55-payload-part\d+\.json$/.test(n)).map(n=>JSON.parse(fs.readFileSync('research/'+n))).sort((a,b)=>a.part-b.part);assert(parts.length===35&&parts.every((x,i)=>x.part===i+1&&x.total===35));
const raw=zlib.inflateSync(Buffer.from(parts.map(x=>x.data).join(''),'base64'));assert.equal(H(raw),'8a89cf1a81bad30fc303ca512e287e340b151aa7bd55713c424ba78a727692ce');const pack=JSON.parse(raw);const payload=new Map([['manifest.json',Buffer.from(JSON.stringify(pack.manifest))]]);for(const f of pack.files){const b=zlib.inflateSync(Buffer.from(f.data,'base64'));assert.equal(b.length,f.bytes);assert.equal(H(b),f.sha);payload.set(f.name,b)}
const deltaParts=fs.readdirSync('research').filter(n=>/^v077-20261228-1800-native-motion55-delta-part\d+\.json$/.test(n)).map(n=>JSON.parse(fs.readFileSync('research/'+n))).sort((a,b)=>a.part-b.part);
assert(deltaParts.length===17&&deltaParts.every((x,i)=>x.part===i+1&&x.total===17));const deltaRaw=zlib.inflateSync(Buffer.from(deltaParts.map(x=>x.data).join(''),'base64'));assert.equal(H(deltaRaw),'c48660aaf446ebcbaf1cbd2d7afa9cd2cfa38cc1d2af421959535e43cf3b6af9');const deltaPack=JSON.parse(deltaRaw);
for(const f of deltaPack.files){const base=payload.get(f.base);assert.equal(H(base),f.baseSHA);const q=zlib.inflateSync(Buffer.from(f.data,'base64'));let b;
 if(f.mode==='raw')b=q;
 else if(f.mode==='delta55-spatial-zigzag-shuffle'){
  const n=f.bytes/4;assert(q.length===f.bytes);b=Buffer.alloc(f.bytes);const prev=[0,0,0];for(let i=0;i<n;i++){const x=(q[i]|q[n+i]<<8|q[2*n+i]<<16|q[3*n+i]<<24)>>>0,d=((x>>>1)^(-(x&1)))>>>0,j=i%3,v=(prev[j]+d)>>>0;prev[j]=v;b.writeUInt32LE((base.readUInt32LE(i*4)+v)>>>0,i*4)}
 }else throw Error('unknown codec '+f.mode);
 assert.equal(b.length,f.bytes);assert.equal(H(b),f.sha);payload.set(f.name,b);
}
for(const row of deltaPack.rows){for(const kind of ['trap','lat']){const p=row[kind],base=pack.manifest.rows[0][kind];assert.equal(p.fSHA,base.fSHA);payload.set(p.f,payload.get(base.f));assert.equal(H(payload.get(p.f)),p.fSHA);assert.equal(H(payload.get(p.v)),p.vSHA)}}
pack.manifest.rows=[...deltaPack.rows,...pack.manifest.rows].sort((a,b)=>a.angle-b.angle);payload.set('manifest.json',Buffer.from(JSON.stringify(pack.manifest)));

const dp=fs.readdirSync('research').filter(n=>/^v077-20261228-1830-native-deltoid55-payload-part\d+\.json$/.test(n)).map(n=>JSON.parse(fs.readFileSync('research/'+n))).sort((a,b)=>a.part-b.part);assert(dp.length===13&&dp.every((x,i)=>x.part===i+1&&x.total===13));const dr=zlib.inflateSync(Buffer.from(dp.map(x=>x.data).join(''),'base64'));assert.equal(H(dr),'774e712503dc174ff0cf3579111849101e45a56424473e395c7b61b7573e881b');const dpack=JSON.parse(dr);for(const f of dpack.files){const b=zlib.inflateSync(Buffer.from(f.data,'base64'));assert.equal(b.length,f.bytes);assert.equal(H(b),f.sha);payload.set(f.name,b)}
const sr=fs.readdirSync('research').filter(n=>/^v077-20261228-2330-shared-deltoid-payload-part\d+\.json$/.test(n)).map(n=>JSON.parse(fs.readFileSync('research/'+n))).sort((a,b)=>a.part-b.part);assert(sr.length===7&&sr.every((x,i)=>x.part===i+1&&x.total===7));const shraw=zlib.inflateSync(Buffer.from(sr.map(x=>x.data).join(''),'base64'));assert.equal(H(shraw),'40ea2015cee99996497ca5c0c699de75089fcc4c6d612b426b9d519f19fcc434');const shared=JSON.parse(shraw);
for(const f of shared.files){assert.equal(f.codec,'xor32');const b=payload.get(f.base);assert.equal(H(b),f.baseSHA);const x=zlib.inflateSync(Buffer.from(f.data,'base64')),v=Buffer.alloc(x.length);assert.equal(x.length,b.length);for(let i=0;i<v.length;i+=4)v.writeUInt32LE((x.readUInt32LE(i)^b.readUInt32LE(i))>>>0,i);assert.equal(H(v),f.sha);payload.set(f.name,v)}


const manifest90=JSON.parse(fs.readFileSync('research/v077-20261229-0000-actual-manifest.json'));const raw90=zlib.inflateSync(Buffer.from(manifest90.parts.map(n=>fs.readFileSync('research/'+n,'utf8')).join(''),'base64'));assert.equal(H(raw90),manifest90.payloadSha256);assert.equal(H(raw90),'4e29330f0415fdf1eb893848b33e9b492ad10a69ad3d94df52ff69b1beabc8ff');const q90=JSON.parse(raw90);
const exact90=shared.rows.map(x=>{const name=x.kind==='mid'?'mid90-exact.f32':'post90-exact.f32',expected=x.kind==='mid'?'b2e2ee723c093876fb2f2f35a8efedb39dcc14c21821108dc9ced14c5de3046b':'f0ead7233729670775faf13455091fb5d1fc279c7553750e85c05508f8c9bef1';const f=q90.files.find(q=>q.name===name);assert(f&&f.sha256===expected);const z=zlib.inflateSync(Buffer.from(f.data,'base64'));assert.equal(H(z),expected);assert.equal(z.length,x.vertices*12);
const expectedFace=x.kind==='mid'?'d012cef762836fc2b55bdc1bd0ea07a3c76d717493a4bb966f1be9adf3f92536':'a606f1815c6cdbb7acdcc9a7d8be8db98fa946bba810ce07271a407ab7cb6f15';assert.equal(H(payload.get(x.f)),expectedFace);assert.equal(x.fSHA,expectedFace);payload.set(name,z);return {...x,v:name,vSHA:expected}});
assert.equal(exact90.length,2);
const trapManifest=JSON.parse(fs.readFileSync('research/v077-20261229-0100-trap90-absolute-manifest.json')),trapRaw=zlib.inflateSync(Buffer.from(trapManifest.parts.map(n=>fs.readFileSync('research/'+n,'utf8')).join(''),'base64'));assert.equal(H(trapRaw),trapManifest.payloadSha256);assert.equal(H(trapRaw),'977890f613fa16b11e98a70f0500c29c57ff27259096699cd64e2a2a7900b693');const tr=JSON.parse(trapRaw),trapFile=tr.files.find(f=>f.name==='trap90-exact.f32'),trapV=zlib.inflateSync(Buffer.from(trapFile.data,'base64')),trapVHash='5ec0c89977e7cf03b9dfa73fcd560cfecd188e23bdc8114d6212540a0a5211ba',trapF=pack.manifest.rows.find(x=>x.angle===55).trap;
assert.equal(H(trapV),trapVHash);assert.equal(trapV.length,trapF.vertices*12);assert.equal(H(payload.get(trapF.f)),'e85169af3be9532e11457667d83bc119d968095879e87f2d2b1ab03e2cb1def3');assert.equal(trapF.fSHA,'e85169af3be9532e11457667d83bc119d968095879e87f2d2b1ab03e2cb1def3');payload.set('trap90-exact.f32',trapV);exact90.push({...trapF,kind:'trap',v:'trap90-exact.f32',vSHA:trapVHash});payload.set('deltoid-compare.json',Buffer.from(JSON.stringify({repaired:exact90})));
const dir=process.argv[2]||'/tmp/native-lat-field0200',out=process.argv[3]||'/tmp/four90-0330';
const m=JSON.parse(fs.readFileSync(path.join(dir,'manifest.json')));
const read=k=>{const f=m.files[k],b=fs.readFileSync(path.join(dir,f.file));assert.equal(H(b),f.sha256);const C={'<f8':Float64Array,'<f4':Float32Array,'<u4':Uint32Array}[f.dtype];return new C(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength))};
const d={bones90:m.bones90,bulkOffset:m.bulkOffset};
for(const k of ['Y','W','X','pins','owners','sourceIndex','sourceFloat32','faces','bulk'])d[k]=read(k);
for(const k of ['D','r3','e2','e3','r4','e87','r5','r6','r8']){d[k]={index:read(k+'_index')};for(const s of ['static','velocity'])if(m.files[k+'_'+s])d[k][s]=read(k+'_'+s)}
const rig=JSON.parse(fs.readFileSync(path.join(dir,'expected-bones.json')))['90'];
assert.deepEqual(rig,m.bones90);
const oldRig=JSON.parse(fs.readFileSync('research/v077-20261229-0330-original-p90-rig.json')).poses['90'];
assert.deepEqual(rig,oldRig);
const lat=evaluateNativeLat(d,rig,90).f32,latV=Buffer.from(lat.buffer,lat.byteOffset,lat.byteLength),latF=Buffer.from(d.faces.buffer,d.faces.byteOffset,d.faces.byteLength);
const reference=JSON.parse(fs.readFileSync('research/20261230-0230/field-reference-hashes0200.json')).find(x=>x.angle===90);
assert.equal(H(latV),reference.sha);assert.equal(H(latV),'7c7704631c3920f4a9c2363a145a781a91909cef7f441e60db64be7507ac4d50');assert.equal(H(latF),'2418f315928ce002cf3e18abb768ffe835a3d6b8c57db4f1915da4716bc6faff');
payload.set('lat90-certified.f32',latV);payload.set('lat90-certified.u32',latF);
exact90.push({kind:'lat',v:'lat90-certified.f32',f:'lat90-certified.u32',vSHA:H(latV),fSHA:H(latF),vertices:lat.length/3,faces:d.faces.length/3});
assert.equal(new Set(exact90.map(x=>x.kind)).size,4);
fs.mkdirSync(out,{recursive:true});
for(const r of exact90){const v=payload.get(r.v),f=payload.get(r.f);assert.equal(H(v),r.vSHA);assert.equal(H(f),r.fSHA);assert.equal(v.length,r.vertices*12);assert.equal(f.length,r.faces*12);fs.writeFileSync(path.join(out,r.v),v);fs.writeFileSync(path.join(out,r.f),f)}
fs.writeFileSync(path.join(out,'four90.json'),JSON.stringify({rig,rows:exact90}));
console.log('four exact endpoint assets reconstructed',exact90.map(x=>({kind:x.kind,vertices:x.vertices,faces:x.faces,vSHA:x.vSHA,fSHA:x.fSHA})));
