import {test} from 'node:test';
import assert from 'node:assert/strict';
import {createHash,webcrypto} from 'node:crypto';
import {gzipSync,gunzipSync} from 'node:zlib';
import {createRefinedCorridorProvider,fetchBoundedBytes} from './refined-shoulder-corridor-compact-provider.mjs';
const hash=x=>createHash('sha256').update(x).digest('hex');
const face=Buffer.alloc(12);face.writeUInt32LE(1,4);face.writeUInt32LE(2,8);
const f={p:[1,2,3],rest:[4,5,6],q:[0,0,0,1]};
const req={side:'right',fieldSignature:'fnv1a32-6fa804f7',scale:.00555,backend:'validated-field',sync:true,regularRenderer:true,axial:0,neck:0,actualClavicle:f,calibratedClavicle:f,actualScapula:f,calibratedScapula:f,elevation:17,plane:61};
function fixture(mutate=()=>{}){
 const b=new Map([['faces.u32le',face]]);
 const m={schema:'shoulder-corridor-probe-v1',releaseEligible:false,fieldSignature:req.fieldSignature,scale:req.scale,center:[1,2,3],vertices:3,triangles:1,topology:{file:'faces.u32le',sha256:hash(face)},elevations:[17,18],rows:[]};
 for(let i=0;i<2;i++){m.rows[i]=[];for(let j=0;j<2;j++){
  const raw=Buffer.alloc(72);for(let k=0;k<9;k++)raw.writeDoubleLE(100*i+10*j+k,8*k);
  const zip=gzipSync(raw);
  const file='pose-'+i+'-'+j+'.f64le.gz';b.set(file,zip);
  m.rows[i].push({plane:[[61,62],[62,64]][i][j],file,gzipSha256:hash(zip),rawSha256:hash(raw),gzipBytes:zip.length});
 }}
 mutate(m,b);
 const raw=Buffer.from(JSON.stringify(m));b.set('manifest.json',raw);
 const calls=new Map();
 const opts={baseUrl:'https://example.test/probe/',manifestSha256:hash(raw),cryptoImpl:webcrypto,cacheFrames:4,
   load:async(url,max)=>{assert.equal(url.origin,'https://example.test');const n=url.pathname.split('/').at(-1);calls.set(n,(calls.get(n)||0)+1);const v=b.get(n);if(!v||v.length>max)throw Error('load rejected');return v;},
   gunzip:(x,max)=>gunzipSync(x,{maxOutputLength:max})};
 return {opts,calls,b};
}
test('exact endpoints, slanted-grid midpoint, simultaneous load and reuse',async()=>{
 const {opts,calls}=fixture();const p=await createRefinedCorridorProvider(opts);
 assert.equal(p.peekPose(req),null);
 const lo=await p.loadPose(req);
 assert.deepEqual(p.peekPose(req),lo);
 assert.deepEqual([...lo.faces],[0,1,2]);assert.deepEqual([...lo.tile],[0,0]);assert.equal(lo.positions[0],1);
 assert.equal(calls.get('pose-1-1.f64le.gz'),undefined);
 const mid={...req,elevation:17.5,plane:62.25};
 assert.equal(p.peekPose(mid),null);
 const [x,y]=await Promise.all([p.loadPose(mid),p.loadPose(mid)]);
 assert.deepEqual(p.peekPose(mid),x);
 assert.deepEqual(x,y);assert.equal(x.positions[0],1+55*.00555);assert.equal(x.poseKey,'17.5,62.25');assert.equal(x.diagnosticOnly,true);
 for(const n of ['faces.u32le','pose-0-0.f64le.gz','pose-0-1.f64le.gz','pose-1-0.f64le.gz','pose-1-1.f64le.gz'])assert.equal(calls.get(n),1);
 const hi=await p.loadPose({...req,elevation:18,plane:64,actualClavicle:{...f,q:[0,0,0,-1]}});
 assert.equal(hi.positions[0],1+110*.00555);assert.equal(calls.get('pose-1-1.f64le.gz'),1);
});
test('unsupported state returns null without any asset I/O',async()=>{
 const {opts,calls}=fixture();const p=await createRefinedCorridorProvider(opts);
 for(const diff of [{side:'left'},{scale:1},{axial:.01},{neck:1},{plane:60},{plane:NaN},{elevation:18.0001},{sync:false},{regularRenderer:false},{actualScapula:{...f,p:[0,2,3]}}])assert.equal(await p.loadPose({...req,...diff}),null);
 assert.deepEqual([...calls],[['manifest.json',1]]);
});
test('invalid manifest, topology, gzip, and raw are not accepted',async()=>{
 let x=fixture();await assert.rejects(createRefinedCorridorProvider({...x.opts,manifestSha256:'0'.repeat(64)}));
 await assert.rejects(createRefinedCorridorProvider({...x.opts,baseUrl:'https://example.test/probe'}));
 for(const m of [
  (m,b)=>b.set('faces.u32le',Buffer.alloc(12)),
  (m,b)=>b.get('pose-0-0.f64le.gz')[0]^=255,
  (m)=>m.rows[0][0].rawSha256='0'.repeat(64)
 ]){
  const {opts}=fixture(m);assert.equal(await (await createRefinedCorridorProvider(opts)).loadPose(req),null);
 }
});
test('bounded fetch rejects oversized responses even without length header',async()=>{
 const payload=new Uint8Array([1,2,3,4]);
 assert.deepEqual(await fetchBoundedBytes('https://example.test',4,{fetcher:()=>new Response(payload)}),payload);
 await assert.rejects(fetchBoundedBytes('https://example.test',3,{fetcher:()=>new Response(payload)}),/too large/);
});
function compactify(m,b){
 m.schema='shoulder-corridor-probe-v2';
 const f=gzipSync(b.get(m.topology.file));
 m.topology.file='faces.u32le.gz';
 m.topology.gzipSha256=hash(f);m.topology.gzipBytes=f.length;b.set(m.topology.file,f);
 const anchor=gunzipSync(b.get('pose-0-0.f64le.gz'));
 for(const [i,row] of m.rows.entries())for(const [j,p] of row.entries()){
  if(i===0&&j===0){p.codec='plain';continue;}
  const raw=gunzipSync(b.get(p.file)),d=Buffer.alloc(raw.length),n=raw.length/8;
  for(let pos=0;pos<n;pos++)for(let k=0;k<8;k++)d[k*n+pos]=raw[pos*8+k]^anchor[pos*8+k];
  const g=gzipSync(d);p.gzipBytes=g.length;p.gzipSha256=hash(g);p.codec='base-xor-byte-transpose';b.set(p.file,g);
 }
}
test('compact mode: pinned base read once, exact reconstructed vertices and faces',async()=>{
 const {opts,calls}=fixture(compactify),p=await createRefinedCorridorProvider(opts);
 const hi=await p.loadPose({...req,elevation:18,plane:64});
 assert.equal(hi.positions[0],1+110*.00555);
 const cfg={...req,elevation:17.5,plane:62.25};
 const mid=await p.loadPose(cfg);assert.equal(mid.positions[0],1+55*.00555);
 assert.deepEqual([...mid.faces],[0,1,2]);assert.deepEqual(mid,p.peekPose(cfg));
 assert.equal(calls.get('pose-0-0.f64le.gz'),1);assert.equal(calls.get('faces.u32le.gz'),1);
});
test('compact mode: malformed base checksum or wrong per-pose encoding is rejected',async()=>{
 const z=fixture((m,b)=>{compactify(m,b);b.get('pose-0-0.f64le.gz')[0]^=0xff;});
 const p=await createRefinedCorridorProvider(z.opts);
 assert.equal(await p.loadPose({...req,elevation:18,plane:64}),null);
 const w=fixture((m,b)=>{compactify(m,b);m.rows[1][1].codec='plain';});
 await assert.rejects(createRefinedCorridorProvider(w.opts),/encoding/);
});
test('bounded preparation accepts only exact supported integer stations, with no display permission',async()=>{
 const {opts,calls}=fixture(compactify),p=await createRefinedCorridorProvider(opts);
 const n=calls.size;
 for(const keys of [[],[[17.5,62]],[[17,65]],[[17,61],[18,61]],Array(5).fill([17,61])]){
  assert.equal(await p.prepareExactStations(keys),false);
  assert.equal(calls.size,n);
 }
 assert.equal(await p.prepareExactStations([[17,61],[17,62],[18,62],[18,64]]),true);
 assert.equal(p.peekPose({...req,side:'left'}),null);
 assert.equal(p.peekPose({...req,actualScapula:{...f,p:[0,2,3]}}),null);
 const got=p.peekPose({...req,elevation:17.5,plane:62.25});
 assert(got);assert.equal(got.positions[0],1+55*.00555);
 assert.equal(calls.get('pose-0-0.f64le.gz'),1);
 assert.equal(calls.get('faces.u32le.gz'),1);
});
