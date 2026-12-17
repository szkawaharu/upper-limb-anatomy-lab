import fs from 'node:fs/promises';
import assert from 'node:assert/strict';
import {createHash,webcrypto} from 'node:crypto';
import {gunzipSync} from 'node:zlib';
import {loadExactReplayStations} from './refined-shoulder-exact-replay-provider.mjs';
import {createRefinedCorridorProvider} from './refined-shoulder-corridor-compact-provider.mjs';
const p='refined-corridor-compact-probe-40f8c11e6fe0/';
const q={p:[0,0,0],rest:[0,0,0],q:[0,0,0,1]};
const common={side:'right',backend:'validated-field',fieldSignature:'fnv1a32-6fa804f7',scale:.00555,sync:true,regularRenderer:true,axial:0,neck:0,actualClavicle:q,calibratedClavicle:q,actualScapula:q,calibratedScapula:q};
const pose=(elevation,plane)=>({...common,elevation,plane});
const gunzip=(b,n)=>gunzipSync(b,{maxOutputLength:n});
const a=await createRefinedCorridorProvider({baseUrl:'https://example.test/',manifestSha256:'cf0e95151be24640b5ae2010e01fbc1f985fe2d4e0762c75b7fa2754d86096f2',cryptoImpl:webcrypto,gunzip,
 load:async(url)=>fs.readFile(p+url.pathname.slice(1))});
const x=await a.loadPose(pose(17,61)),y=await a.loadPose(pose(20,62));
const r=await loadExactReplayStations({url:'https://example.test/bundle',faces:x.faces,cryptoImpl:webcrypto,gunzip,
 load:async()=>fs.readFile('dense-midstart-shape-touch-fixture.gz')});
const world=[
 [
  13,
  59,
  "ec7083fe7b03eecdfebe206d53a79ba7a0cb99f85952564888b67c323a6bf393"
 ],
 [
  15,
  60,
  "0cdf6f4caa358b7a97fa970f6d41af2e912c8c55d6cc180a3da84f3f07b10dc6"
 ],
 [
  16,
  60,
  "f57467694659a9003d735863b4426acf4b6353947641218bf85f54d3e2517cac"
 ],
 [
  17,
  61,
  "5d7e067608f9464afd61e16e7a9b2544472cf119a47d5f98ba4ba3e093baddd4"
 ],
 [
  22,
  63,
  "d0e1c4913eed27324c76738f3bab2ca731e24d77bbcfb771a3ef9d0602e8e564"
 ],
 [
  20,
  62,
  "a018c6d8ae97bfcd8f43e414cd94ecf763890867901b045c75c5918701464442"
 ],
 [
  14,
  59,
  "438443523087c6d522ea64c5d9d4b10cece507582bf7b70f50226ddbadff7248"
 ]
];
for(const [e,p,sha] of world){
 const out=r.peekPose(pose(e,p));
 assert(out&&sha===createHash('sha256').update(new Uint8Array(out.positions.buffer)).digest('hex'),[e,p]);
}
for(const [e,p,g] of [[17,61,x],[20,62,y]])assert.deepEqual(r.peekPose(pose(e,p)).positions,g.positions);
assert.equal(r.peekPose(pose(16.01,60)),null);
assert.equal(r.peekPose({...pose(13,59),actualClavicle:{...q,q:[]}}),null);
assert.equal(r.peekPose({...pose(13,59),side:'left'}),null);
const wrong=x.faces.slice();wrong[0]^=1;
await assert.rejects(loadExactReplayStations({url:'https://example.test/bundle',faces:wrong,cryptoImpl:webcrypto,gunzip,load:async()=>{throw Error('wrong stage');}}),/topology checksum mismatch/);
console.log('7 exact audited world hashes, 2 shared poses bit-identical, unsupported states and changed faces rejected');
