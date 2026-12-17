/* Research probe only. Verifies exact transfer between previously audited station sets. */
import fs from 'node:fs/promises';
import assert from 'node:assert/strict';
import {createHash,webcrypto} from 'node:crypto';
import {gunzipSync} from 'node:zlib';
import {loadExactReplayStations as dense} from './refined-shoulder-exact-replay-provider.mjs';
import {loadExactReplayStations as sparse} from './refined-shoulder-exact-sparse-replay-provider.mjs';
import {createRefinedCorridorProvider} from './refined-shoulder-corridor-compact-provider.mjs';
const sha=v=>createHash('sha256').update(v).digest('hex');
const read=async f=>fs.readFile(f);
const gunzip=(b,n)=>gunzipSync(b,{maxOutputLength:n});
const folder='refined-corridor-compact-probe-40f8c11e6fe0/';
const bone={p:[0,0,0],rest:[0,0,0],q:[0,0,0,1]};
const base={side:'right',backend:'validated-field',fieldSignature:'fnv1a32-6fa804f7',scale:.00555,sync:true,regularRenderer:true,axial:0,neck:0,actualClavicle:bone,calibratedClavicle:bone,actualScapula:bone,calibratedScapula:bone};
const pose=(elevation,plane)=>({...base,elevation,plane});
const refined=await createRefinedCorridorProvider({baseUrl:'https://example.test/',manifestSha256:'cf0e95151be24640b5ae2010e01fbc1f985fe2d4e0762c75b7fa2754d86096f2',cryptoImpl:webcrypto,gunzip,load:async u=>read(folder+u.pathname.slice(1))});
const t=(await refined.loadPose(pose(17,62))).faces;
const options={url:'https://example.test/bundle.gz',faces:t,cryptoImpl:webcrypto,gunzip};
const [A,B]=await Promise.all([dense({...options,load:()=>read('dense-midstart-shape-touch-fixture.gz')}),sparse({...options,load:()=>read('mid-start-shape-touch-23-fixture.gz')})]);
const listed=JSON.parse(await read('refined-corridor-dense-sparse-exact-compatibility.json'));
const lanes=[A,B];let shared=0;
for(const q of listed.exactUnionStations){
 const [e,p]=q.pose,found=lanes.map(x=>x.peekPose(pose(e,p))).filter(Boolean);
 assert(found.length>=1);
 if(found.length===2){assert.deepEqual(found[0].positions,found[1].positions);shared++;}
 for(const result of found){assert.equal(sha(new Uint8Array(result.positions.buffer)),q.auditedWorldSha256);assert.equal(result.faces,t);}
}
assert.equal(shared,1);
for(const link of listed.refinedOverlaps){
 const [e,p]=link.pose,a=await refined.loadPose(pose(e,p)),b=(link.fixture==='dense'?A:B).peekPose(pose(e,p));
 assert(a&&b);assert.deepEqual(a.positions,b.positions);assert.deepEqual(a.faces,b.faces);
}
for(const q of [pose(23,65),pose(22.001,63),{...pose(17,62),side:'left'},{...pose(23,66),neck:1}])assert(lanes.every(v=>v.peekPose(q)===null));
console.log('10 exact world hashes, 4 shared-geometry comparisons, and unsupported-state guards passed');
