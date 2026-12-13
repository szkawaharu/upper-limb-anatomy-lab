import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {createMaterialPathSampler} from './trap-certified-path-sampler.mjs';
const r='test-results/relief-pack/';
const m=JSON.parse(readFileSync(r+'manifest.json','utf8'));
const sha=b=>createHash('sha256').update(b).digest('hex');
const points=readFileSync(r+'positions.f32le'),faces=readFileSync(r+'faces.u16le');
assert.equal(sha(points),m.dataSha256); assert.equal(sha(faces),m.indexSha256);
assert.equal(points.length,m.angles.length*m.vertices*3*4);
assert.equal(faces.length,m.faces*3*2);
assert.equal(m.releaseEligible,false);
for(let i=0;i<faces.length;i+=2)assert.ok(faces.readUInt16LE(i)<m.vertices);
const width=m.vertices*3;
const knots=m.angles.map((_,i)=>{
  const block=points.subarray(4*i*width,4*(i+1)*width);
  assert.equal(sha(block),m.knotHashes[i]);
  return Array.from({length:width},(_,j)=>block.readFloatLE(j*4));
});
const sampler=createMaterialPathSampler(m.angles,knots);
const check=new Float64Array(width),bytes=Buffer.alloc(width*8);
for(const x of m.probeHashes){
  sampler.sample(x.angle,check);
  for(let i=0;i<width;i++)bytes.writeDoubleLE(check[i],i*8);
  assert.equal(sha(bytes),x.sha256,`different interpolation at ${x.angle}`);
}
console.log('PACKED_RELIEF_VERIFIED '+JSON.stringify({knots:knots.length,probes:m.probeHashes.length,releaseEligible:false}));
