import assert from 'node:assert/strict';
import test from 'node:test';
import {createMaterialPathSampler as make} from './trap-certified-path-sampler.mjs';

const a=[1.123456789,2,3,4,5,6];
const b=[2.54321,4,6,8,10,12];
const c=[3,5,7,9,11,13];
const f=make([15,15.25,16],[a,b,c]);
const at=x=>Array.from(f.sample(x,new Float64Array(6)));
test('returns rounded input exactly at each knot, even after caller mutation',()=>{
  const original=at(15);
  assert.deepEqual(original,a.map(Math.fround));
  assert.deepEqual(at(15.25),b.map(Math.fround));
  assert.deepEqual(at(16),c.map(Math.fround));
  a[0]=900;assert.deepEqual(at(15),original);
});
test('linear interpolation on the exact interval used by numerical tests',()=>{
  const mid=at(15.125);
  assert.deepEqual(mid,at(15).map((v,i)=>(v+at(15.25)[i])/2));
  const near=at(15.25-1e-10);
  assert.ok(near.every((v,i)=>Math.abs(v-at(15.25)[i])<1e-8));
});
test('arbitrary reversal follows identical poses without branch jumps',()=>{
  const trace=[15,15.17,15.25,15.33,15.31,15.25,15.17,15];
  const states=trace.map(at);
  assert.deepEqual(states[0],states[7]);assert.deepEqual(states[1],states[6]);assert.deepEqual(states[2],states[5]);
});
test('rejects unsupported angles and malformed meshes instead of silently falling back',()=>{
  for(const q of [14.999,16.01,NaN,Infinity]) assert.throws(()=>at(q),RangeError);
  assert.throws(()=>make([15,15],[a,b]),RangeError);
  assert.throws(()=>make([15,16],[a,[1,2,3]]),TypeError);
  assert.throws(()=>make([15,16],[c,[1,2,3,4,5,Infinity]]),TypeError);
  assert.throws(()=>f.sample(15,new Float32Array(6)),TypeError);
});
