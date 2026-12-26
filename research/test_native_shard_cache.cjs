const assert=require('node:assert/strict');
const {Cache,validateLayout,bracketShards}=require('./native-shard-cache.js');
(async()=>{
 const C=new Cache(32),A=new Float32Array([1,2,3,4]),B=new Float32Array([5,6,7,8]),D=new Float32Array([9,10,11,12]);let calls=0;
 const [a,b]=await Promise.all([C.load('a',16,()=>{calls++;return A}),C.load('a',16,()=>{calls++;return A})]);assert.equal(a,b);assert.equal(calls,1);assert.deepEqual([...a],[1,2,3,4]);C.pin(['a']);await C.load('b',16,()=>B);await C.load('d',16,()=>D);assert(C.has('a')&&C.has('d')&&!C.has('b'));assert.equal(C.status().peak,32);
 C.pin(['a','d']);await assert.rejects(C.load('b',16,()=>B),/pinned shard/);assert(C.has('a')&&C.has('d'));assert.equal(C.status().bytes,32);
 C.pin([]);await assert.rejects(C.load('bad',16,()=>new Float32Array(3)),/invalid exact shard/);assert(!C.has('bad'));await assert.rejects(C.load('view',16,()=>new Float32Array(20).subarray(0,4)),/invalid exact shard/);assert(!C.has('view'));await C.load('b',16,()=>B);assert(C.has('b'));assert.equal(C.status().pending,0);
 const sha='a'.repeat(64),s=[{start:0,count:3,rawBytes:36,sha,rawSHA:sha,file:'x',bytes:10},{start:3,count:2,rawBytes:24,sha,rawSHA:sha,file:'y',bytes:10}];
 assert(validateLayout(s,5,3));assert.deepEqual(bracketShards(s,2,0,5).map(x=>x.file),['x']);assert.deepEqual(bracketShards(s,2,.4,5).map(x=>x.file),['x','y']);assert.deepEqual(bracketShards(s,2,1,5).map(x=>x.file),['y']);assert.throws(()=>bracketShards(s,4,.5,5),/invalid native/);assert.throws(()=>validateLayout([{...s[0],count:2},s[1]],5,3),/invalid exact shard/);
 console.log('4 bounded cache/integrity-layout/endpoint tests passed');
})().catch(e=>{console.error(e);process.exit(1)});
