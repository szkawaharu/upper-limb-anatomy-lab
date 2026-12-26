'use strict';
const {test}=require('node:test'),assert=require('node:assert/strict'),{select,plan}=require('./exact-anchor-preview.js');
test('preview selects only a complete verified anchor, with bounded error and hysteresis',()=>{
 assert.equal(select(14,0,[0,7.5,15,22.5]),15);
 assert.equal(select(14,0,[0,7.5,22.5]),null);
 assert.equal(select(11.3,7.5,[7.5,15]),null);
 assert.equal(select(13,7.5,[7.5,15]),15);
 assert.equal(select(83.1,90,[75,82.5,90]),82.5);
 assert.equal(select(90,90,[90]),null);
 assert.throws(()=>select(NaN,0,[0]));
});
test('all anchors deduplicate exact shard keys and leave target reserve',()=>{
 const a={file:'a',rawBytes:3},b={file:'b',rawBytes:2};const p=plan([0,10],e=>e===0?[[1,a]]:[[1,a],[2,b]],s=>s.file,12,5);
 assert.equal(p.bytes,5);assert.equal(p.unique.size,2);
 assert.throws(()=>plan([0,10],e=>e===0?[[1,a]]:[[1,a],[2,b]],s=>s.file,9,5),/reserve/);
 assert.throws(()=>plan([0,10],e=>[[1,{file:'same',rawBytes:e+1}]],s=>s.file,100,5),/conflicting/);
});
