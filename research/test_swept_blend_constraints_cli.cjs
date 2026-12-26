'use strict';
const assert=require('node:assert/strict'),{test}=require('node:test');
const {processRequest}=require('./swept-blend-constraints-cli.cjs');
const t=[[0,0,0],[0,1,0],[0,0,1]],u=t.map(v=>[v[0]+1,v[1],v[2]]);
const a={start:t,end:t,deviationMm:0},b={start:u,end:u,deviationMm:0};
test('the NDJSON request handler returns a complete scoped result and exact request id',()=>{
 const r=processRequest({id:'case-1',a,b});
 assert.equal(r.id,'case-1');assert.equal(r.ok,true);assert.equal(r.system.complete,true);assert.equal(r.uniform.certified,true);assert.equal(r.uniform.scale,1);
});
test('batch pair provenance and unresolved baseline remain explicit',()=>{
 const r=processRequest({id:17,pairs:[{id:'far',a,b},{id:'contact',a,b:a}],options:{maxDepth:0}});
 assert.equal(r.system.unresolvedPairs[0],'contact');assert.equal(r.system.complete,false);assert.equal(r.uniform.certified,false);
});
test('ambiguous, invalid, and missing id inputs fail closed',()=>{
 assert.throws(()=>processRequest({a,b}),/stable id/);
 assert.throws(()=>processRequest({id:1,pairs:[],a,b}),/ambiguous/);
 assert.throws(()=>processRequest({id:1,a,b,options:[]}),/invalid options/);
});
