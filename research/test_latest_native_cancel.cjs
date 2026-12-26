'use strict';
const {test}=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),{Cache}=require('./native-shard-cache.js');
const src=fs.readFileSync(path.join(__dirname,'latest-native-cancel.js'),'utf8'),tick=()=>new Promise(r=>setImmediate(r));
function setup(){
 const cache=new Cache(48*1024*1024),jobs=[],commits=[],g={wanted:null,error:null,running:false,fetches:0,obsolete:0};let current=[],wanted=[],angle=0,body=0,display='';
 const key=s=>s.file+'#'+s.rawSHA,ds=(id,bytes=1024*1024)=>[{m:{freeStride:3}},{file:id,rawSHA:id,rawBytes:bytes}];
 const target=()=>({e:angle,valid:true}),pin=()=>{cache.pin([...current,...wanted].map(([d,s])=>key(s)));return wanted},ready=()=>wanted.every(([d,s])=>cache.has(key(s)));
 const ctx=vm.createContext({Map,Set,Math,gate1530:g,lazy1030Cache:cache,lazy1030Pin:pin,gate1530Target:target,lazy1030Ready:ready,lazy1030Key:key,gate1530Pump:null,
 gate1530Commit(){assert(ready());current=wanted;body=angle;commits.push(angle);g.wanted=null;pin()},
 fast2030Decode(s){const j={key:s.file,bytes:s.rawBytes,cancels:0};jobs.push(j);const p=new Promise((res,rej)=>{j.ok=()=>res(new Float32Array(s.rawBytes/4));j.bad=()=>rej(new Error('integrity failure'));j.ack=()=>{let e=Error('obsolete');e.name='AbortError';rej(e)}});p.cancel=()=>j.cancels++;return p;},settings:{get elev(){return body}},$(){return{set textContent(v){display=v}}}});
 vm.runInContext(src,ctx);
 function ask(a,items){angle=a;wanted=items;g.wanted=a;g.error=null;ctx.cancel1200Obsolete(target());ctx.gate1530Pump()}
 return {cache,g,jobs,commits,ds,ask,body:()=>body,display:()=>display,ok:async i=>{jobs[i].ok();await tick()},ack:async i=>{jobs[i].ack();await tick()},bad:async i=>{jobs[i].bad();await tick()}};
}
test('obsolete request stays in budget until ACK, then newest starts',async()=>{
 const h=setup(),a=h.ds('a',16*1024*1024),b=h.ds('b',16*1024*1024);h.ask(1,[a]);h.ask(2,[b]);assert.equal(h.jobs.length,1);assert.equal(h.jobs[0].cancels,1);assert.equal(h.g.inFlightBytes,16*1024*1024);await h.ack(0);assert.equal(h.jobs.length,2);assert.equal(h.g.cancelled,1);assert.equal(h.g.error,null);await h.ok(1);assert.deepEqual(h.commits,[2]);assert(h.g.inFlightPeak<=20*1024*1024);
});
test('target returns to cancelling shard, ACK does not misclassify as failure',async()=>{
 const h=setup(),a=h.ds('a'),b=h.ds('b');h.ask(1,[a]);h.ask(2,[b]);h.ask(1,[a]);assert.equal(h.jobs[0].cancels,1);assert.equal(h.jobs[1].cancels,1);await h.ack(0);assert.equal(h.g.error,null);assert.equal(h.jobs[2].key,'a');await h.ok(2);assert.equal(h.body(),1);await h.ack(1);assert.equal(h.g.error,null);assert.deepEqual(h.commits,[1]);
});
test('late complete stale shard discarded, target remains intact',async()=>{
 const h=setup(),a=h.ds('a'),b=h.ds('b');h.ask(1,[a]);h.ask(2,[b]);await h.ok(0);assert(!h.cache.has('a#a'));await h.ok(1);assert.deepEqual(h.commits,[2]);assert.equal(h.g.error,null);
});
test('actual required bad data still holds complete prior body; retry',async()=>{
 const h=setup(),a=h.ds('a'),b=h.ds('b');h.ask(1,[a]);await h.ok(0);h.ask(2,[b]);await h.bad(1);assert.equal(h.body(),1);assert.match(h.g.error,/integrity/);h.ask(2,[b]);await h.ok(2);assert.deepEqual(h.commits,[1,2]);assert(!h.g.error);
});
