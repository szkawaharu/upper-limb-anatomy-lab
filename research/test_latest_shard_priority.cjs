'use strict';
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const {Cache}=require(path.resolve(__dirname,'native-shard-cache.js'));
const source=fs.readFileSync(path.resolve(__dirname,'latest-native-priority.js'),'utf8');
const tick=()=>new Promise(r=>setImmediate(r));
function harness(){
 const cache=new Cache(48*1024*1024),calls=[],prom=new Map(),commits=[],g={wanted:null,error:null,running:false,fetches:0,obsolete:0};
 let current=[],wanted=[],angle=0,body=0,display='';
 const key=s=>s.file+'#'+s.rawSHA;
 const descriptor=(id,bytes=1024*1024)=>[{m:{freeStride:3}}, {file:id,rawSHA:id,rawBytes:bytes}];
 const target=()=>({e:angle,valid:true});
 const pin=()=>{cache.pin([...current,...wanted].map(([d,s])=>key(s)));return wanted};
 const ready=()=>wanted.every(([d,s])=>cache.has(key(s)));
 const ctx=vm.createContext({Map,Set,Math,gate1530:g,lazy1030Cache:cache,lazy1030Pin:pin,gate1530Target:target,lazy1030Ready:ready,lazy1030Key:key,
 gate1530Commit(){assert(ready());current=wanted;body=angle;commits.push(angle);g.wanted=null;pin()},
 fast2030Decode(s){calls.push(s.file);return new Promise((res,rej)=>prom.set(s.file,{res:()=>res(new Float32Array(s.rawBytes/4)),rej}))},settings:{get elev(){return body}},$(){return{set textContent(v){display=v}}},request(){},gate1530Pump:null});
 vm.runInContext(source,ctx);
 function ask(a,ds){angle=a;wanted=ds;g.wanted=a;g.error=null;pin();ctx.gate1530Pump()}
 return{ask,descriptor,cache,calls,prom,commits,g,display:()=>display,body:()=>body,done:async id=>{prom.get(id).res();await tick()},fail:async id=>{prom.get(id).rej(new Error('integrity failure'));await tick()}}
}
test('latest target starts before stale request finishes; stale data not committed or cached',async()=>{
 const h=harness(),a=h.descriptor('a'),b=h.descriptor('b');
 h.ask(10,[a]);h.ask(20,[b]);assert.deepEqual(h.calls,['a','b']);
 await h.done('b');assert.deepEqual(h.commits,[20]);await h.done('a');assert.deepEqual(h.commits,[20]);assert.equal(h.cache.has('a#a'),false);assert.equal(h.g.obsoleteDiscard,1);
});
test('decoded transient byte and parallel limits; all required shards before commit',async()=>{
 const h=harness();let ds=Array.from({length:9},(_,i)=>h.descriptor('s'+i,3*1024*1024));h.ask(1,ds);
 assert.equal(h.calls.length,6);assert(h.g.inFlightPeak<=20*1024*1024);assert(h.g.activePeak<=8);
 for(let i=0;i<9;i++){await h.done('s'+i);if(i<8)assert.deepEqual(h.commits,[])}
 assert.deepEqual(h.commits,[1]);assert(h.cache.peak<=48*1024*1024);
});
test('required corruption holds old body; new request retries and commits only good data',async()=>{
 const h=harness(),a=h.descriptor('a'),b=h.descriptor('b');
 h.ask(10,[a]);await h.done('a');h.ask(20,[b]);await h.fail('b');assert.equal(h.body(),10);assert.match(h.g.error,/integrity/);assert.match(h.display(),/失敗/);
 h.ask(20,[b]);assert.deepEqual(h.calls,['a','b','b']);await h.done('b');assert.deepEqual(h.commits,[10,20]);
});
test('stale corruption does not block latest; repeated request deduplicates in flight',async()=>{
 const h=harness(),a=h.descriptor('a'),b=h.descriptor('b');
 h.ask(1,[a]);h.ask(2,[b]);h.ask(2,[b]);assert.deepEqual(h.calls,['a','b']);await h.fail('a');assert.equal(h.g.error,null);await h.done('b');assert.deepEqual(h.commits,[2]);assert.equal(h.g.obsoleteErrors,1);
});
