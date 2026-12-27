import assert from "node:assert/strict";
import {createRequire} from "node:module";
import {planSpreadPrewarm as plan} from "./spread-exact-prewarm-plan-v077.mjs";
import {selectExactDisplayPose as select,isCurrentPoseSelection as isCurrent} from "./exact-display-pose-policy-v077.mjs";
const {Cache}=createRequire(import.meta.url)("./native-shard-cache.js");
const scene="right:p90:ax0:neck0",requiredCharts=["trap","mid","post"];
const shardSize=[128,64,64],slot=256;
const frame=(a,opts={})=>({angle:a,sceneKey:scene,manifestVerified:true,completeBracket:true,
 parts:requiredCharts.map((chartId,i)=>({chartId,key:chartId+":"+Math.floor(a/2),rawBytes:shardSize[i]})),...opts});
const config=(lo=0,hi=90,currentAngle=0,slots=12,reserve=2)=>({sceneKey:scene,lo,hi,currentAngle,
 candidates:Array.from({length:hi-lo+1},(_,i)=>frame(lo+i)),requiredCharts,pinned:frame(currentAngle).parts,
 budgetBytes:slot*slots,reserveBytes:slot*reserve,maxPoses:100});
function cacheReady(candidates,cache,sceneKey=scene){
 return candidates.filter(x=>x.sceneKey===sceneKey&&x.manifestVerified&&x.completeBracket&&
  requiredCharts.every(k=>x.parts.some(p=>p.chartId===k))&&x.parts.every(p=>cache.has(p.key)))
 .map(x=>({angle:x.angle,sceneKey:x.sceneKey,completeExact:true,allRequiredChartsVerified:true}));
}
const report={scope:"Synthetic shard metadata and actual bounded cache/selection module only. Historic integer trace is a workload, not measured browser playback; no actual native geometry, network speed, clinical or device acceptance.",cases:[],simulations:[],releaseReady:false};
function test(name,fn){fn();report.cases.push({name,passed:true})}
const cfg=config();const before=JSON.stringify(cfg);const r=plan(cfg);
test("deterministic input untouched",()=>{assert.equal(JSON.stringify(cfg),before);assert.deepEqual(plan(cfg),r)});
test("budget, reserve and exact union",()=>{assert.equal(r.status,"planned");assert(r.plannedBytes+r.reserveBytes<=r.cacheBudget);const allKeys=new Map(cfg.pinned.map(p=>[p.key,p.rawBytes]));for(const a of r.selectedAngles){const f=cfg.candidates.find(x=>x.angle===a);assert(f);for(const p of f.parts)allKeys.set(p.key,p.rawBytes)}assert.equal([...allKeys.values()].reduce((a,b)=>a+b,0),r.plannedBytes);assert.equal(r.notDecodedOrDisplayVerified,true)});
test("no cross-scene/unverified/incomplete bracket",()=>{const x=config(0,90,0,4,1);x.candidates=[frame(0),frame(40,{sceneKey:"left"}),frame(65,{manifestVerified:false}),frame(80,{completeBracket:false}),frame(70,{parts:[frame(70).parts[0]]}),frame(20)];const p=plan(x);assert.deepEqual(p.selectedAngles,[20])});
test("conflicting shard costs rejected",()=>{const x=config();x.candidates[1]={...x.candidates[1],parts:[{...x.candidates[1].parts[0],rawBytes:999},...x.candidates[1].parts.slice(1)]};assert.throws(()=>plan(x),/conflicting/)});
test("duplicate exact angle rejected",()=>{const x=config();x.candidates.push(frame(40));assert.throws(()=>plan(x),/duplicate/)});
test("current bracket cannot become unpinned",()=>{const x=config();x.pinned=[];assert.equal(plan(x).reason,"current decoded bracket not pinned")});
test("pinned reserve overflow fails without load",()=>{const x=config(0,90,0,3,3);const p=plan(x);assert.equal(p.status,"blocked");assert.deepEqual(p.loadKeys,[])});
test("empty and degenerate range",()=>{const x=config(30,30,30);assert.equal(plan(x).selectedAngles.length,0);assert.equal(plan(x).finalVirtualGap,0)});
test("limit exact pose count",()=>{const x=config();x.maxPoses=3;assert.equal(plan(x).selectedAngles.length,3)});
test("zero increment shares all three parts",()=>{assert(r.poses.some(p=>p.incrementalBytes===0));assert(r.poses.filter(p=>p.incrementalBytes===0).every(p=>p.requiredKeys.length===3))});
test("invalid numeric input rejected",()=>{for(const m of [{lo:NaN},{budgetBytes:Infinity},{reserveBytes:-1},{currentAngle:91},{maxPoses:-1},{requiredCharts:["trap","trap"]}])assert.throws(()=>plan({...cfg,...m}))});
const cache=new Cache(cfg.budgetBytes),keyMap=new Map(cfg.candidates.flatMap(c=>c.parts).map(p=>[p.key,p.rawBytes]));
cache.pin(cfg.pinned.map(p=>p.key));
for(const p of cfg.pinned)cache.insert(p.key,new Float32Array(p.rawBytes/4),p.rawBytes);
const exact=(requested,displayed,available,moving=true,generation=1)=>select({requested:{angle:requested,sceneKey:scene,generation},displayed:{angle:displayed,sceneKey:scene},available,moving,nowMs:1000,lastCommitMs:800});
test("planned frames not automatically ready",()=>{assert.equal(exact(44,0,cacheReady(cfg.candidates,cache)).displayedAngle,1);assert(!cacheReady(cfg.candidates,cache).some(p=>p.angle===44))});
const chosen=r.poses.find(p=>p.angle===45);assert(chosen);
cache.pin([...r.pinnedKeys,...r.loadKeys]);
for(const key of chosen.requiredKeys.slice(0,-1)){const b=keyMap.get(key);cache.insert(key,new Float32Array(b/4),b)}
test("one missing chart prevents exact frame",()=>{assert(!cacheReady(cfg.candidates,cache).some(p=>p.angle===45));assert.notEqual(exact(45,0,cacheReady(cfg.candidates,cache)).action,"final")});
for(const key of r.loadKeys){if(cache.has(key))continue;const b=keyMap.get(key);cache.insert(key,new Float32Array(b/4),b)}
test("fully loaded planned shards stay within cache and reserve",()=>{assert.equal(cache.bytes,r.plannedBytes);assert(cache.bytes+cfg.reserveBytes<=cfg.budgetBytes);assert(r.selectedAngles.every(a=>cacheReady(cfg.candidates,cache).some(p=>p.angle===a)))});
test("ready final always preferred",()=>{assert.equal(exact(45,0,cacheReady(cfg.candidates,cache)).action,"final")});
test("release waits for exact target and rejects stale generation",()=>{const available=cacheReady(cfg.candidates,cache);assert.equal(exact(74,0,available,false).action,"wait");const p=exact(74,0,available,true,3);assert.equal(p.action,"intermediate");assert(!isCurrent(p,{angle:74,sceneKey:scene,generation:4},true));assert(!isCurrent(p,{angle:74,sceneKey:scene,generation:3},false))});
const oldTrace=[0,9,19,28,37,46,56,65,74,57,47,38,29,20,10,0],otherTraces=[
 {name:"historic wide forward/reverse",trace:oldTrace,lo:0,hi:90,start:0},
 {name:"44-degree forward/reverse",trace:[0,11,22,39,44,35,22,11,0],lo:0,hi:45,start:0},
 {name:"high start and reversal",trace:[80,76,67,58,49,40,55,70,88,90,78],lo:40,hi:90,start:80},
 {name:"small near-center",trace:[40,41,42,43,44,43,42,41,40],lo:0,hi:90,start:40}
];
function simulate(trace,start,angles){let displayed=start,lag=[],frames=[];for(let i=0;i<trace.length;i++){const a=trace[i],p=exact(a,displayed,angles.map(angle=>({angle,sceneKey:scene,completeExact:true,allRequiredChartsVerified:true})),true,i);if(p.action!=="wait"){assert(angles.includes(p.displayedAngle));if(p.action==="intermediate")assert(p.displayedAngle>Math.min(displayed,a)&&p.displayedAngle<Math.max(displayed,a));displayed=p.displayedAngle}lag.push(Math.abs(a-displayed));frames.push(displayed)}return{worstLag:Math.max(...lag),meanLag:lag.reduce((a,b)=>a+b,0)/lag.length,displayed:frames}}
function nearPlan(c){const keys=new Map(c.pinned.map(p=>[p.key,p.rawBytes])),angles=[c.currentAngle],max=c.budgetBytes-c.reserveBytes;for(const f of [...c.candidates].sort((a,b)=>Math.abs(a.angle-c.currentAngle)-Math.abs(b.angle-c.currentAngle)||a.angle-b.angle)){if(angles.includes(f.angle))continue;const cost=f.parts.filter(p=>!keys.has(p.key)).reduce((a,p)=>a+p.rawBytes,0);if([...keys.values()].reduce((a,b)=>a+b,0)+cost>max)continue;for(const p of f.parts)keys.set(p.key,p.rawBytes);angles.push(f.angle)}return {angles,bytes:[...keys.values()].reduce((a,b)=>a+b,0)}}
for(const x of otherTraces){const c=config(x.lo,x.hi,x.start),p=plan(c),near=nearPlan(c);const spread=simulate(x.trace,x.start,[x.start,...p.selectedAngles]);const close=simulate(x.trace,x.start,near.angles);assert.equal(p.plannedBytes,near.bytes);const h=plan({...c,nearRadius:2,localBudgetBytes:slot*4});const h4=plan({...c,nearRadius:4,localBudgetBytes:slot*4});assert(h.plannedBytes===p.plannedBytes&&h4.plannedBytes===p.plannedBytes);report.simulations.push({name:x.name,requests:x.trace,cacheBytes:p.plannedBytes,spreadOrder:p.selectedAngles,spread,near:close,hybrid2:{localBytes:h.localAddedBytes,...simulate(x.trace,x.start,[x.start,...h.selectedAngles])},hybrid4:{localBytes:h4.localAddedBytes,...simulate(x.trace,x.start,[x.start,...h4.selectedAngles])}})}
assert(report.simulations[0].spread.worstLag<report.simulations[0].near.worstLag);
test('local seed respects its cap and latest target reserve',()=>{const c=config(0,90,40),p=plan({...c,nearRadius:4,localBudgetBytes:slot*2});assert(p.localAddedBytes<=slot*2);assert(p.plannedBytes+p.reserveBytes<=p.cacheBudget)});
test('narrow local trace tradeoff resolved without increasing budget',()=>{const n=report.simulations[3];assert(n.hybrid2.worstLag<n.spread.worstLag);assert.equal(n.hybrid4.worstLag,n.near.worstLag)});
test('invalid local policy rejected',()=>{assert.throws(()=>plan({...cfg,nearRadius:-1}));assert.throws(()=>plan({...cfg,localBudgetBytes:-1}));});
for(let seed=0;seed<120;seed++){const lo=seed%20,hi=lo+15+seed%70,cur=lo+seed%(hi-lo+1),c=config(lo,hi,cur,3+seed%20,1),p=plan({...c,nearRadius:seed%5,localBudgetBytes:slot*2});assert(p.localAddedBytes<=slot*2);assert(p.status==="planned"&&p.plannedBytes+p.reserveBytes<=p.cacheBudget);assert(p.selectedAngles.every(a=>a>=lo&&a<=hi&&a!==cur));assert.equal(new Set(p.selectedAngles).size,p.selectedAngles.length);assert(p.finalVirtualGap<=p.initialVirtualGap);assert(p.finalGapSquareSum<=p.initialGapSquareSum);}
report.deterministicBudgetCases=120;
console.log("V077_SPREAD_PREWARM_PLAN "+JSON.stringify(report));