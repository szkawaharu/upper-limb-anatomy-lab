'use strict';
const assert=require('node:assert/strict');
const {test}=require('node:test');
const {build,checkRows,sweptBounds,boxesSeparated,buildBatch,uniformSafeScale}=require('./swept-blend-constraints.js');
const tri=[[0,0,0],[0,1,0],[0,0,1]];
const translate=(t,d)=>t.map(v=>v.map((x,i)=>x+d[i]));
const stationary=(t)=>({start:t,end:t,deviationMm:0});
const field=(d)=>[d,d,d].map(x=>x.slice());
function weight(id,value){return new Map([[id,value]])}
test('stationary separation, fixed variables, and dangerous blend are correctly classified',()=>{
 const a={...stationary(tri),ids:[0,0,0],deltaStart:field([2,0,0]),deltaEnd:field([2,0,0])};
 const b=stationary(translate(tri,[1,0,0]));
 const r=build({a,b});
 assert.equal(r.complete,true);assert.equal(r.certificates.length,1);assert.ok(r.rows.length>0);
 assert.equal(checkRows(r,weight(0,0)).allCertified,true);
 assert.equal(checkRows(r,weight(0,.25)).allCertified,true);
 assert.equal(checkRows(r,weight(0,.5)).allCertified,false);
 assert.equal(checkRows(r,weight(0,1)).allCertified,false);
});
test('endpoint separation alone never certifies an intervening crossing',()=>{
 const a=stationary(tri),b={start:translate(tri,[1,0,0]),end:translate(tri,[-1,0,0]),deviationMm:0};
 const r=build({a,b,maxDepth:4});
 assert.equal(r.complete,false);assert.ok(r.unresolved.length>0);
 assert.equal(checkRows(r,new Map()).rowsSatisfied,true);
 assert.equal(checkRows(r,new Map()).allCertified,false);
 assert.ok(r.unresolved.some(x=>x.lo<=.5&&x.hi>=.5));
});
test('subdivision can certify real moving faces when a single witness cannot cover the interval',()=>{
 const w={"a":{"start":[[0.5739164656028152,0.18818909330293535,0.13381163589656353],[-0.10347770517691969,-0.14392804484814406,0.05443071043118834],[0.3615620411932468,0.5398987566120922,0.06113131027668714]],"end":[[-0.3224801299162209,-0.35496723018586634,-0.3455435617826879],[0.38610523883253334,0.5059492900036275,-0.47477514445781704],[-0.4140470805577934,-0.23348389361053704,-0.29473051177337767]],"deviationMm":0},"b":{"start":[[0.5899201151914895,0.571224599936977,-0.18130441736429925],[0.890376764908433,0.17609469532035293,0.6142135963775217],[1.312200369592756,0.5116818681824953,-0.14687804616987699]],"end":[[-0.4955715131945908,-1.1815147403161972,0.9683606676757336],[-0.3002048185095191,-1.2340440713334828,0.1836491203866899],[0.11154388608410953,-0.8215303616132588,0.7663211764767766]],"deviationMm":0},"certificates":[[0,0.5,0.021939025383986788],[0.5,1,0.48741374705126017]]};
 const coarse=build({a:w.a,b:w.b,maxDepth:0});assert.equal(coarse.complete,false);
 const r=build({a:w.a,b:w.b,maxDepth:3});assert.equal(r.complete,true);
 assert.ok(r.certificates.length>1);
 assert.equal(r.certificates[0].lo,0);assert.equal(r.certificates.at(-1).hi,1);
 for(let i=1;i<r.certificates.length;i++)assert.equal(r.certificates[i-1].hi,r.certificates[i].lo);
});
test('coplanar disjoint faces have valid separating axes and touching faces remain unresolved',()=>{
 const a=stationary([[0,0,0],[1,0,0],[0,1,0]]);
 const b=stationary([[2,0,0],[3,0,0],[2,1,0]]);
 assert.equal(build({a,b}).complete,true);
 const touching=stationary([[1,0,0],[2,0,0],[1,1,0]]);
 assert.equal(build({a,b:touching,maxDepth:2}).complete,false);
});
test('explicit conservative deviation is required and cannot be silently ignored',()=>{
 const a=stationary(tri),b=stationary(translate(tri,[.01,0,0]));
 assert.throws(()=>build({a:{start:tri,end:tri},b}),/deviation/);
 assert.equal(build({a:{...a,deviationMm:.006},b:{...b,deviationMm:.006},maxDepth:2}).complete,false);
 assert.equal(build({a:{...a,deviationMm:.001},b:{...b,deviationMm:.001},maxDepth:2}).complete,true);
});
test('a common variable cancels an exactly common translation and all weights are safe',()=>{
 const a={...stationary(tri),ids:['same','same','same'],deltaStart:field([4,1,0]),deltaEnd:field([0,4,1])};
 const b={...stationary(translate(tri,[1,0,0])),ids:a.ids,deltaStart:a.deltaStart,deltaEnd:a.deltaEnd};
 const r=build({a,b});assert.equal(r.complete,true);assert.equal(r.rows.length,0);
 for(const v of [0,.1,.5,1])assert.equal(checkRows(r,weight('same',v)).allCertified,true);
});
test('fixed vertices, nonfinite data, invalid margins and weights fail closed',()=>{
 const a=stationary(tri),b=stationary(translate(tri,[1,0,0]));
 assert.throws(()=>build({a:{...a,deltaStart:field([1,0,0])},b}),/fixed/);
 assert.throws(()=>build({a:{...a,start:[[NaN,0,0],tri[1],tri[2]]},b}),/triangle/);
 assert.throws(()=>build({a,b,numericReserveMm:0}),/guard/);
 const r=build({a:{...a,ids:[0,null,null]},b});
 assert.throws(()=>checkRows(r,new Map()),/weight/);
 assert.throws(()=>checkRows(r,weight(0,1.01)),/weight/);
 assert.throws(()=>checkRows(r,weight(0,NaN)),/weight/);
});
test('solver tolerance is diagnostic and never an exact pass',()=>{
 const a={...stationary(tri),ids:[0,0,0],deltaStart:field([2,0,0]),deltaEnd:field([2,0,0])};
 const r=build({a,b:stationary(translate(tri,[1,0,0]))});
 assert.equal(checkRows(r,weight(0,0),{tolerance:1e-6}).rowsSatisfied,true);
 assert.equal(checkRows(r,weight(0,0),{tolerance:1e-6}).allCertified,false);
});
test('same blend variable at every subinterval preserves the independently sampled half-space',()=>{
 const w={"a":{"start":[[0.5739164656028152,0.18818909330293535,0.13381163589656353],[-0.10347770517691969,-0.14392804484814406,0.05443071043118834],[0.3615620411932468,0.5398987566120922,0.06113131027668714]],"end":[[-0.3224801299162209,-0.35496723018586634,-0.3455435617826879],[0.38610523883253334,0.5059492900036275,-0.47477514445781704],[-0.4140470805577934,-0.23348389361053704,-0.29473051177337767]],"deviationMm":0},"b":{"start":[[0.5899201151914895,0.571224599936977,-0.18130441736429925],[0.890376764908433,0.17609469532035293,0.6142135963775217],[1.312200369592756,0.5116818681824953,-0.14687804616987699]],"end":[[-0.4955715131945908,-1.1815147403161972,0.9683606676757336],[-0.3002048185095191,-1.2340440713334828,0.1836491203866899],[0.11154388608410953,-0.8215303616132588,0.7663211764767766]],"deviationMm":0},"certificates":[[0,0.5,0.021939025383986788],[0.5,1,0.48741374705126017]]};
 const a={...w.a,ids:[0,1,2],deltaStart:[[.03,.01,0],[-.03,0,0],[0,.02,-.01]],deltaEnd:[[-.025,0,0],[.01,-.03,0],[0,0,.02]]};
 const b={...w.b,ids:[3,4,5],deltaStart:[[.01,-.02,0],[.02,0,.01],[0,.02,-.01]],deltaEnd:[[0,.03,0],[-.01,0,.03],[-.02,0,0]]};
 const r=build({a,b,maxDepth:4});assert.equal(r.complete,true);
 const pose=(s,t,ww)=>s.start.map((v,i)=>v.map((x,k)=>(1-t)*x+t*s.end[i][k]+ww.get(s.ids[i])*((1-t)*s.deltaStart[i][k]+t*s.deltaEnd[i][k])));
 const dot=(a,b)=>a.reduce((q,x,i)=>q+x*b[i],0);
 let state=90210,accepted=0;
 function next(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296;}
 for(let k=0;k<128;k++){
   const ww=new Map(Array.from({length:6},(_,i)=>[i,next()]));
   if(!checkRows(r,ww).allCertified)continue;
   accepted++;
   for(const c of r.certificates)for(let j=0;j<=20;j++){
     const t=c.lo+(c.hi-c.lo)*j/20;
     const A=pose(a,t,ww).map(v=>dot(v,c.axis)),B=pose(b,t,ww).map(v=>dot(v,c.axis));
     assert.ok(Math.min(...B)-Math.max(...A)>=c.guard-1e-11);
   }
 }
 assert.ok(accepted>0);
});
test('far-origin coordinates preserve numeric reserve and partial clip is not an anatomical gate',()=>{
 const a=stationary(translate(tri,[1e8,-1e8,1e8])),b=stationary(translate(a.start,[.000001,0,0]));
 const r=build({a,b,maxDepth:0});assert.equal(r.complete,false);
});

test('swept boxes include fully corrected endpoint positions and supplied curve bounds',()=>{
 const a={...stationary(tri),deviationMm:.1,ids:[0,1,2],deltaStart:field([2,-1,0]),deltaEnd:field([-3,2,1])};
 const box=sweptBounds(a);assert.ok(box.lower[0]<-3.1);assert.ok(box.upper[0]>2.1);
 assert.ok(box.lower[1]<-1.1);assert.ok(box.upper[1]>3.1);
 const b=sweptBounds(stationary(translate(tri,[4,0,0])));
 assert.equal(boxesSeparated(box,b),true);
 assert.equal(boxesSeparated(box,sweptBounds(stationary(translate(tri,[2,0,0])))),false);
});
test('batch pruning, globally shared variables, row provenance and unresolved pair remain explicit',()=>{
 const a={...stationary(tri),ids:[0,0,0],deltaStart:field([2,0,0]),deltaEnd:field([2,0,0])};
 const far=stationary(translate(tri,[5,0,0])),near=stationary(translate(tri,[1,0,0]));
 const collide={start:translate(tri,[1,0,0]),end:translate(tri,[-1,0,0]),deviationMm:0};
 const batch=buildBatch([{id:'far',a,b:far},{id:'near',a,b:near},{id:'baseline-cross',a,b:collide}],{maxDepth:3});
 assert.equal(batch.records[0].broadPhaseSafe,true);
 assert.equal(batch.records[1].broadPhaseSafe,false);
 assert.ok(batch.records[1].rowCount>0);
 assert.equal(batch.complete,false);
 assert.equal(batch.unresolvedPairs.length,1);
 assert.equal(batch.unresolvedPairs[0],'baseline-cross');
 assert.ok(batch.rows.some(r=>r.pairId==='near'));
 assert.equal(checkRows(batch,weight(0,0)).allCertified,false);
 const valid=buildBatch([{id:'far',a,b:far},{id:'near',a,b:near}]);
 assert.equal(checkRows(valid,weight(0,.25)).allCertified,true);
 assert.equal(checkRows(valid,weight(0,1)).allCertified,false);
 assert.throws(()=>buildBatch([{id:0,a,b:near},{id:0,a,b:far}]),/duplicate/);
});
test('a correction that is safe at its final static pose can cross in the middle, so a uniform blend is bounded',()=>{
 const a=stationary(tri),b={start:translate(tri,[1,-2,0]),end:translate(tri,[1,2,0]),deviationMm:0,ids:['b','b','b'],deltaStart:field([0,0,0]),deltaEnd:field([-2,0,0])};
 const end=stationary(translate(b.end,[-2,0,0]));
 assert.equal(build({a,b:end,maxDepth:0}).complete,true);
 const full=build({a,b});
 assert.equal(full.complete,true);
 assert.equal(checkRows(full,weight('b',1)).allCertified,false);
 const bounded=uniformSafeScale(full);
 assert.equal(bounded.certified,true);assert.ok(bounded.scale>0&&bounded.scale<.5);
 assert.equal(checkRows(full,weight('b',bounded.scale)).allCertified,true);
 const collision=stationary(tri);assert.equal(build({a,b:collision,maxDepth:0}).complete,false);
});
test('uniform fallback reports the limiting pair and refuses unresolved baseline',()=>{
 const a=stationary(tri),b={...stationary(translate(tri,[1,0,0])),ids:[0,0,0],deltaStart:field([-2,0,0]),deltaEnd:field([-2,0,0])};
 const q=buildBatch([{id:'guarded',a,b}]);
 const z=uniformSafeScale(q);assert.equal(z.certified,true);assert.equal(z.limitingPair,'guarded');assert.ok(z.scale<.5);
 const bad=buildBatch([{id:'existing-contact',a,b:a}],{maxDepth:0});
 assert.equal(uniformSafeScale(bad).certified,false);
});