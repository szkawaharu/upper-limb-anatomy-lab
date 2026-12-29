/* JointDragEngineV077Edge
 * Direction-locked shoulder drag for direct manipulation.
 *
 * The first meaningful swipe establishes ONE mapping from screen direction to
 * the shoulder's (elevation, elevation-plane) path. That mapping is held until
 * pointer-up. The current pose is never allowed to redefine what the same
 * swipe direction means midway through the gesture.
 *
 * This is a UI/kinematic constraint, not a biomechanical shoulder model.
 */
(function(root){
'use strict';
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const add2=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const sub2=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const dot2=(a,b)=>a[0]*b[0]+a[1]*b[1];
const len2=a=>Math.hypot(a[0],a[1]);
const norm2=a=>{const n=Math.max(len2(a),1e-9);return [a[0]/n,a[1]/n]};
const copy=p=>({...p});

function bounded(v,range){return clamp(v,range[0],range[1])}
function projectPose(pose,field,side,point,project){return project(point(pose,field),side)}

function derivative(pose,f,field,side,point,project,ranges,eps=1){
 const [lo,hi]=ranges[f],a=bounded(pose[f]-eps,[lo,hi]),b=bounded(pose[f]+eps,[lo,hi]);
 if(Math.abs(b-a)<1e-8)return [0,0];
 const A=projectPose({...pose,[f]:a},field,side,point,project),B=projectPose({...pose,[f]:b},field,side,point,project),d=b-a;
 return [(B[0]-A[0])/d,(B[1]-A[1])/d];
}

function poleLock(anchor,side,dir,point,project,ranges){
 const base=projectPose(anchor,'elev',side,point,project),[elo,ehi]=ranges.elev,[plo,phi]=ranges.plane;
 let best=null;
 const probe=12;
 for(const sign of [-1,1]){
  const e=bounded(anchor.elev+sign*probe,[elo,ehi]);
  if(Math.abs(e-anchor.elev)<2)continue;
  for(let plane=plo;plane<=phi+1e-9;plane+=1){
   const q=projectPose({...anchor,elev:e,plane},'elev',side,point,project),v=sub2(q,base),m=len2(v);
   if(m<.05)continue;
   const score=dot2(norm2(v),dir)-Math.abs(plane-anchor.plane)*0.00002;
   if(!best||score>best.score)best={score,plane,sign};
  }
 }
 return best;
}

function rayFromJacobian(anchor,side,dir,point,project,ranges){
 const jE=derivative(anchor,'elev','elev',side,point,project,ranges,1.5);
 const jP=derivative(anchor,'plane','elev',side,point,project,ranges,1.5);
 // Damped least squares. Plane receives stronger damping because at high/low
 // elevation it can mimic an axial-looking roll in screen space.
 const a=dot2(jE,jE)+2.5,b=dot2(jE,jP),c=dot2(jP,jP)+9.0;
 const r0=dot2(jE,dir),r1=dot2(jP,dir),det=a*c-b*b;
 let de=0,dp=0;
 if(Math.abs(det)>1e-9){de=(c*r0-b*r1)/det;dp=(a*r1-b*r0)/det}
 else de=dot2(jE,dir)/(dot2(jE,jE)+2.5);
 if(!Number.isFinite(de))de=0;if(!Number.isFinite(dp))dp=0;
 const m=Math.max(Math.abs(de),Math.abs(dp));
 if(m<1e-7){
  const s=dot2(jE,dir)>=0?1:-1;
  return [s,0];
 }
 return [de/m,dp/m];
}

// A dominant shoulder-elevation stroke must not stall when the
// secondary (plane) coordinate reaches its limit. Clamp the secondary
// independently. A clearly plane-dominant stroke remains plane-dominant.
function lambdaRange(anchor,angleDir,ranges){
 const primary=Math.abs(angleDir[0])>=.60*Math.abs(angleDir[1])?0:1;
 const f=['elev','plane'][primary],d=angleDir[primary];
 if(Math.abs(d)<1e-9)return [0,0];
 const a=(ranges[f][0]-anchor[f])/d,b=(ranges[f][1]-anchor[f])/d;
 return [Math.min(a,b),Math.max(a,b)];
}
function makeTravelTable(lock,point,project,ranges,strokePixels){
 const [lo,hi]=lock.lambdaRange;
 const parts=[-1,1].map(sign=>{
  const end=sign<0?lo:hi,steps=Math.ceil(Math.abs(end)/2),table=[[0,0]];
  let prior=projectPose(poseAt(lock,0,ranges),'elev',lock.side,point,project),dist=0;
  // Follow the projected joint's entire curve, not its projection onto
  // the initial swipe ray (which can turn around at 90°).
  for(let i=1;i<=steps;i++){
   const l=end*i/steps,q=projectPose(poseAt(lock,l,ranges),'elev',lock.side,point,project);
   dist+=Math.max(len2(sub2(q,prior)),Math.abs(end)/steps*.30);
   table.push([l,dist]);prior=q;
  }
  return table;
 });
 const total=parts.reduce((sum,t)=>sum+t[t.length-1][1],0);
 const scale=Math.min(1,strokePixels/Math.max(1,total));
 // Pilot: ease angle progress only at elevation poles, where projected travel degenerates.
 const angleBlend=lock.mode==='pole-plane-lock'?clamp((140-strokePixels)/100,0,.75):0;
 for(const table of parts){
  const last=table[table.length-1],distance=last[1]*scale,endLambda=last[0];
  for(const row of table){
   const angular=endLambda===0?0:distance*(row[0]/endLambda);
   row[1]=(row[1]*scale)*(1-angleBlend)+angular*angleBlend;
  }
 }
 // Only when a wide-viewport stroke has been shortened by the 160px cap,
 // redistribute travel from low-gain intervals to excessively steep ones.
 // Preserve each table's endpoint and original direction. Keep naturally short
 // edge strokes byte-identical; no event-density-dependent filtering.
 if(lock.gainLimited){
  lock.gainGuardMs=0;lock.gainGuardDecisions=[];
  function discreteMax(table){
   const end=table.at(-1)[1],dead=Math.max(.5,lock.deadzonePixels??7);
   const physicalEnd=lock.mode==='pole-plane-lock'&&lock.strokePixels<40?Math.max(end,dead+Math.min(5,end)):Math.max(end,dead+Math.min(12,end));
   let prior={elev:lock.originalElev??lock.anchor.elev,plane:lock.originalPlane??lock.anchor.plane},maxElev=0,maxPlane=0;
   for(let t=1;t<=Math.ceil(physicalEnd)+1;t++){
    let q;if(t<=dead)q={elev:lock.originalElev??lock.anchor.elev,plane:lock.originalPlane??lock.anchor.plane};
    else{const effective=end>0?end*Math.max(0,t-dead)/Math.max(1e-9,physicalEnd-dead):0;q=poseAt(lock,lambdaForTravel(table,effective),ranges)}
    maxElev=Math.max(maxElev,Math.abs(q.elev-prior.elev));if(t>8)maxPlane=Math.max(maxPlane,Math.abs(q.plane-prior.plane));prior=q
   }return {maxElev,maxPlane}
  }
  for(const table of parts){
   const end=table.at(-1)[1],angle=Math.abs(table.at(-1)[0]);if(end<=0||angle<=0||table.length<2)continue;
   const dead=Math.max(.5,lock.deadzonePixels??7);
   const physicalEnd=lock.mode==='pole-plane-lock'&&lock.strokePixels<40?Math.max(end,dead+Math.min(5,end)):Math.max(end,dead+Math.min(12,end));
   const range=Math.max(1e-9,physicalEnd-dead),maxRate=Math.max(2.75,angle/range*1.005);
   const lengths=[],floors=[];
   for(let i=1;i<table.length;i++){lengths.push(table[i][1]-table[i-1][1]);floors.push(Math.abs(table[i][0]-table[i-1][0])*end/range/maxRate)}
   if(lengths.every((v,i)=>v+1e-10>=floors[i]))continue;
   const oldTable=table.map(row=>row.slice());
   let lo=0,hi=1;for(let j=0;j<48;j++){const m=(lo+hi)/2,sum=lengths.reduce((z,v,i)=>z+Math.max(floors[i],m*v),0);if(sum>end)hi=m;else lo=m}
   let acc=0;for(let i=1;i<table.length;i++){acc+=Math.max(floors[i-1],lo*lengths[i-1]);table[i][1]=i===table.length-1?end:acc}
   const t0=performance.now(),old=discreteMax(oldTable),now=discreteMax(table);lock.gainGuardMs+=performance.now()-t0;
   const keep=now.maxElev<=old.maxElev&&now.maxPlane<=old.maxPlane&&(now.maxElev<old.maxElev||now.maxPlane<old.maxPlane);
   if(!keep)for(let i=0;i<table.length;i++)table[i][1]=oldTable[i][1];
   lock.gainGuardDecisions.push({endLambda:table.at(-1)[0],old,now,kept:keep});
  }
 }
 return parts;
}
function lambdaForTravel(table,pixels){
 const last=table[table.length-1];
 if(pixels>=last[1])return last[0];
 let lo=0,hi=table.length-1;
 while(hi-lo>1){const mid=(lo+hi)>>1;if(table[mid][1]<pixels)lo=mid;else hi=mid}
 const a=table[lo],b=table[hi],t=(pixels-a[1])/Math.max(1e-9,b[1]-a[1]);
 return a[0]+t*(b[0]-a[0]);
}

function lockDirection(opts){
 const {anchor,side='right',field='elev',dx=0,dy=0,point,project,ranges,minPixels=7,strokePixels=234,minStrokePixels=120,gainLimited=false}=opts||{};
 if(field!=='elev'||!anchor||typeof point!=='function'||typeof project!=='function'||!ranges?.elev||!ranges?.plane)return null;
 const mag=Math.hypot(dx,dy);if(!Number.isFinite(mag)||mag<minPixels)return null;
 const dir=norm2([dx,dy]),base=projectPose(anchor,field,side,point,project);
 let lockedAnchor=copy(anchor),angleDir,mode='ray',pole=null;
 // Plane is poorly defined close to the arm-down / arm-up pole. Resolve it
 // ONCE from the first swipe direction, then freeze that plane for this drag.
 if(anchor.elev<=10||anchor.elev>=170){
  pole=poleLock(anchor,side,dir,point,project,ranges);
  if(pole){
   lockedAnchor.plane=pole.plane;
   angleDir=[pole.sign,0];
   mode='pole-plane-lock';
  }
 }
 if(!angleDir)angleDir=rayFromJacobian(lockedAnchor,side,dir,point,project,ranges);
 const range=lambdaRange(lockedAnchor,angleDir,ranges);
 const lock={
  version:'0.77.0-short-edge',mode,field,side,
  anchor:lockedAnchor,originalElev:anchor.elev,originalPlane:anchor.plane,
  anchorScreen:base.slice(),deadzonePixels:minPixels,
  initialScreenDir:dir.slice(),firstScreenDir:dir.slice(),refineDistance:mag,straightRefinement:true,
  angleDir:angleDir.slice(),
  lambda:0,
  lambdaRange:range,
  polePlane:pole?.plane??null,strokePixels,minStrokePixels,gainLimited:!!gainLimited
 };
 lock.travelTable=makeTravelTable(lock,point,project,ranges,Math.max(Math.max(mode==='pole-plane-lock'?Math.max(16,Math.min(40,minStrokePixels)):80,Math.min(120,minStrokePixels)),Math.min(420,strokePixels)));
 return lock;
}

function poseAt(lock,lambda,ranges){
 const p={...lock.anchor};
 p.elev=bounded(lock.anchor.elev+lock.angleDir[0]*lambda,ranges.elev);
 p.plane=bounded(lock.anchor.plane+lock.angleDir[1]*lambda,ranges.plane);
 // Sliders are integer degrees; keeping rounding here makes CPU/UI state and
 // rendered state identical and avoids sub-degree feedback oscillation.
 p.elev=Math.round(p.elev);p.plane=Math.round(p.plane);
 return p;
}

// Small straight-stroke correction only. A coalesced fast event and
// integer-rounded early slow event can point ~1 degree apart. Refine the
// initial ray from the same anchor as longer almost-collinear samples
// arrive, then freeze permanently if the user intentionally bends/reverses.
// The locked pole plane and large pose changes are never reinterpreted.
function refineDirection(opts){
 const {lock,anchor,side='right',field='elev',dx=0,dy=0,point,project,ranges,strokePixels=234,finalize=false,current}=opts||{};
 if(!lock||!lock.straightRefinement||!anchor||!current)return lock;
 const mag=Math.hypot(dx,dy);if(mag<.5)return lock;
 const dir=norm2([dx,dy]),first=lock.firstScreenDir||lock.initialScreenDir;
 if(dot2(first,dir)<Math.cos(1.75*Math.PI/180)){lock.straightRefinement=false;return lock}
 if(lock.mode!=='ray'||mag+1e-8<lock.refineDistance||(mag-lock.refineDistance<14&&!finalize))return lock;
 if(dot2(dir,lock.initialScreenDir)>1-1e-10){lock.refineDistance=mag;return lock}
 const candidate=lockDirection({anchor,side,field,dx,dy,point,project,ranges,strokePixels:lock.strokePixels??strokePixels,minStrokePixels:lock.minStrokePixels??120,gainLimited:lock.gainLimited});
 if(!candidate||candidate.mode!==lock.mode){lock.straightRefinement=false;return lock}
 const a=solve({lock:{...lock},current,dx,dy,point,project,ranges}),b=solve({lock:candidate,current,dx,dy,point,project,ranges});
 if(Math.abs(a.elev-b.elev)>3||Math.abs(a.plane-b.plane)>3){lock.straightRefinement=false;return lock}
 candidate.firstScreenDir=first.slice();candidate.refineDistance=mag;candidate.straightRefinement=true;
 return candidate;
}

function targetCost(pose,side,target,point,project){
 const q=projectPose(pose,'elev',side,point,project),d=sub2(q,target);
 return dot2(d,d);
}

function solve(opts){
 const {lock,current,dx=0,dy=0,point,project,ranges}=opts||{};
 if(!lock||!current||lock.field!=='elev'||typeof point!=='function'||typeof project!=='function'||!ranges||!lock.travelTable)return current;
 const travel=dot2([dx,dy],lock.initialScreenDir);
 // Absolute accumulated stroke distance: identical endpoints for sparse and
 // dense events. Returning the finger to its start restores the anchor.
 const dead=Math.max(.5,lock.deadzonePixels??7);
 if(Math.abs(travel)<=dead){lock.lambda=0;return {...current,elev:lock.originalElev??lock.anchor.elev,plane:lock.originalPlane??lock.anchor.plane}}
 const table=lock.travelTable[travel<0?0:1];
 const end=table[table.length-1][1],raw=Math.abs(travel);
 // Preserve physical endpoint and remove the first-lock jump; fixed threshold
 // rather than the first event size keeps sparse/dense endpoints equivalent.
 const physicalEnd=lock.mode==='pole-plane-lock'&&lock.strokePixels<40?Math.max(end,dead+Math.min(5,end)):Math.max(end,dead+Math.min(12,end));
 const effective=end>0 ? end*Math.max(0,raw-dead)/Math.max(1e-9,physicalEnd-dead) : 0;
 const lambda=lambdaForTravel(table,effective);
 const next=poseAt(lock,lambda,ranges);
 lock.lambda=lambda;
 return {...current,elev:next.elev,plane:next.plane};
}
root.JointDragEngineV077Edge=Object.freeze({version:'0.77.0-short-edge',lockDirection,refineDirection,solve});
})(globalThis);
