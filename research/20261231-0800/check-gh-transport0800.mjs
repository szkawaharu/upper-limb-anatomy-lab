import fs from 'node:fs';
import assert from 'node:assert/strict';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js','research/20261231-0800/gh-transport0800.js'])await import('../../'+p);
const fixture=JSON.parse(fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),source=JSON.parse(fs.readFileSync('research/20261231-0800/gh-transport-curves0800.json')),M=AnatomyMath;
const n=rig.pose({elev:0,plane:0,axial:0}),model=GHTransport0800.make(fixture.landmarks,n,source),ref=JSON.parse(fs.readFileSync('../../work0800/results/gh-transport-dense0800.json')).rows.filter(x=>x.mode==='transportNeutral'&&x.landmark==='AC');
let max=0,manualMax=0,neutralMax=0,maxNeighbor=0,maxPlane=0,rows=[];
const dq=(a,b)=>Math.min(M.len(a.map((v,j)=>v-b[j])),M.len(a.map((v,j)=>v+b[j]))); // quaternion comparison below uses full 4 components
const qdiff=(a,b)=>Math.min(Math.hypot(...a.map((v,j)=>v-b[j])),Math.hypot(...a.map((v,j)=>v+b[j])));
for(const r of ref){
 const p=rig.pose({elev:r.angle,plane:r.plane,axial:0}),x=model.apply(p,r.angle,r.plane,0);
 const d=qdiff(x.qH,r.bones.humerus.q);max=Math.max(max,d);assert(d<2e-12);assert(x.shaftError<1e-12);
 if(r.angle===0){assert.deepEqual(x.qH,p.qH)}
 for(const a of [-90,-45,45,90]){
  const p=rig.pose({elev:r.angle,plane:r.plane,axial:a}),z=model.apply(p,r.angle,r.plane,a),want=M.qmul(x.qH,M.qaxis(model.shaft,a*Math.PI/180));
  const d=qdiff(z.qH,want);manualMax=Math.max(manualMax,d);assert(d<2e-12);
 }
 rows.push({plane:r.plane,angle:r.angle,baseBones:p.bones,bones:{...p.bones,humerus:{...p.bones.humerus,q:x.qH}},shaftError:x.shaftError,groupShaftMismatchDeg:x.groupShaftMismatchDeg});
}
for(const plane of [0,20,40,65,90]){
 for(const a of [0,30,60,90,120,135,170,180]){
  for(const axial of [-90,-45,0,45,90]){
   const p=rig.pose({elev:a,plane,axial}),x=model.apply(p,a,plane,axial);if(a===0)neutralMax=Math.max(neutralMax,qdiff(x.qH,p.qH));
   assert(x.shaftError<1e-12);
  }
 }
}
const qAt=(e,p,axial=0)=>model.apply(rig.pose({elev:e,plane:p,axial}),e,p,axial).qH;
let steps=[];
for(const h of [1,.5,.25,.125]){
 let emax=0,pmax=0,minLift=1;
 for(const p of [0,10,20,40,65,90])for(let e=0;e+h<=180;e+=h){const a=qAt(e,p),b=qAt(e+h,p),d=qdiff(a,b);emax=Math.max(emax,d);minLift=Math.min(minLift,a.reduce((s,v,i)=>s+v*b[i],0))}
 for(const e of [0,5,15,30,60,90,120,135,170,180])for(let p=0;p+h<=90;p+=h){const a=qAt(e,p),b=qAt(e,p+h);pmax=Math.max(pmax,qdiff(a,b));minLift=Math.min(minLift,a.reduce((s,v,i)=>s+v*b[i],0))}
 steps.push({stepDeg:h,maxElevationQuaternionDelta:emax,maxPlaneQuaternionDelta:pmax,minLiftDot:minLift});
}
assert(steps.at(-1).maxElevationQuaternionDelta<.2*steps[0].maxElevationQuaternionDelta);
assert(steps.at(-1).maxPlaneQuaternionDelta<.2*steps[0].maxPlaneQuaternionDelta);
assert(steps.every(x=>x.minLiftDot>0));
const out={scope:'Independent actual model implementation vs SciPy group transport; no clinical release claim',denseCount:ref.length,maxQuaternionDifference:max,manualMax,neutralMax,steps,rows,releaseReady:false};
fs.writeFileSync('../../work0800/results/gh-js-crosscheck0800.json',JSON.stringify(out));console.log(JSON.stringify({...out,rows:undefined}));
