import fs from 'node:fs';import assert from 'node:assert/strict';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js','research/20261231-0800/gh-transport0800.js','research/20261231-0800/gh-rest-arc0800.js'])await import('../../'+p);
const fixture=JSON.parse(fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),source=JSON.parse(fs.readFileSync('research/20261231-0800/gh-transport-curves0800.json')),M=AnatomyMath,neutral=rig.pose({elev:0,plane:0,axial:0}),ref=JSON.parse(fs.readFileSync('../../work0800/results/gh-source-rest-arc0800.json')).rows;
const qd=(a,b)=>Math.min(Math.hypot(...a.map((v,j)=>v-b[j])),Math.hypot(...a.map((v,j)=>v+b[j]))),reports=[];
for(const T of [45,60]){
 const model=GHRestArc0800.make(fixture.landmarks,neutral,source,T),rows=ref.filter(r=>r.transitionDeg===T&&r.mode==='sourceRestArcTransport');
 let m=0,manual=0,maxDir=0,minIncl=1e9;
 for(const r of rows){
  const p=rig.pose({elev:r.angle,plane:r.plane,axial:0}),q=model.apply(p,r.angle,r.plane,0);const d=qd(q.qH,r.bones.humerus.q);assert(d<2e-12);m=Math.max(m,d);
  assert(q.sourceRestShaftError<1e-12);maxDir=Math.max(maxDir,q.sourceRestShaftError);
  if(r.angle===0)assert.deepEqual(q.qH,[0,0,0,1]);
  for(const axial of [-90,-45,45,90]){
   const x=model.apply(rig.pose({elev:r.angle,plane:r.plane,axial}),r.angle,r.plane,axial),want=M.qmul(q.qH,M.qaxis(model.shaft,axial*Math.PI/180));manual=Math.max(manual,qd(x.qH,want));assert(qd(x.qH,want)<2e-12);
  }
 }
 const steps=[];
 for(const h of [1,.5,.25,.125]){
  let emax=0,pmax=0,minDot=1,minTheta=1e9;
  const at=(e,p)=>model.apply(rig.pose({elev:e,plane:p,axial:0}),e,p,0);
  for(const p of [0,20,40,65,90])for(let e=0;e+h<=180;e+=h){
   const a=at(e,p),b=at(e+h,p);emax=Math.max(emax,qd(a.qH,b.qH));minDot=Math.min(minDot,a.qH.reduce((s,v,i)=>s+v*b.qH[i],0));minTheta=Math.min(minTheta,b.actualInclinationDeg-a.actualInclinationDeg);
  }
  for(const e of [0,5,15,30,60,90,120,135,180])for(let p=0;p+h<=90;p+=h){const a=at(e,p),b=at(e,p+h);pmax=Math.max(pmax,qd(a.qH,b.qH));minDot=Math.min(minDot,a.qH.reduce((s,v,i)=>s+v*b.qH[i],0))}
  assert(minTheta>0);assert(minDot>0);steps.push({h,emax,pmax,minDot,minTheta});
 }
 assert(steps.at(-1).emax<.2*steps[0].emax);assert(steps.at(-1).pmax<.2*steps[0].pmax);
 reports.push({T,n:rows.length,maxQuaternionDifference:m,manualMax:manual,maxShaftError:maxDir,theta0:model.theta0,phi0:model.phi0,steps});
}
fs.writeFileSync('../../work0800/results/gh-rest-js-crosscheck0800.json',JSON.stringify(reports));console.log(JSON.stringify(reports));
