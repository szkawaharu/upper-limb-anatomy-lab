import fs from 'node:fs';import assert from 'node:assert/strict';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js','research/20261231-0800/gh-transport0800.js','research/20261231-0800/gh-rest-arc0800.js','research/20261231-0800/gh-plane-fade0800.js'])await import('../../'+p);
const fixture=JSON.parse(fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),source=JSON.parse(fs.readFileSync('research/20261231-0800/gh-transport-curves0800.json')),M=AnatomyMath,n=rig.pose({elev:0,plane:0,axial:0}),ref=JSON.parse(fs.readFileSync('../../work0800/results/gh-plane-fade0800.json')).rows;
const shaft=M.norm(M.sub(fixture.landmarks.EL,fixture.landmarks.GH)),qd=(a,b)=>Math.min(Math.hypot(...a.map((v,j)=>v-b[j])),Math.hypot(...a.map((v,j)=>v+b[j])));let results=[],manualRows=[];
for(const [lo,hi]of [[40,65],[40,80],[50,80]]){
 const mode='fade'+lo+'_'+hi,model=GHPlaneFade0800.make(fixture.landmarks,n,source,60,lo,hi),rows=ref.filter(r=>r.mode===mode);let max=0,manual=0;
 for(const r of rows){
  const p=rig.pose({elev:r.angle,plane:r.plane,axial:0}),z=model.apply(p,r.angle,r.plane,0),d=qd(z.qH,r.bones.humerus.q);assert(d<2e-12);max=Math.max(max,d);
  for(const a of [-90,90]){
   const pp=rig.pose({elev:r.angle,plane:r.plane,axial:a}),x=model.apply(pp,r.angle,r.plane,a),want=M.qmul(z.qH,M.qaxis(shaft,a*Math.PI/180));
   const d=qd(x.qH,want);assert(d<2e-12);manual=Math.max(manual,d);
  }
 }
 for(const plane of [0,20,40,65,90])for(const angle of [0,30,60,90,120,135,170,180])for(const axial of [-90,-45,0,45,90]){
  const p=rig.pose({elev:angle,plane,axial}),z=model.apply(p,angle,plane,axial);
  manualRows.push({mode,angle,plane,axial,baseBones:p.bones,bones:{...p.bones,humerus:{...p.bones.humerus,q:z.qH}},weight:z.weight});
 }
 let steps=[];
 for(const h of [1,.5,.25,.125]){
  let maxE=0,maxP=0,minLift=1;const at=(e,p)=>model.apply(rig.pose({elev:e,plane:p,axial:0}),e,p,0).qH;
  for(const p of [0,20,40,50,65,80,90])for(let e=0;e+h<=180;e+=h){const a=at(e,p),b=at(e+h,p);maxE=Math.max(maxE,qd(a,b));minLift=Math.min(minLift,a.reduce((s,x,i)=>s+x*b[i],0))}
  for(const e of [0,5,15,30,60,90,120,135,180])for(let p=0;p+h<=90;p+=h){const a=at(e,p),b=at(e,p+h);maxP=Math.max(maxP,qd(a,b));minLift=Math.min(minLift,a.reduce((s,x,i)=>s+x*b[i],0))}
  steps.push({h,maxE,maxP,minLift});
 }
 assert(steps.at(-1).maxE<.2*steps[0].maxE);assert(steps.at(-1).maxP<.2*steps[0].maxP);
 results.push({mode,rows:rows.length,maxQuaternionDifference:max,manualMax:manual,steps});
}
fs.writeFileSync('../../work0800/results/gh-fade-js0800.json',JSON.stringify(results));fs.writeFileSync('../../work0800/results/gh-fade-manual0800.json',JSON.stringify({rows:manualRows}));console.log(JSON.stringify(results));
