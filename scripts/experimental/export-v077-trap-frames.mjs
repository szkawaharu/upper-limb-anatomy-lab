import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
for(const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames','engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076','engine/convex-contact','engine/shoulder-kinematics'])await import('../../'+f+'.js');
const meta=JSON.parse(readFileSync('tests/fixtures/v076-trap-upper-reference/metadata.json'));
const calibration='docs/validation/v076/contact-rms/rig-calibration.json';
const raw=readFileSync(calibration),fixture=JSON.parse(raw);
assert.equal(fixture.scale,meta.worldUnitsPerMm);
const rig=new ShoulderKinematics.ShoulderModel(fixture),poses=[];
const step=Number(process.env.QA_GRID_STEP||'.375');assert.ok([.375,.1875,.09375].includes(step));
for(let index=0;index<=9/step;index++){
 const elev=index*step,plane=0,p=rig.pose({elev,plane});
 assert.equal(p.diagnostics.backend,'validated-field');
 poses.push({index,elev,plane,a:AnatomyMath.identity(),b:p.bones.clavicle,backend:p.diagnostics.backend});
}
for(const prior of meta.poses){
 const now=poses[prior.elev/step];
 for(const bone of ['a','b'])for(const key of ['q','p','rest']){
  assert.equal(now[bone][key].length,prior[bone][key].length);
  assert.ok(now[bone][key].every((v,i)=>Math.abs(v-prior[bone][key][i])<1e-9),'Rig/fixture mismatch: '+bone+' '+key);
 }
}
const out=process.env.QA_OUTPUT;mkdirSync(out,{recursive:true});
writeFileSync(out+'/targets.json',JSON.stringify({id:meta.id,worldUnitsPerMm:fixture.scale,calibrationSHA256:createHash('sha256').update(raw).digest('hex'),poses,stepDeg:step,fixtureMatch:true,neck:0,axial:0,productAccepted:false},null,2));
console.log('V077_ACTUAL_FRAME_GRID '+JSON.stringify({poses:poses.length,stepDeg:step,range:[0,9],matchedFixtureAngles:[3,6],backend:'validated-field'}));
