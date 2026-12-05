import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
for(const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames',
  'engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076',
  'engine/convex-contact','engine/shoulder-kinematics']) await import('../../'+f+'.js');
const raw=readFileSync('docs/validation/v076/contact-rms/rig-calibration.json'),cal=JSON.parse(raw);
const gridRaw=readFileSync(process.argv[2]),grid=JSON.parse(gridRaw);
const sha=b=>createHash('sha256').update(b).digest('hex');
assert.equal(sha(gridRaw),'578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852');
assert.equal(grid.calibrationSHA256,sha(raw));
const rig=new ShoulderKinematics.ShoulderModel(cal);
const poses=[0,3,6,9].map(elev=>{
  const p=rig.pose({elev,plane:0});
  assert.equal(p.diagnostics.backend,'validated-field');
  const saved=grid.poses[elev/grid.stepDeg];
  assert.deepEqual(saved.b,p.bones.clavicle);
  assert.deepEqual(saved.a,AnatomyMath.identity());
  return {elev,a:saved.a,scapula:p.bones.scapula};
});
writeFileSync(process.argv[3],JSON.stringify({gridSha256:sha(gridRaw),scale:cal.scale,
  SC:cal.landmarks.SC,AC:cal.landmarks.AC,poses},null,2));
