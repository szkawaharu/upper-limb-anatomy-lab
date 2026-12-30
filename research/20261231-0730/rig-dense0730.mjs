import fs from 'node:fs';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js'])await import('../work0330/repo/'+p);
const fixture=JSON.parse(fs.readFileSync('work0330/repo/tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture);
const rows=[];
for(let plane=0;plane<=90;plane+=10) for(let angle=0;angle<=180;angle+=2.5){
 const pose=rig.pose({elev:angle,plane,axial:0});
 rows.push({angle,plane,bones:pose.bones,parameters:pose.parameters,prior:pose.prior,diagnostics:pose.diagnostics});
}
fs.writeFileSync('work0730/results/rig-dense0730.json',JSON.stringify({field:rig.fieldReason,fixture,rows}));
console.log('field',rig.fieldReason,'rows',rows.length, 'samples',rig.samples.length, 'body',rig.bodySamples.length)
