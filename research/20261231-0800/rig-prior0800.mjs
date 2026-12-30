import fs from 'node:fs';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js'])await import('../work0330/repo/'+p);
const fixture=JSON.parse(fs.readFileSync('work0330/repo/tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),rows=[];
for(const plane of [0,20,40,65,90])for(let angle=0;angle<=180;angle+=5){
 for(const fit of [true,false]){
 const p=rig.pose({elev:angle,plane,axial:0,fit});
 rows.push({angle,plane,fit,bones:p.bones,parameters:p.parameters,prior:p.prior,diagnostics:p.diagnostics});
 }
}
fs.writeFileSync('work0800/results/rig-prior0800.json',JSON.stringify({field:rig.fieldReason,fixture,rows}));
console.log('rows',rows.length);
