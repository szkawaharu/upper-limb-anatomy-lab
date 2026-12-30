import fs from 'node:fs';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js','research/20261231-0800/gh-transport0800.js'])await import('../../'+p);
const fixture=JSON.parse(fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),source=JSON.parse(fs.readFileSync('research/20261231-0800/gh-transport-curves0800.json')),model=GHTransport0800.make(fixture.landmarks,rig.pose({elev:0,plane:0,axial:0}),source),rows=[];
for(const [angle,plane,axial]of [[90,0,0],[120,20,0],[135,90,0],[120,20,45]]){
 const p=rig.pose({elev:angle,plane,axial}),q=model.apply(p,angle,plane,axial);
 rows.push({angle,plane,axial,baseBones:p.bones,bones:{...p.bones,humerus:{...p.bones.humerus,q:q.qH}},shaftError:q.shaftError});
}
fs.writeFileSync('research/20261231-0800/gh-render-input0800.json',JSON.stringify({rows},null,2));
