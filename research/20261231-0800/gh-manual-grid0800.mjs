import fs from 'node:fs';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js','research/20261231-0800/gh-transport0800.js'])await import('../../'+p);
const fixture=JSON.parse(fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),source=JSON.parse(fs.readFileSync('research/20261231-0800/gh-transport-curves0800.json')),model=GHTransport0800.make(fixture.landmarks,rig.pose({elev:0,plane:0,axial:0}),source),rows=[];
for(const plane of [0,20,40,65,90])for(const angle of [0,30,60,90,120,135,170,180])for(const axial of [-90,-45,0,45,90]){
 const p=rig.pose({elev:angle,plane,axial}),q=model.apply(p,angle,plane,axial);
 rows.push({angle,plane,axial,baseBones:p.bones,bones:{...p.bones,humerus:{...p.bones.humerus,q:q.qH}},shaftError:q.shaftError});
}
fs.writeFileSync('../../work0800/results/gh-manual-grid0800.json',JSON.stringify({rows,releaseReady:false}));
console.log('manual cases',rows.length)
