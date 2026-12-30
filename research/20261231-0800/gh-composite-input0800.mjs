import fs from 'node:fs';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js'])await import('../../'+p);
const fixture=JSON.parse(fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json')),rig=new ShoulderKinematics.ShoulderModel(fixture),M=AnatomyMath,rows=[];
for(const fn of ['sc-translation-target0800.json','sc-translation-manual0800.json'])for(const r of JSON.parse(fs.readFileSync('../../work0800/results/'+fn))){
 if(!r.marginPass)continue;
 const e=r.angle,plane=r.plane,axial=r.axial||0,p=rig.pose({elev:e,plane,axial}),b=r.bones,L=fixture.landmarks,sc=M.len(M.sub(M.apply(b.clavicle,L.SC),L.SC))/fixture.scale,ac=M.len(M.sub(M.apply(b.clavicle,L.AC),M.apply(b.scapula,L.AC)))/fixture.scale,gh=M.len(M.sub(M.apply(b.scapula,L.GH),M.apply(b.humerus,L.GH)))/fixture.scale;
 rows.push({angle:e,plane,axial,baseBones:p.bones,bones:b,oldSCMarkerGapMm:sc,oldACMarkerGapMm:ac,GHGapMm:gh});
}
fs.writeFileSync('research/20261231-0800/gh-composite-input0800.json',JSON.stringify({rows},null,2));
