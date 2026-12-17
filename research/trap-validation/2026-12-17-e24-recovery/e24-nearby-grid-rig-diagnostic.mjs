import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
for (const id of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames','engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076','engine/convex-contact','engine/shoulder-kinematics']) await import('../preview/'+id+'.js');
const hash=x=>createHash('sha256').update(x).digest('hex');
const raw=readFileSync('../preview/docs/validation/v076/contact-rms/rig-calibration.json');
assert.equal(hash(raw),'128ba4a142da025d3b392923bd18e4c3ab25fff285e1d0c10010afaa7f590c32');
const model=new ShoulderKinematics.ShoulderModel(JSON.parse(raw));assert.equal(model.field.signature,'fnv1a32-6fa804f7');
const rows=[];
for(const e of [23,23.25,23.5,23.75,24])for(const p of [64,64.5,65,65.5,66]){
 const s=model.pose({elev:e,plane:p,axial:0,sync:true,fit:true});
 assert.equal(s.diagnostics.backend,'validated-field');
 rows.push({e,p,clavicle:s.bones.clavicle,scapula:s.bones.scapula});
}
writeFileSync('e24-nearby-grid-rig-diagnostic.json',JSON.stringify({scope:'Individual calibrated poses only; no continuous motion certification.',rows,signature:model.field.signature,calibrationSha256:hash(raw)},null,2)+'\n');
