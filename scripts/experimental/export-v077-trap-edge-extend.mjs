import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
for(const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames','engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076','engine/convex-contact','engine/shoulder-kinematics'])await import('../../'+f+'.js');
const meta=JSON.parse(readFileSync('tests/fixtures/v076-trap-upper-reference/metadata.json'));
const calibration='docs/validation/v076/contact-rms/rig-calibration.json';
const raw=readFileSync(calibration),fixture=JSON.parse(raw);
assert.equal(fixture.scale,meta.worldUnitsPerMm);
const rig=new ShoulderKinematics.ShoulderModel(fixture),poses=[];
const angleGrid=[9,9.1875,9.375,9.5625,9.75,9.875,10];
for(const [index,elev] of angleGrid.entries()){
 const plane=0,p=rig.pose({elev,plane,axial:0,sync:true});
 assert.equal(p.diagnostics.backend,'validated-field');
 assert.ok(p.bones.scapula&&p.bones.clavicle);
 poses.push({index,elev,plane,a:AnatomyMath.identity(),b:p.bones.clavicle,scapula:p.bones.scapula,backend:p.diagnostics.backend});
}
const oldRaw=readFileSync(process.argv[2]);
assert.equal(createHash('sha256').update(oldRaw).digest('hex'),'578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852');
const old=JSON.parse(oldRaw);
assert.equal(old.calibrationSHA256,createHash('sha256').update(raw).digest('hex'));
const {scapula,...candidate}=poses[0];
assert.deepEqual({...candidate,index:96},old.poses[96]);
const out=process.env.QA_OUTPUT;mkdirSync(out,{recursive:true});
writeFileSync(out+'/targets.json',JSON.stringify({id:meta.id,worldUnitsPerMm:fixture.scale,poses,neck:0,axial:0,productAccepted:false},null,2));
console.log('V077_EDGE_EXTEND_TARGETS '+JSON.stringify({angles:angleGrid,backend:'validated-field',matchesAccepted9:true}));
