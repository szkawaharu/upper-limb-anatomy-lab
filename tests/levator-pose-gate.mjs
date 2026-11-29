import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {join} from 'node:path';
import {createLevatorPoseGate} from '../engine/levator-pose-gate.mjs';
const m=JSON.parse(await readFile(join(process.env.QA_ASSET,'manifest.json'),'utf8'));
const gate=createLevatorPoseGate(m);
let accepted=0,rejected=0;
for(let i=0;i<m.boneFrames.length;i++){
  const f=m.boneFrames[i],pose={...m.frameControls[i],side:'right',optIn:true,plane:f.plane,backend:f.backend,scale:m.scale,sourceOrigin:m.sourceOrigin,bones:f.bones};
  assert.equal(gate(pose).ok,true);accepted++;
  const neg=structuredClone(pose);neg.bones.C1.q=neg.bones.C1.q.map(x=>-x);
  assert.equal(gate(neg).ok,true);
  const bad=structuredClone(pose);bad.bones.scapula.p[0]+=m.scale*.01;
  const b=gate(bad);assert.equal(b.ok,false);assert.equal(b.bone,'scapula');rejected++;
  for(const patch of [{side:'left'},{optIn:false},{elev:pose.elev+.01},{neck:pose.neck+.01},{plane:pose.plane+1},{backend:'different'},{scale:NaN},{plane:NaN},{bones:{}},{sourceOrigin:[0,0,0]}]){
    assert.equal(gate({...pose,...patch}).ok,false);rejected++;
  }
}
assert.throws(()=>createLevatorPoseGate({...m,boneFrames:undefined}),/Missing/);
console.log('LEVATOR_POSE_GATE_REPORT '+JSON.stringify({acceptedReferenceFrames:accepted,rejectedPerturbations:rejected,actualProductPoseTested:false,productAccepted:false}));
