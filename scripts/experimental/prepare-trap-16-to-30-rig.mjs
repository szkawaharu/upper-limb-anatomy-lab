import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
for(const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames',
  'engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076',
  'engine/convex-contact','engine/shoulder-kinematics']) await import('../../'+f+'.js');
const [input,output,mode='16-30',priorGrid]=process.argv.slice(2);
assert.ok(['16-30','30-90','45-60','45-60-eighth','45-60-sixteenth'].includes(mode));
const [lo,hi]=mode.split('-').map(Number);
const captured=JSON.parse(readFileSync(input));
assert.deepEqual(captured.map(x=>x.angle),[0,16,30,45,60,90,0]);
const left=captured.find(x=>x.angle===lo), right=captured.find(x=>x.angle===hi);
assert.deepEqual(left.a,right.a);
const fixture=JSON.parse(readFileSync('docs/validation/v076/contact-rms/rig-calibration.json'));
assert.equal(fixture.scale,left.scale);assert.equal(fixture.scale,right.scale);
const rig=new ShoulderKinematics.ShoulderModel(fixture);
const same=(p,q)=>Object.keys(p).sort().join()===Object.keys(q).sort().join() &&
  ['p','q','rest'].every(k=>p[k].length===q[k].length&&p[k].every((v,j)=>Math.abs(v-q[k][j])<1e-8));
const multiplier=mode==='45-60-sixteenth'?16:mode==='45-60-eighth'?8:mode==='45-60'?4:2;
const axes=[...new Set([...Array.from({length:(hi-lo)*multiplier+1},(_,i)=>lo+i/multiplier),
  ...rig.field.elevationKnots.filter(x=>x>lo&&x<hi)])].sort((a,b)=>a-b);
const poses=axes.map((elev,index)=>{
  const q=rig.pose({elev,plane:0});
  assert.equal(q.diagnostics.backend,'validated-field');
  const p={index,elev,plane:0,backend:q.diagnostics.backend,a:left.a,b:q.bones.clavicle,scapula:q.bones.scapula};
  const prior=captured.find(x=>x.angle===elev&&x.angle>=lo&&x.angle<=hi)??null;
  if(prior) assert.ok(same(prior.a,p.a)&&same(prior.b,p.b)&&same(prior.scapula,p.scapula),'bridge checkpoint differs from actual browser pose');
  return p;
});
if(mode.startsWith('45-60')){
  const before=JSON.parse(readFileSync(priorGrid));
  const copy=({index,...p})=>p;
  for(const old of before.poses.filter(x=>x.elev>=lo&&x.elev<=hi)){
    const newer=poses.find(x=>x.elev===old.elev);
    assert.deepEqual(copy(newer),copy(old));
  }
}
writeFileSync(output,JSON.stringify({worldUnitsPerMm:fixture.scale,neck:0,axial:0,poses},null,2)+'\n');
console.log('EDGE_BRIDGE_GRID '+JSON.stringify({poses:poses.length,from:poses[0].elev,to:poses.at(-1).elev,endpointMatches:true}));
