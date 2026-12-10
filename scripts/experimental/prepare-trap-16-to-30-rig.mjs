import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
for(const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames',
  'engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076',
  'engine/convex-contact','engine/shoulder-kinematics']) await import('../../'+f+'.js');
const [input,output]=process.argv.slice(2);
const captured=JSON.parse(readFileSync(input));
assert.deepEqual(captured.map(x=>x.angle),[0,16,30,45,60,90,0]);
const [left,right]=captured.slice(1,3);
assert.deepEqual(left.a,right.a);
const fixture=JSON.parse(readFileSync('docs/validation/v076/contact-rms/rig-calibration.json'));
assert.equal(fixture.scale,left.scale);assert.equal(fixture.scale,right.scale);
const rig=new ShoulderKinematics.ShoulderModel(fixture);
const same=(p,q)=>Object.keys(p).sort().join()===Object.keys(q).sort().join() &&
  ['p','q','rest'].every(k=>p[k].length===q[k].length&&p[k].every((v,j)=>Math.abs(v-q[k][j])<1e-8));
const axes=[...new Set([...Array.from({length:29},(_,i)=>16+i/2),
  ...rig.field.elevationKnots.filter(x=>x>16&&x<30)])].sort((a,b)=>a-b);
const poses=axes.map((elev,index)=>{
  const q=rig.pose({elev,plane:0});
  assert.equal(q.diagnostics.backend,'validated-field');
  const p={index,elev,plane:0,backend:q.diagnostics.backend,a:left.a,b:q.bones.clavicle,scapula:q.bones.scapula};
  const prior=elev===16?left:elev===30?right:null;
  if(prior) assert.ok(same(prior.b,p.b)&&same(prior.scapula,p.scapula),'bridge endpoint differs from actual browser pose');
  return p;
});
writeFileSync(output,JSON.stringify({worldUnitsPerMm:fixture.scale,neck:0,axial:0,poses},null,2)+'\n');
console.log('EDGE_BRIDGE_GRID '+JSON.stringify({poses:poses.length,from:poses[0].elev,to:poses.at(-1).elev,endpointMatches:true}));
