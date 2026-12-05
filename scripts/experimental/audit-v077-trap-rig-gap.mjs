// Compare the saved knot interpolation to the normal rig only at sampled times.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';

for (const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames',
  'engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076',
  'engine/convex-contact','engine/shoulder-kinematics']) await import('../../'+f+'.js');

const sha = data => createHash('sha256').update(data).digest('hex');
const source = readFileSync(process.argv[2]);
assert.equal(sha(source),'578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852');
const grid = JSON.parse(source);
const raw = readFileSync('docs/validation/v076/contact-rms/rig-calibration.json');
assert.equal(sha(raw), grid.calibrationSHA256);
const fixture = JSON.parse(raw);
assert.equal(fixture.scale, grid.worldUnitsPerMm);
assert.equal(grid.stepDeg,.09375);
assert.equal(grid.poses.length,97);
assert.equal(grid.neck,0);
assert.equal(grid.axial,0);
const rig = new ShoulderKinematics.ShoulderModel(fixture);
const mix = (a,b,t) => a.map((v,i)=>v*(1-t)+b[i]*t);
const dot = (a,b) => a.reduce((s,x,i)=>s+x*b[i],0);
const norm = v => Math.hypot(...v);
const unit = q => q.map(v=>v/norm(q));
const sub = (a,b) => a.map((x,i)=>x-b[i]);
const hemisphere = (a,b) => dot(a,b)<0 ? b.map(x=>-x) : b;
function slerp(a,b,t) {
  a=unit(a); b=hemisphere(a,unit(b));
  const d=Math.max(0,Math.min(1,dot(a,b)));
  if (d>1-1e-10) return unit(mix(a,b,t));
  const omega=Math.acos(d), w=Math.sin(omega);
  return unit(a.map((x,i)=>(x*Math.sin((1-t)*omega)+b[i]*Math.sin(t*omega))/w));
}
function rotationGap(a,b) {
  a=unit(a); b=hemisphere(a,unit(b));
  return 4*Math.asin(Math.min(1,norm(sub(a,b))/2));
}
const angle=0.31;
assert.ok(rotationGap([0,0,0,1],[0,0,0,-1])<1e-12);
assert.ok(Math.abs(rotationGap([0,0,0,1],
  slerp([0,0,0,1],[0,Math.sin(angle/2),0,Math.cos(angle/2)],.25))-angle/4)<1e-12);
function actual(elev) {
  const p=rig.pose({elev,plane:0});
  assert.equal(p.diagnostics.backend,'validated-field');
  return p.bones.clavicle;
}
const indices=[...Array.from({length:22},(_,i)=>i*4),86,87,88,92,96];
for(const i of indices) {
  const p=grid.poses[i], b=actual(p.elev);
  assert.equal(p.index,i);
  for(const k of ['q','p','rest']) assert.ok(norm(sub(p.b[k],b[k]))<1e-10,'saved knot differs');
}
const rows=[];
for(let k=1;k<indices.length;k++){
  const i=indices[k-1],j=indices[k],a=grid.poses[i].b,b=grid.poses[j].b;
  assert.deepEqual(a.rest,b.rest);
  for(let n=1;n<16;n++){
    const t=n/16,elev=(i+(j-i)*t)*grid.stepDeg,c=actual(elev);
    assert.ok(norm(sub(c.rest,a.rest))<1e-10,'unequal rest transforms');
    const translationMm=norm(sub(c.p,mix(a.p,b.p,t)))/fixture.scale;
    const rotationRad=rotationGap(c.q,slerp(a.q,b.q,t));
    assert.ok(Number.isFinite(translationMm+rotationRad));
    rows.push({fromIndex:i,toIndex:j,t,elev,translationMm,rotationRad});
  }
}
assert.equal(rows.length,390);
const max=k=>rows.reduce((a,b)=>b[k]>a[k]?b:a);
const summary={samples:rows.length,intervals:indices.length-1,
  maxTranslation:max('translationMm'),maxRotation:max('rotationRad'),
  continuousRigCertified:false,actualContactCertified:false,productAccepted:false};
writeFileSync(process.argv[3],JSON.stringify({...summary,rows},null,2)+'\n');
console.log('V077_TRAP_RIG_GAP '+JSON.stringify(summary));
