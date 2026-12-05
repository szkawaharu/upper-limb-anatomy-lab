// Bound position error between calibrated plane-zero SC motion and knot SLERP.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
for (const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames',
  'engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076',
  'engine/convex-contact','engine/shoulder-kinematics']) await import('../../'+f+'.js');

const [gridPath,meshPath,samplePath,outPath]=process.argv.slice(2);
const source=readFileSync(gridPath),stl=readFileSync(meshPath);
const sha = data => createHash('sha256').update(data).digest('hex');
assert.equal(sha(source),'578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852');
assert.equal(sha(stl),'f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be');
const grid=JSON.parse(source), sampled=JSON.parse(readFileSync(samplePath));
const raw=readFileSync('docs/validation/v076/contact-rms/rig-calibration.json');
assert.equal(sha(raw),grid.calibrationSHA256);
const fixture=JSON.parse(raw),rig=new ShoulderKinematics.ShoulderModel(fixture);
const f=rig.field,E=f.elevationKnots,P=f.planeKnots;
assert.equal(P[0],0);
const rad=Math.PI/180;
const norm=v=>Math.hypot(...v);
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const origin=[-14.91024,-129.66467,1341.37453];
let radiusMm=0,vertexCount=0;
function vertex(v) {
  assert.ok(v.length===3 && v.every(Number.isFinite));
  radiusMm=Math.max(radiusMm,norm(sub(v,origin)));vertexCount++;
}
// The atlas-to-rig basis is orthonormal; subtract the calibrated SC pivot
// in source coordinates before taking the maximum over every facet vertex.
if(stl.length>=84 && stl.length===84+50*stl.readUInt32LE(80)){
  for(let p=84;p<stl.length;p+=50)
    for(let v=p+12;v<p+48;v+=12) vertex([0,4,8].map(k=>stl.readFloatLE(v+k)));
}else {
  for(const m of stl.toString('ascii').matchAll(/^\s*vertex\s+(\S+)\s+(\S+)\s+(\S+)\s*$/gim))
    vertex(m.slice(1).map(Number));
}
assert.ok(vertexCount>0 && vertexCount%3===0 && radiusMm>0 && radiusMm<300);

const at=(e,c)=>f.values[(Math.max(0,Math.min(E.length-1,e))*P.length)*6+c];
function cubic(k,c){
  const h=E[k+1]-E[k], y=at(k,c),z=at(k+1,c);
  const m=k===0?0:(z-at(k-1,c))*h/(E[k+1]-E[k-1]);
  const n=k===E.length-2?0:(at(k+2,c)-y)*h/(E[k+2]-E[k]);
  return {h,y,m,a:3*(z-y)-2*m-n,b:2*(y-z)+m+n};
}
function limits(k,c,lo,hi){
  const {h,m,a,b}=cubic(k,c), u=(lo-E[k])/h,v=(hi-E[k])/h;
  const candidate=[u,v], stationary=b===0?Infinity:-a/(3*b);
  if(stationary>u&&stationary<v) candidate.push(stationary);
  return [Math.max(...candidate.map(t=>Math.abs(m+t*(2*a+t*3*b))))*rad/h,
    Math.max(...[u,v].map(t=>Math.abs(2*a+t*6*b)))*rad/(h*h)];
}
for(const row of sampled.rows){
  const k=E.findIndex((x,i)=>x<=row.elev&&row.elev<E[i+1]);
  assert.ok(k>=0);
  const model=rig.pose({elev:row.elev,plane:0});
  assert.equal(model.diagnostics.backend,'validated-field');
  assert.deepEqual(model.bones.clavicle.p,fixture.landmarks.SC);
  for(let c=0;c<3;c++){
    const {h,y,m,a,b}=cubic(k,c),u=(row.elev-E[k])/h;
    assert.ok(Math.abs(y+u*(m+u*(a+u*b))-model.parameters[c])<1e-10);
  }
}
const rows=[];
for(const ids of new Map(sampled.rows.map(s=>[`${s.fromIndex}/${s.toIndex}`,[s.fromIndex,s.toIndex]])).values()){
  const [i,j]=ids,x=grid.poses[i],y=grid.poses[j],h=y.elev-x.elev;
  assert.deepEqual(x.b.p,y.b.p);assert.deepEqual(x.b.p,fixture.landmarks.SC);
  assert.deepEqual(x.b.rest,x.b.p);assert.deepEqual(y.b.rest,y.b.p);
  const k=E.findIndex((v,k)=>v<=x.elev&&y.elev<=E[k+1]);
  assert.ok(k>=0 && h>0,'interval crosses a pose-field cell boundary');
  const l=[0,1,2].map(c=>limits(k,c,x.elev,y.elev));
  const v=l.reduce((s,d)=>s+d[0],0),a=l.reduce((s,d)=>s+d[1],0);
  const q=x.b.q.map(v=>v/norm(x.b.q)),r=y.b.q.map(v=>v/norm(y.b.q));
  const sign=q.reduce((s,v,i)=>s+v*r[i],0)<0?-1:1;
  const theta=4*Math.asin(norm(sub(q,r.map(v=>sign*v)))/2);
  // Both rotation curves are compared with the same matrix chord. Their
  // second derivative bounds in operator norm are a+v² and theta²/h².
  const angularChordBound=h*h*(a+v*v)/8+theta*theta/8;
  const pointBoundMm=radiusMm*angularChordBound+1e-8;
  const sampleMaxMm=sampled.rows.filter(s=>s.fromIndex===i&&s.toIndex===j)
    .reduce((m,s)=>Math.max(m,s.translationMm+radiusMm*2*Math.sin(s.rotationRad/2)),0);
  assert.ok(pointBoundMm>=sampleMaxMm && Number.isFinite(pointBoundMm));
  rows.push({fromIndex:i,toIndex:j,pointBoundMm,sampleMaxMm});
}
assert.equal(rows.length,26);
const summary={intervals:rows.length,atlasVertices:vertexCount,radiusMm,
  worst:rows.reduce((a,b)=>b.pointBoundMm>a.pointBoundMm?b:a),
  derivation:'SC cubic Hermite derivatives; rotation-matrix chord interpolation error',
  quaternionAndFieldFloatingPointExact:false,normalRigContactPassed:false,productAccepted:false};
writeFileSync(outPath,JSON.stringify({...summary,rows},null,2)+'\n');
console.log('V077_TRAP_RIG_BOUND '+JSON.stringify(summary));
