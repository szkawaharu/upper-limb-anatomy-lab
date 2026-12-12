// Bound right clavicle and scapula interpolation over a known diagnostic grid.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
for (const f of ['engine/math','anatomy/shoulder-rig-data','engine/joint-frames',
  'engine/pose-field','anatomy/shoulder-pose-field-v076','anatomy/thorax-contact-data-v076',
  'engine/convex-contact','engine/shoulder-kinematics']) await import('../../'+f+'.js');

const [gridPath,meshPath,bone,outPath,mode,expectedGridSha]=process.argv.slice(2);
const wideGrid=mode==='--30-to-90-bridge';
const quarter=mode==='--45-to-60-quarter';
const nextGrid=mode==='--16-to-30-bridge'||wideGrid||quarter;
const waypointMode=mode==='--moving-waypoints';
const returnMode=mode==='--lower-return';
const pilotMode=mode==='--10-to-12-pilot';
const advance15=mode==='--13-to-15-pilot';
const advance1525=mode==='--15-to-1525-pilot';
const advance16=mode==='--1525-to-16-pilot';
const grid16=Array.from({length:7},(_,i)=>15.25+i/8);
const pairs16=Array.from({length:3},(_,i)=>[[2*i,2*i+1],[2*i,2*i+2],[2*i+1,2*i+2]]).flat();
const reverse13=mode==='--13-to-12-return-grid';
const advance13=mode==='--1225-to-13-pilot';
const beyondSecond=mode==='--12125-to-1225-pilot';
const beyondMode=mode==='--12-to-12125-pilot'||beyondSecond;
assert.ok(mode===undefined||waypointMode||returnMode||pilotMode||beyondMode||advance13||reverse13||advance15||advance1525||advance16||nextGrid);
if(advance15||advance1525||advance16||nextGrid) assert.match(expectedGridSha??'',/^[0-9a-f]{64}$/);
const source=readFileSync(gridPath),stl=readFileSync(meshPath);
const sha = data => createHash('sha256').update(data).digest('hex');
if(returnMode)assert.equal(sha(source),'e7391334849bb0d4e75a090b446920a450c8c889368a9f8b86245f8df89cce14');
if(!waypointMode&&!returnMode)assert.equal(sha(source),(advance15||advance1525||advance16||nextGrid)?expectedGridSha:reverse13?'33c147618e2a497ffdb3e6a0b0a8482461368969ec16c18d7e5ae1a44c00c33d':advance13?'ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c':beyondSecond?'f715360bf2cbb20503cf93f81e79f2f19ea897da91f468d78e00ebfde0a6871b':beyondMode?'7d14d907c006e6375a1e82320558e2971ea656c6c0cab173d707dc13540710e4':pilotMode?'6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d':'652c1e414cab20ba391a85854c7435dc98a1033d57272f0368b1ca360cdcf673');
const scap=bone==='scapula';
assert.ok(scap||bone==='clavicle');
assert.equal(sha(stl),scap?'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b':'f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be');
const grid=JSON.parse(source);
if(nextGrid){
  const v=grid.poses.map(x=>x.elev);
  assert.equal(v[0],quarter?45:wideGrid?30:16); assert.equal(v.at(-1),quarter?60:wideGrid?90:30);
  assert.ok(v.slice(1).every((x,i)=>x>v[i]&&x-v[i]<=.5));
}else assert.deepEqual(grid.poses.map(p=>p.elev),advance16?grid16:advance1525?[15,15.125,15.25]:advance15?Array.from({length:9},(_,i)=>13+i/4):reverse13?[13,12.75,12.5,12.375,12.25,12.125,12]:advance13?[12.25,12.375,12.5,12.75,13]:beyondSecond?[12,12.125,12.25]:beyondMode?[12,12.125]:returnMode?[...Array.from({length:22},(_,i)=>i*.375),8.0625,8.15625,8.25,8.625,9].filter((v,i,x)=>i===0||v>x[i-1]):waypointMode?[8.625,8.8125,9,9.09375,9.1875]:pilotMode?[10,10.25,10.5,10.75,11,11.25,11.5,11.75,12]:[9,9.1875,9.375,9.5625,9.75,9.875,10]);
if(!waypointMode&&!returnMode){assert.equal(grid.neck,0);assert.equal(grid.axial,0);}
assert.ok(grid.poses.every((p,i)=>p.index===i&&p.plane===0&&p.backend==='validated-field'));
const intervals=advance16?pairs16:advance1525?[[0,1],[0,2],[1,2]]:advance15?Array.from({length:4},(_,i)=>[[2*i,2*i+1],[2*i,2*i+2],[2*i+1,2*i+2]]).flat():reverse13?[[0,1],[0,2],[1,2],[2,3],[2,4],[3,4],[4,5],[4,6],[5,6]]:advance13?[[0,2],[2,4]]:grid.poses.slice(1).map((_,i)=>[i,i+1]);
const sampled={rows:intervals.flatMap(([i,j])=>Array.from({length:15},(_,n)=>{
  const t=(n+1)/16,elev=grid.poses[i].elev*(1-t)+grid.poses[j].elev*t;
  return {fromIndex:i,toIndex:j,t,elev};
}))};
const raw=readFileSync('docs/validation/v076/contact-rms/rig-calibration.json');
assert.equal(JSON.parse(raw).scale,(waypointMode||returnMode)?grid.scale:grid.worldUnitsPerMm);
const fixture=JSON.parse(raw),rig=new ShoulderKinematics.ShoulderModel(fixture);
let outputGridEvidence=source;
if(returnMode){
  // Older capture saved the prescribed clavicle but not the scapula.
  // Reconstruct only the missing field from the unchanged calibrated rig.
  for(const saved of grid.poses){
    const actual=rig.pose({elev:saved.elev,plane:0});
    assert.equal(actual.diagnostics.backend,'validated-field');
    assert.deepEqual(actual.bones.clavicle,saved.b);
    if(saved.scapula)assert.deepEqual(actual.bones.scapula,saved.scapula);
    else saved.scapula=actual.bones.scapula;
  }
  outputGridEvidence=JSON.stringify(grid)+'\n';
  const evidenceFile=gridPath.replace(/targets\.json$/,'complete-targets.json');
  assert.notEqual(evidenceFile,gridPath);
  writeFileSync(evidenceFile,outputGridEvidence);
}
const f=rig.field,E=f.elevationKnots,P=f.planeKnots;
assert.equal(P[0],0);
const rad=Math.PI/180;
const norm=v=>Math.hypot(...v);
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const {SC,AC}=fixture.landmarks;
const delta=sub(AC,SC).map(x=>x/fixture.scale);
const acFromScMm=norm(delta);
// Inverse of the verified atlas map (x,y,z) -> (-x,z,y).
const origin=scap?[-14.91024-delta[0],-129.66467+delta[2],1341.37453+delta[1]]:[-14.91024,-129.66467,1341.37453];
const mix=(a,b,t)=>a.map((x,i)=>x*(1-t)+b[i]*t);
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const unit=q=>q.map(x=>x/norm(q));
function align(a,b){return dot(a,b)<0?b.map(x=>-x):b;}
function gap(a,b){a=unit(a);b=align(a,unit(b));return 4*Math.asin(norm(sub(a,b))/2);}
function slerp(a,b,t){
  a=unit(a);b=align(a,unit(b));
  const omega=Math.acos(Math.max(0,Math.min(1,dot(a,b))));
  if(omega<1e-5) return unit(mix(a,b,t));
  return unit(a.map((x,i)=>(x*Math.sin((1-t)*omega)+b[i]*Math.sin(t*omega))/Math.sin(omega)));
}
const byIndex=new Map();
let radiusMm=0,vertexCount=0;
function vertex(v) {
  assert.ok(v.length===3 && v.every(Number.isFinite));
  radiusMm=Math.max(radiusMm,norm(sub(v,origin)));vertexCount++;
}
// The atlas-to-rig basis is orthonormal; subtract the calibrated AC pivot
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
  assert.deepEqual(model.bones[bone].rest,scap?AC:SC);
  if(!scap)assert.deepEqual(model.bones.clavicle.p,SC);
  for(let c=0;c<(scap?6:3);c++){
    const {h,y,m,a,b}=cubic(k,c),u=(row.elev-E[k])/h;
    assert.ok(Math.abs(y+u*(m+u*(a+u*b))-model.parameters[c])<1e-10);
  }
}
function knot(i){
  if(!byIndex.has(i)){
    const saved=grid.poses[i],actual=rig.pose({elev:saved.elev,plane:0});
    assert.equal(actual.diagnostics.backend,'validated-field');
    assert.deepEqual(actual.bones.clavicle,saved.b);
    assert.deepEqual(actual.bones.scapula,saved.scapula);
    const frame=actual.bones[bone];
    assert.deepEqual(frame.rest,scap?AC:SC);
    if(!scap)assert.deepEqual(frame.p,SC);
    byIndex.set(i,frame);
  }
  return byIndex.get(i);
}
const rows=[];
for(const ids of intervals){
  const [i,j]=ids,x=grid.poses[i],y=grid.poses[j];
  assert.ok(reverse13?x.elev>y.elev:x.elev<y.elev);
  const lo=Math.min(x.elev,y.elev),hi=Math.max(x.elev,y.elev),h=hi-lo;
  const k=E.findIndex((v,k)=>v<=lo&&hi<=E[k+1]);
  assert.ok(k>=0 && h>0,'interval crosses a pose-field cell boundary');
  const l=(scap?[0,1,2,3,4,5]:[0,1,2]).map(c=>limits(k,c,lo,hi));
  const accel=ls=>ls.reduce((s,d)=>s+d[1],0)+ls.reduce((s,d)=>s+d[0],0)**2;
  const a=knot(i), b=knot(j);
  const pivotBoundMm=scap?acFromScMm*h*h*accel(l.slice(0,3))/8:0;
  const theta=gap(a.q,b.q);
  const angularChordBound=(h*h*accel(l)+theta*theta)/8;
  const pointBoundMm=pivotBoundMm+radiusMm*angularChordBound+1e-8;
  const sampleMaxMm=sampled.rows.filter(s=>s.fromIndex===i&&s.toIndex===j)
    .reduce((m,s)=>{
      const actual=rig.pose({elev:s.elev,plane:0}).bones[bone];
      return Math.max(m,norm(sub(actual.p,mix(a.p,b.p,s.t)))/fixture.scale+
        radiusMm*2*Math.sin(gap(actual.q,slerp(a.q,b.q,s.t))/2));
    },0);
  assert.ok(pointBoundMm>=sampleMaxMm && Number.isFinite(pointBoundMm));
  if(advance1525||advance16) assert.ok(pointBoundMm<.05,'insufficient bone motion reserve');
  rows.push({fromIndex:i,toIndex:j,pointBoundMm,pivotBoundMm,sampleMaxMm});
}
assert.equal(rows.length,nextGrid?grid.poses.length-1:advance16?9:advance1525?3:advance15?12:reverse13?9:(advance13||beyondSecond)?2:beyondMode?1:returnMode?26:waypointMode?4:pilotMode?8:6);
const summary={bone,gridSha256:sha(outputGridEvidence),intervals:rows.length,atlasVertices:vertexCount,radiusMm,acFromScMm,
  worst:rows.reduce((a,b)=>b.pointBoundMm>a.pointBoundMm?b:a),
  derivation:'linked SC/AC cubic Hermite derivatives and rotation-matrix chord bound',
  quaternionAndFieldFloatingPointExact:false,normalRigContactPassed:false,productAccepted:false};
writeFileSync(outPath,JSON.stringify({...summary,rows,poses:Object.fromEntries(byIndex)},null,2)+'\n');
console.log('V077_EDGE_RIG_BOUND '+JSON.stringify(summary));
