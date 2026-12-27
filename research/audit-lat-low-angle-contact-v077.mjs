/** Research-only. Independent original field and exact raw atlas contact trace
 * in the earliest reported low-elevation neighborhood. No source changes. */
import assert from "node:assert/strict";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
const scale=.00555, sub=(a,b)=>a.map((x,k)=>x-b[k]), add=(a,b)=>a.map((x,k)=>x+b[k]), mul=(a,t)=>a.map(x=>x*t), len=a=>Math.hypot(...a), cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]], at=(a,i)=>a.slice(3*i,3*i+3);
const world=([x,y,z])=>[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08];
function rotate(q,v){const u=q.slice(0,3),c=cross(u,v);return add(v,add(mul(c,2*q[3]),mul(cross(u,c),2)))}
function pose(t,v){return add(rotate(t.q,sub(v,t.rest)),t.p)}
function unpose(t,v){return add(rotate([-t.q[0],-t.q[1],-t.q[2],t.q[3]],sub(v,t.p)),t.rest)}
function prepareLowAngle(records,buffers,prep){
 const z=exactRawMaterialSource(buffers.lat),R=records.find(x=>x.spec.id==="v59Lat"),n=z.positions.length/3;
 assert(z.materialGate.topologyOK&&z.materialGate.materialReady&&n===113996);
 assert.equal(prep.points.length,3*n);assert.equal(prep.owners.length,n);
 const seeds=[94131,94099];assert(seeds.every(i=>R.weights[prep.owners[i]]===0),"reported material indices map to different owner classes");
 const chosen=new Set(seeds),radiusMm=4;
 for(let i=0;i<n;i++)if(seeds.some(j=>len(sub(at(prep.points,i),at(prep.points,j)))/scale<=radiusMm))chosen.add(i);
 const ids=[...chosen].sort((a,b)=>a-b),points=ids.flatMap(i=>at(prep.points,i)),owners=ids.map(i=>prep.owners[i]),weights=owners.map(i=>R.weights[i]);
 const positions=ids.map(i=>Array.from(z.positions.subarray(i*3,i*3+3)));
 assert.equal(ids.length,new Set(ids).size);
 const sourceCheck=Math.max(...ids.map((i,k)=>len(sub(at(points,k),world(positions[k])))/scale));assert(sourceCheck<.0001);
 return {ids,points,owners,weights,positions,seeds,radiusMm,sourceCheck};
}
function auditLowAngle(S,poses,buffers){
 const z=exactRawMaterialSource(buffers.scap);assert(z.materialGate.topologyOK&&z.materialGate.materialReady&&z.gate.sourceExact);
 const P=Array.from({length:z.positions.length/3},(_,i)=>mul(world(Array.from(z.positions.subarray(3*i,3*i+3))),1/scale));
 const T=Array.from({length:z.faces.length/3},(_,i)=>[0,1,2].map(k=>P[z.faces[i*3+k]])),sampler=makeDepthSampler(T);
 const rest=S.ids.map((i,k)=>mul(at(S.points,k),1/scale)),D=rest.map(x=>sampler.depth(x)),surface=rest.map(x=>Math.sqrt(sampler.nearest2(x)));
 const details=[];
 for(const p of poses){
  assert(p.angle===p.actualAngle&&p.loaded===17&&p.glError===0);
  assert(p.posed.length===S.points.length&&p.posed.every(Number.isFinite));
  let maxFixedError=0;const rows={origin:{n:0,bad:0,unresolved:0,maxDepthGain:0},free:{n:0,bad:0,unresolved:0,maxDepthGain:0},insertion:{n:0,bad:0,unresolved:0,maxDepthGain:0}},seeds=[];
  for(let k=0;k<S.ids.length;k++){
   const point=at(p.posed,k),original=at(S.points,k),w=S.weights[k],Q=mul(unpose(p.transforms.scap,point),1/scale),d=sampler.depth(Q),old=D[k],gain=d.resolved&&old.resolved?d.depth-old.depth:null;
   if(w===0)maxFixedError=Math.max(maxFixedError,len(sub(point,pose(p.transforms.lat,original)))/scale);
   const cls=w===0?"origin":w===1?"insertion":"free",r=rows[cls];r.n++;if(gain===null)r.unresolved++;else {r.bad+=Number(gain>.1);r.maxDepthGain=Math.max(r.maxDepthGain,gain)}
   if(S.seeds.includes(S.ids[k]))seeds.push({materialVertex:S.ids[k],weight:w,atlasMm:S.positions[k],neutralNearestMm:surface[k],neutralDepthMm:old.depth,posedDepthMm:d.depth,gainMm:gain,relativeMotionMm:sub(Q,rest[k]),relativeDistanceMm:len(sub(Q,rest[k])),resolved:gain!==null});
  }
  assert(maxFixedError<.0001,"actual fixed field deviates from original rigid owner");
  details.push({angle:p.angle,rows,seeds,maxFixedErrorMm:maxFixedError});
 }
 return {scope:"Original raw atlas source, normal actual WebKit rig, two previously reported material vertex indices plus exact source samples in 4 mm neighborhoods. Compare depth against neutral source and trajectory relative to moving scapula. Does not exactly reproduce calibrated precision rig unless measured to do so; no appearance, anatomy, full surface, continuous, clinical or release acceptance.",sourceVertices:113996,localSampleCount:S.ids.length,radiusMm:S.radiusMm,sourceCheckMm:S.sourceCheck,sourceOwnerClassUnchanged:true,normalViewer:true,physicalDevice:false,details,releaseReady:false};
}
export {prepareLowAngle,auditLowAngle};
