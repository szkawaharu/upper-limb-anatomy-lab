/** Research only: actual source mapping, graph diffusion of free attributes
 * with exact inherited rigid endpoints, no change to source or ownership.
 * Global static shape screening, not a full contact/clinical/release gate. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
export {prepareLatRawField} from "./audit-lat-coherent-transport-pilot-v077.mjs";
const scale=.00555,sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,t)=>a.map(x=>x*t),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],norm=a=>Math.hypot(...a);
const hash=x=>createHash("sha256").update(x).digest("hex"),at=(a,i)=>a.slice(i*3,i*3+3);
function prepareVariants(records,buffers,prep){
 const z=exactRawMaterialSource(buffers.lat),n=z.positions.length/3,F=z.faces;
 assert.equal(hash(buffers.lat),"46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5");assert(z.materialGate.topologyOK&&z.materialGate.materialReady&&n===113996&&F.length===683928);
 const record=records.find(x=>x.spec.id==="v59Lat"),A=new Float64Array(n*3),fixed=new Uint8Array(n),adj=Array.from({length:n},()=>[]),seen=new Set();
 for(let i=0;i<n;i++){const j=prep.owners[i];A.set([record.weights[j],record.lane[j],record.material[j]],i*3);fixed[i]=Number(A[i*3]===0||A[i*3]===1)}
 for(let f=0;f<F.length;f+=3)for(let k=0;k<3;k++){const i=F[f+k],j=F[f+(k+1)%3],key=Math.min(i,j)*n+Math.max(i,j);if(seen.has(key))continue;seen.add(key);const L=norm(sub(at(prep.points,i),at(prep.points,j)))/scale;const w=1/Math.max(.5,L);adj[i].push([j,w]);adj[j].push([i,w])}
 const variants=[];
 for(const [name,mask,steps]of [["weight-only",[1,0,0],24],["lane-material",[0,1,1],24],["combined",[1,1,1],24]]){
  let cur=A.slice(),next=A.slice();let moves=0;
  for(let it=0;it<steps;it++){
   for(let i=0;i<n;i++)if(!fixed[i]){const neighbors=adj[i],total=neighbors.reduce((s,x)=>s+x[1],0);if(total<=0)continue;
    for(let k=0;k<3;k++)if(mask[k]){
     const old=cur[i*3+k],avg=neighbors.reduce((s,[j,w])=>s+w*cur[j*3+k],0)/total;let v=.5*old+.45*avg+.05*A[i*3+k];
     if(k===0)v=Math.max(1e-7,Math.min(1-1e-7,v));next[i*3+k]=v;if(v!==old)moves++;
    }
   }
   [cur,next]=[next,cur];
  }
  let fixedChange=0,maxDelta=[0,0,0],changed=0,freeClassChanged=0;
  for(let i=0;i<n;i++){if(fixed[i]){for(let k=0;k<3;k++)fixedChange+=Number(cur[i*3+k]!==A[i*3+k])}else{if(cur[3*i]<=0||cur[3*i]>=1)freeClassChanged++;let m=0;for(let k=0;k<3;k++){const d=Math.abs(cur[3*i+k]-A[3*i+k]);m=Math.max(m,d);maxDelta[k]=Math.max(maxDelta[k],d)}changed+=Number(m>0)}}
  assert.equal(fixedChange,0);assert.equal(freeClassChanged,0);
  variants.push({name,mask,steps,moves,changed,freeClassChanged,fixedChange,maxDelta,attributes:Array.from(cur)});
 }
 return {variants,materialFaces:Array.from(F),fixed:Array.from(fixed),baselineAttributes:Array.from(A),sourceHash:hash(buffers.lat)};
}
function area(t){return norm(cross(sub(t[1],t[0]),sub(t[2],t[0])))}
function metrics(P,B,Q,F,fixed){
 const n=P.length/3,seen=new Set(),stats={area:{bad:0,newBad:0,corrected:0,min:Infinity,max:0},edge:{bad:0,newBad:0,corrected:0,min:Infinity,max:0}},volume=t=>dot(t[0],cross(t[1],t[2]))/6;let V0=0,V=0,VB=0,maxFixedError=0;
 function addStat(s,r,old){const bad=r<.5||r>2,ob=old<.5||old>2;s.bad+=Number(bad);s.newBad+=Number(bad&&!ob);s.corrected+=Number(!bad&&ob);s.min=Math.min(s.min,r);s.max=Math.max(s.max,r)}
 for(let i=0;i<n;i++)if(fixed[i])maxFixedError=Math.max(maxFixedError,norm(sub(at(Q,i),at(B,i)))/scale);
 for(let f=0;f<F.length;f+=3){const ids=F.slice(f,f+3),p=ids.map(i=>at(P,i)),b=ids.map(i=>at(B,i)),q=ids.map(i=>at(Q,i)),a=area(p);assert(a>0);addStat(stats.area,area(q)/a,area(b)/a);V0+=volume(p);VB+=volume(b);V+=volume(q);
  for(let k=0;k<3;k++){const i=ids[k],j=ids[(k+1)%3],key=Math.min(i,j)*n+Math.max(i,j);if(seen.has(key))continue;seen.add(key);const L=norm(sub(at(P,i),at(P,j)));if(L/scale<.5)continue;addStat(stats.edge,norm(sub(at(Q,i),at(Q,j)))/L,norm(sub(at(B,i),at(B,j)))/L)}
 }
 return{...stats,volumeRatio:V/V0,baselineVolumeRatio:VB/V0,maxFixedErrorMm:maxFixedError,strictShapeGate:!stats.area.bad&&!stats.edge.bad&&V/V0>=.95&&V/V0<=1.05&&maxFixedError<.0001,releaseReady:false};
}
function rotate(q,v){const u=q.slice(0,3),c=cross(u,v);return add(v,add(mul(c,2*q[3]),mul(cross(u,c),2)))}
function unpose(t,v){return add(rotate([-t.q[0],-t.q[1],-t.q[2],t.q[3]],sub(v,t.p)),t.rest)}
function world([x,y,z]){return[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08]}
function auditVariants(prep,prepared,baseline,results,pose,buffers){
 assert(pose.actualAngle===84.0625&&pose.loaded===17&&pose.glError===0);
 const P=prep.points,F=prepared.materialFaces,n=P.length/3,fixed=prepared.fixed;
 assert.equal(baseline.length,P.length);
 const bone=exactRawMaterialSource(buffers.scap);assert(bone.materialGate.topologyOK&&bone.materialGate.materialReady&&bone.gate.sourceExact);
 const bp=Array.from({length:bone.positions.length/3},(_,i)=>mul(world(Array.from(bone.positions.subarray(i*3,i*3+3))),1/scale)),tri=Array.from({length:bone.faces.length/3},(_,i)=>[0,1,2].map(k=>bp[bone.faces[3*i+k]])),sampler=makeDepthSampler(tri);
 // Deterministic free-vertex sample spaced across the entire material list.
 // Separate fixed 21 previously identified seeds remain unchanged; this
 // sample is not a full bone-contact or triangle interior evaluation.
 const free=Array.from({length:n},(_,i)=>i).filter(i=>!fixed[i]),m=Math.min(2048,free.length);
 const ids=Array.from({length:m},(_,k)=>free[Math.floor((k+.5)*free.length/m)]);
 const d=(i,Q)=>{const a=sampler.depth(mul(at(P,i),1/scale)),b=sampler.depth(mul(unpose(pose.transforms.scap,at(Q,i)),1/scale));return a.resolved&&b.resolved?b.depth-a.depth:null};
 const b0=ids.map(i=>d(i,baseline));
 const rows=[];
 for(let k=0;k<results.length;k++){
  const Q=results[k],v=prepared.variants[k];assert.equal(Q.length,P.length);assert(Q.every(Number.isFinite));
  const shape=metrics(P,baseline,Q,F,fixed);assert(shape.maxFixedErrorMm<.0001);
  const b=ids.map(i=>d(i,Q)),contact={sampled:m,badBefore:0,badAfter:0,newBad:0,unresolved:0,maxBefore:-Infinity,maxAfter:-Infinity};
  for(let i=0;i<m;i++){if(b[i]===null||b0[i]===null){contact.unresolved++;continue}contact.badBefore+=Number(b0[i]>.1);contact.badAfter+=Number(b[i]>.1);contact.newBad+=Number(b0[i]<=.1&&b[i]>.1);contact.maxBefore=Math.max(contact.maxBefore,b0[i]);contact.maxAfter=Math.max(contact.maxAfter,b[i])}
  const {attributes,...meta}=v;rows.push({...meta,shape,contact,releaseReady:false});
 }
 return{scope:"Actual raw source point field with separately diffused free attributes (weight only, lane/material only, combined), exact original rigid vertices and source topology. Static global shape at 84.0625 and deterministic sampled free vertex scapula contact only; fixed 21 legacy origin problem unchanged. No clinical/anatomical/full continuous/real-device acceptance.",sourceHash:prepared.sourceHash,sourceVertices:n,sourceFaces:F.length/3,baseline:metrics(P,baseline,baseline,F,fixed),rows,releaseReady:false};
}
export {prepareVariants,auditVariants};
