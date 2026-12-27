/** Research-only rigid source owner contact audit using normal app pose snapshots
 * onto exact raw atlas points. Existing ownership only, never infer new pins.
 * Report source-space depth samples only after a closed topology check; not a clinical attachment. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {reproduceStockGrid,transferExactGridWeights} from "./exact-source-grid-ownership-v077.mjs";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
const sha=b=>createHash("sha256").update(b).digest("hex");
function read(buf){const n=buf.readUInt32LE(80);assert.equal(buf.length,84+50*n);const V=[],F=new Uint32Array(n*3),map=new Map();for(let f=0;f<n;f++)for(let j=0;j<3;j++){const k=96+50*f+12*j,p=[buf.readFloatLE(k),buf.readFloatLE(k+4),buf.readFloatLE(k+8)];assert(p.every(Number.isFinite));let i=map.get(p.join(","));if(i===undefined){i=V.length;V.push(p);map.set(p.join(","),i)}F[3*f+j]=i}return {V,F,n}}

const sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,t)=>a.map(x=>x*t),dot=(a,b)=>a.reduce((n,x,i)=>n+x*b[i],0),norm2=a=>dot(a,a);
function seg2(p,a,b){const v=sub(b,a),d=norm2(v),t=d?Math.max(0,Math.min(1,dot(sub(p,a),v)/d)):0;return norm2(sub(p,add(a,mul(v,t))))}
// Exact closest triangle point via barycentric plane projection plus exact
// closest edge when outside; handles degenerate source triangles.
function tri2(p,a,b,c){
 const u=sub(b,a),v=sub(c,a),w=sub(p,a),uu=dot(u,u),vv=dot(v,v),uv=dot(u,v),wu=dot(w,u),wv=dot(w,v),den=uu*vv-uv*uv;
 if(den>1e-18){const s=(wu*vv-wv*uv)/den,t=(wv*uu-wu*uv)/den;if(s>=0&&t>=0&&s+t<=1)return norm2(sub(w,add(mul(u,s),mul(v,t))))}
 return Math.min(seg2(p,a,b),seg2(p,b,c),seg2(p,c,a))
}
assert.equal(tri2([.2,.2,2],[0,0,0],[1,0,0],[0,1,0]),4);assert.equal(tri2([2,0,0],[0,0,0],[1,0,0],[0,1,0]),1);assert.equal(tri2([0,1,0],[0,0,0],[0,0,0],[1,0,0]),1);


const bound=V=>[0,1,2].map(k=>{let lo=Infinity,hi=-Infinity;for(const p of V){lo=Math.min(lo,p[k]);hi=Math.max(hi,p[k])}return [lo,hi]});
const norm=a=>Math.sqrt(norm2(a)),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const key=(x,y,z)=>x+":"+y+":"+z;
function proximity(target,bone,maxDistance=5){
 const bb=bound(bone.V),tb=bound(target.V),cell=5,bins=new Map(),r=maxDistance;
 for(let i=0;i<bone.n;i++){const t=[bone.V[bone.F[3*i]],bone.V[bone.F[3*i+1]],bone.V[bone.F[3*i+2]]],a=bound(t);
  if(a.some(([lo,hi],k)=>hi+r<tb[k][0]||lo-r>tb[k][1]))continue;
  const b=a.map(([lo,hi])=>[Math.floor((lo-r)/cell),Math.floor((hi+r)/cell)]);
  for(let x=b[0][0];x<=b[0][1];x++)for(let y=b[1][0];y<=b[1][1];y++)for(let z=b[2][0];z<=b[2][1];z++){const k=key(x,y,z);let l=bins.get(k);if(!l)bins.set(k,l=[]);l.push(i)}
 }
 const dist=new Float64Array(target.V.length).fill(Infinity);
 for(let i=0;i<target.V.length;i++){const p=target.V[i];if(bb.some(([lo,hi],j)=>p[j]<lo-r||p[j]>hi+r))continue;const list=bins.get(key(...p.map(x=>Math.floor(x/cell))));if(!list)continue;let d=r*r+1e-9;for(const j of list)d=Math.min(d,tri2(p,bone.V[bone.F[3*j]],bone.V[bone.F[3*j+1]],bone.V[bone.F[3*j+2]]));if(d<=r*r)dist[i]=Math.sqrt(d)}
 return dist;
}

const identities={lat:"46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5",ant:"89f2568231a3f44d4de8119e8d3a5de8303ce18b607338be448e4de9169fcb9e",scap:"c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b",clav:"f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be"};
const scale=.00555,toWorld=([x,y,z])=>[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08];
const B=x=>Buffer.from(x.buffer,x.byteOffset,x.byteLength),H=x=>sha(B(x));
const owner=w=>w===0?"origin":w===1?"insertion":"free";
function count(weights,ids=weights.keys()){const c={origin:0,insertion:0,free:0};for(const i of ids)c[owner(weights[i])]++;return c}
function mapOwners(record,buf,gridMm,lat=false){
 const {V,F,n}=read(buf),world=new Float64Array(n*9),raw=Float64Array.from(V.flatMap(toWorld));
 for(let i=0;i<F.length;i++)world.set(toWorld(V[F[i]]),i*3);
 const stockRest=Float32Array.from(record.rest),stockWeights=Float32Array.from(record.weights);
 assert.equal(stockRest.length/3,stockWeights.length);
 const sourceGrid=reproduceStockGrid({rawWorldCorners:world,gridWorld:gridMm*scale});
 assert.equal(sourceGrid.vertices.length,stockRest.length);
 assert.equal(H(sourceGrid.vertices),H(stockRest),"actual stock geometry must exactly match original cluster");
 if(lat)assert.equal(H(stockRest),"1000ac0f0144b5f3dae57fc3a27aa85087fc276cc254662c5e43255d9cf00de0");
 const result=transferExactGridWeights({rawWorldCorners:world,gridWorld:gridMm*scale,stockRest,stockWeights,candidateRawPositions:raw});
 assert(result.stockRestExact&&result.sourceOwnersInherited&&!result.releaseReady);assert.equal(result.weights.length,V.length);
 let material=null;
 if(lat){
  const z=exactRawMaterialSource(buf);assert(z.materialGate.topologyOK);assert.equal(z.positions.length/3,113996);
  const q=new Float64Array(z.positions.length);for(let i=0;i<z.positions.length;i+=3)q.set(toWorld(z.positions.subarray(i,i+3)),i);
  const transfer=transferExactGridWeights({rawWorldCorners:world,gridWorld:gridMm*scale,stockRest,stockWeights,candidateRawPositions:q});
  assert(transfer.stockRestExact&&transfer.sourceOwnersInherited);
  material={vertices:z.positions.length/3,faces:z.faces.length/3,owners:count(transfer.weights),weightsSHA:H(transfer.weights)};
  const rawWeightByPosition=new Map(V.map((v,i)=>[v.join(","),result.weights[i]]));
  for(let i=0;i<z.positions.length;i+=3)assert.equal(transfer.weights[i/3],rawWeightByPosition.get(Array.from(z.positions.subarray(i,i+3)).join(",")));
 }
 return {mesh:{V,F,n},weights:result.weights,stock:{vertices:stockWeights.length,restSHA:H(stockRest),weightsSHA:H(stockWeights),owners:count(stockWeights)},raw:{vertices:V.length,faces:n,weightsSHA:H(result.weights),owners:count(result.weights)},material,bones:{origin:record.spec.a,insertion:record.spec.b}};
}

const eps=1e-7, len=a=>Math.hypot(...a),edges=t=>[sub(t[1],t[0]),sub(t[2],t[1]),sub(t[0],t[2])];
function sep(A,B){const e=edges(A),f=edges(B),n=cross(e[0],e[1]),m=cross(f[0],f[1]),axes=[n,m];for(const a of e)for(const b of f)axes.push(cross(a,b));for(const a of e)axes.push(cross(n,a));for(const b of f)axes.push(cross(m,b));
 for(const a of axes){const l=len(a);if(l<1e-12)continue;const x=A.map(p=>dot(p,a)/l),y=B.map(p=>dot(p,a)/l);if(Math.max(...x)<Math.min(...y)-eps||Math.max(...y)<Math.min(...x)-eps)return true}return false}
const A=[[0,0,0],[1,0,0],[0,1,0]];
assert(sep(A,[[2,0,0],[3,0,0],[2,1,0]]));assert(sep(A,[[0,0,1],[1,0,1],[0,1,1]]));assert(!sep(A,[[.2,.2,-1],[.2,.2,1],[.5,.2,0]]));assert(!sep(A,[[0,0,0],[-1,0,0],[0,-1,0]]));assert(!sep(A,A));

const add3=(a,b)=>a.map((x,i)=>x+b[i]),mul3=(a,t)=>a.map(x=>x*t);
function rotate(q,v){const u=q.slice(0,3),c=cross(u,v);return add3(v,add3(mul3(c,2*q[3]),mul3(cross(u,c),2)))}
function checkTransform(t){assert(t&&Array.isArray(t.q)&&t.q.length===4&&t.q.every(Number.isFinite));assert(Math.abs(Math.hypot(...t.q)-1)<1e-9);for(const k of ["p","rest"])assert(Array.isArray(t[k])&&t[k].length===3&&t[k].every(Number.isFinite))}
function pose(t,v){return add3(rotate(t.q,sub(v,t.rest)),t.p)}
function unpose(t,v){return add3(rotate([-t.q[0],-t.q[1],-t.q[2],t.q[3]],sub(v,t.p)),t.rest)}
const tq={q:[0,0,Math.sqrt(.5),Math.sqrt(.5)],p:[1,2,3],rest:[0,0,0]};
assert(Math.hypot(...sub(pose(tq,[1,0,0]),[1,3,3]))<1e-12);assert(Math.hypot(...sub(unpose(tq,pose(tq,[.2,3,-1])),[.2,3,-1]))<1e-12);
function triangles(mesh,ids,points){return ids.map(i=>({id:i,t:[points[mesh.F[i*3]],points[mesh.F[i*3+1]],points[mesh.F[i*3+2]]]}))}
function directPairs(target,bone){
 const cell=3,range=t=>bound(t).map(([lo,hi])=>[Math.floor((lo-eps)/cell),Math.floor((hi+eps)/cell)]),bins=new Map();
 const box=bone.reduce((v,t)=>{const b=bound(t.t);return v.map(([lo,hi],k)=>[Math.min(lo,b[k][0]),Math.max(hi,b[k][1])])},[0,1,2].map(()=>[Infinity,-Infinity]));
 for(let i=0;i<bone.length;i++){const r=range(bone[i].t);for(let x=r[0][0];x<=r[0][1];x++)for(let y=r[1][0];y<=r[1][1];y++)for(let z=r[2][0];z<=r[2][1];z++){const k=key(x,y,z);let v=bins.get(k);if(!v)bins.set(k,v=[]);v.push(i)}}
 let broad=0;const hit=new Set(),targetIds=new Set(),boneIds=new Set();
 for(const a of target){
  const bb=bound(a.t);if(bb.some(([lo,hi],j)=>hi<box[j][0]-eps||lo>box[j][1]+eps))continue;
  const r=range(a.t),near=new Set();for(let x=r[0][0];x<=r[0][1];x++)for(let y=r[1][0];y<=r[1][1];y++)for(let z=r[2][0];z<=r[2][1];z++)for(const j of bins.get(key(x,y,z))||[])near.add(j);
  for(const j of near){broad++;if(!sep(a.t,bone[j].t)){hit.add(a.id+":"+bone[j].id);targetIds.add(a.id);boneIds.add(bone[j].id)}}
 }
 return {broad,hit,targetIds,boneIds};
}
const p0=A.map(x=>x),near=directPairs([{id:1,t:p0}],[{id:10,t:p0},{id:11,t:p0.map(x=>add3(x,[0,0,2]))}]);assert.equal(near.hit.size,1);assert(near.hit.has("1:10"));
function fixedFaces(m){const ids=[];for(let i=0;i<m.mesh.n;i++){const f=m.mesh.F.subarray(i*3,i*3+3);if(f.every(v=>m.weights[v]===0))ids.push(i)}return ids}
function reportPairs(base,current,mesh,landmark){
 const fresh=[...current.hit].filter(x=>!base.hit.has(x)).sort(),removed=[...base.hit].filter(x=>!current.hit.has(x));
 const ids=[...new Set(fresh.map(x=>Number(x.split(":")[0])))].sort((a,b)=>a-b);
 let area=0,lo=Infinity,hi=-Infinity;for(const i of ids){const f=[mesh.V[mesh.F[i*3]],mesh.V[mesh.F[i*3+1]],mesh.V[mesh.F[i*3+2]]];area+=Math.hypot(...cross(sub(f[1],f[0]),sub(f[2],f[0])))*.5;const center=f[0].map((_,k)=>(f[0][k]+f[1][k]+f[2][k])/3),d=Math.hypot(...sub(center,landmark));lo=Math.min(lo,d);hi=Math.max(hi,d)}
 return {broadCandidates:current.broad,sourceUnseparatedPairs:base.hit.size,poseUnseparatedPairs:current.hit.size,newUnseparatedPairs:fresh.length,removedPairs:removed.length,newTargetFaces:ids.length,newTargetSourceAreaMm2:area,newTargetFaceLandmarkRangeMm:ids.length?[lo,hi]:null,newPairHash:sha(Buffer.from(JSON.stringify(fresh))),newFaceIds:ids.slice(0,30)};
}

const expectedContact={"lat:0":0,"lat:84.0625":93,"lat:90":43,"ant:0":0,"ant:4.53125":505,"ant:4.71875":522,"ant:90":712};
function stats(){return {samples:0,resolved:0,unresolved:0,maxAdditionalDepthMm:-Infinity,overPoint1:0,overPoint101:0,worst:[]}}
function record(s,rest,posed,meta){
 s.samples++;
 if(!rest.resolved||!posed.resolved){s.unresolved++;return}
 s.resolved++;const extra=posed.depth-rest.depth;s.maxAdditionalDepthMm=Math.max(s.maxAdditionalDepthMm,extra);
 if(extra>.1)s.overPoint1++;if(extra>.101)s.overPoint101++;
 if(extra>.1){s.worst.push({...meta,restDepthMm:rest.depth,poseDepthMm:posed.depth,additionalDepthMm:extra});s.worst.sort((a,b)=>b.additionalDepthMm-a.additionalDepthMm);if(s.worst.length>40)s.worst.pop()}
}
function finite(s){if(!Number.isFinite(s.maxAdditionalDepthMm))s.maxAdditionalDepthMm=null;return s}
function bary(a,b,c,u,v){return a.map((x,i)=>x*(1-u-v)+b[i]*u+c[i]*v)}
function auditRigidOwnerDepth(records,buffers,poses){
 for(const [k,v] of Object.entries(identities))assert.equal(sha(buffers[k]),v);
 const lat=mapOwners(records.find(x=>x.spec.id==="v59Lat"),buffers.lat,1.5,true),ant=mapOwners(records.find(x=>x.spec.id==="v60DeltAnt"),buffers.ant,1);
 const scap=read(buffers.scap),bonePoints=scap.V.map(v=>mul3(toWorld(v),1/scale)),bone=triangles(scap,Array.from({length:scap.n},(_,i)=>i),bonePoints);
 const output={scope:"Actual normal WebKit rigid-origin points and raw source fixed triangle interior samples; closed source topology gate and multi-ray depth sampling. Not a signed-distance certificate for the whole surface or a precise chart.",sourceIdentity:identities,rawStockTransferExact:true,rows:[],releaseReady:false,topologyOK:false};
 let sampler;
 try{
  const a=exactRawMaterialSource(buffers.scap);assert(a.gate.sourceExact&&a.gate.topologyOK&&a.materialGate.topologyOK&&a.materialGate.materialReady,"closed material topology unavailable");
  const V=Array.from({length:a.positions.length/3},(_,i)=>mul3(toWorld(Array.from(a.positions.subarray(i*3,i*3+3))),1/scale));
  const F=Array.from({length:a.faces.length/3},(_,i)=>[0,1,2].map(k=>V[a.faces[3*i+k]]));
  sampler=makeDepthSampler(F);output.topologyOK=true;output.boneTopology={faces:F.length,vertices:V.length,sourceFaces:a.sourceFaces.length/3,omittedIsolatedPairs:a.omittedPairs.length,components:a.materialGate.components,sourceCornerExact:a.gate.sourceExact,samplerBounds:sampler.bounds};
 }catch(e){output.unresolvedTopology=String(e);return output}
 const targets={lat:{m:lat},ant:{m:ant}};
 for(const t of Object.values(targets)){
  t.ids=fixedFaces(t.m);t.fixedVertices=Array.from(t.m.weights.keys()).filter(i=>t.m.weights[i]===0);
  t.source=t.m.mesh.V.map(v=>mul3(toWorld(v),1/scale));t.base=directPairs(triangles(t.m.mesh,t.ids,t.source),bone);t.depthCache=new Map();
 }
 for(const p of poses){
  assert.equal(p.actualAngle,p.angle);assert.equal(p.loaded,17);assert.equal(p.glError,0);
  for(const t of Object.values(p.transforms))checkTransform(t);
  const sampleErrors={};
  for(const [k,samples] of Object.entries(p.samples)){const r=records.find(x=>x.spec.id===(k==="lat"?"v59Lat":"v60DeltAnt"));let err=0;for(const x of samples){assert.equal(r.weights[x.index],0);const v=r.rest.slice(x.index*3,x.index*3+3),q=pose(p.transforms[k],v);err=Math.max(err,Math.hypot(...sub(q,x.point))/scale)}sampleErrors[k]=err;assert(err<.0001,"normal stock origin is not rigid under sampled transform")}
  for(const [k,t] of Object.entries(targets)){
   if(k==="lat"&&!([0,84.0625,90].includes(p.angle)))continue;
   if(k==="ant"&&!([0,4.53125,4.71875,90].includes(p.angle)))continue;
   const q=t.m.mesh.V.map(v=>mul3(unpose(p.transforms.scap,pose(p.transforms[k],toWorld(v))),1/scale));
   const hit=directPairs(triangles(t.m.mesh,t.ids,q),bone),fresh=[...hit.hit].filter(x=>!t.base.hit.has(x)),faceIds=[...new Set(fresh.map(v=>Number(v.split(":")[0])))].sort((a,b)=>a-b);
   assert.equal(fresh.length,expectedContact[k+":"+p.angle],"normal rig/source result changed since independent 10:30 audit");
   const vertex=stats(),interior=stats();
   for(const i of t.fixedVertices){
    if(!t.depthCache.has(i))t.depthCache.set(i,sampler.depth(t.source[i]));
    record(vertex,t.depthCache.get(i),sampler.depth(q[i]),{rawVertex:i,sourceAtlasMm:t.m.mesh.V[i]});
   }
   const division=p.angle===90&&k==="ant"?8:16;
   for(const f of faceIds){
    const [i,j,k0]=t.m.mesh.F.subarray(f*3,f*3+3);
    for(let a=0;a<=division;a++)for(let b=0;b<=division-a;b++){
     const u=a/division,v=b/division,rest=bary(t.source[i],t.source[j],t.source[k0],u,v),posed=bary(q[i],q[j],q[k0],u,v);
     record(interior,sampler.depth(rest),sampler.depth(posed),{rawFace:f,barycentric:[1-u-v,u,v],sourceAtlasMm:bary(t.m.mesh.V[i],t.m.mesh.V[j],t.m.mesh.V[k0],u,v)});
    }
   }
   output.rows.push({angle:p.angle,target:k,allFixedRawVertices:t.fixedVertices.length,newSATpairs:fresh.length,newSATfaces:faceIds.length,barycentricDivision:division,sampleErrorsMm:sampleErrors,vertex:finite(vertex),faceSamples:finite(interior),rayUnresolvedNotAccepted:true});
  }
 }
 return output;
}
export {auditRigidOwnerDepth};