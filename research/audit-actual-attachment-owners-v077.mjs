/** Research-only mapping of the normal app's actual legacy weight field
 * onto exact raw atlas points. Existing ownership only, never infer new pins.
 * Report source-space proximity, not signed depth or clinical attachment. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {reproduceStockGrid,transferExactGridWeights} from "./exact-source-grid-ownership-v077.mjs";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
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
function nearOwner(m,weights,d,r,landmark){
 const ids=[];for(let i=0;i<d.length;i++)if(d[i]<=r)ids.push(i);
 const owners=count(weights,ids),ranges={};for(const k of ["origin","insertion","free"]){let lo=Infinity,hi=-Infinity;for(const i of ids)if(owner(weights[i])===k){const v=Math.hypot(...sub(m.V[i],landmark));lo=Math.min(lo,v);hi=Math.max(hi,v)}ranges[k]=Number.isFinite(lo)?[lo,hi]:null}
 assert.equal(owners.origin+owners.insertion+owners.free,ids.length);
 return {vertices:ids.length,owners,landmarkDistanceByOwnerMm:ranges};
}
function auditActualOwners(records,buffers){
 assert.equal(records.length,2);
 for(const [k,v] of Object.entries(identities))assert.equal(sha(buffers[k]),v,"exact pinned SHA256 "+k);
 const lat=mapOwners(records.find(x=>x.spec.id==="v59Lat"),buffers.lat,1.5,true),ant=mapOwners(records.find(x=>x.spec.id==="v60DeltAnt"),buffers.ant,1);
 const scap=read(buffers.scap),clav=read(buffers.clav),ac=[-147.16389,-62.15942,1357.28268],ai=[-91.16020,.02043,1201.5];
 const ld=proximity(lat.mesh,scap),ad=proximity(ant.mesh,scap),cd=proximity(ant.mesh,clav);
 const rows=[];
 for(const r of [.5,1,2,3,5]){
  const both=Float64Array.from(ad,(x,i)=>cd[i]<=r?x:Infinity),scapOnly=Float64Array.from(ad,(x,i)=>cd[i]>r?x:Infinity);
  rows.push({radiusMm:r,latScapula:nearOwner(lat.mesh,lat.weights,ld,r,ai),anteriorScapula:nearOwner(ant.mesh,ant.weights,ad,r,ac),anteriorClavicle:nearOwner(ant.mesh,ant.weights,cd,r,ac),anteriorBoth:nearOwner(ant.mesh,ant.weights,both,r,ac),anteriorScapulaOnly:nearOwner(ant.mesh,ant.weights,scapOnly,r,ac)});
 }
 const face=19947,ids=Array.from(ant.mesh.F.subarray(face*3,face*3+3));
 const rawFaceDiagnostic={scope:"Raw STL triangle index only; not an asserted correspondence to the precise chart triangle ID.",face,ids,coordinatesMm:ids.map(i=>ant.mesh.V[i]),weights:ids.map(i=>ant.weights[i]),scapulaDistancesWithin5Mm:ids.map(i=>Number.isFinite(ad[i])?ad[i]:null),clavicleDistancesWithin5Mm:ids.map(i=>Number.isFinite(cd[i])?cd[i]:null)};
 return {scope:"Actual ordinary viewer stock weight fields exactly transferred to pinned atlas neutral source. No bone or pin changes, no chart owner reconstruction claim or anatomy/real-device acceptance.",allSourceSHA256:identities,stockRestBitsVerified:true,actualWeightTransfer:true,lat:{stock:lat.stock,raw:lat.raw,material:lat.material,bones:lat.bones},anterior:{stock:ant.stock,raw:ant.raw,bones:ant.bones},rows,rawFaceDiagnostic,releaseReady:false};
}
export {auditActualOwners};