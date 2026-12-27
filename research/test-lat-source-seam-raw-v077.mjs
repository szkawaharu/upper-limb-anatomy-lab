/**
 * Research-only independent raw BodyParts3D latissimus source check.
 * Exact triangle coordinates preserved; no anatomical owner assignment.
 * One public pinned atlas file, no private charts or artifacts.
 */
import {createHash} from "node:crypto";
import {auditSourceSeamCandidate} from "./source-seam-gate-v077.mjs";
import {deriveMaterialFaceView} from "./derive-material-face-view-v077.mjs";
import assert from "node:assert/strict";
const url="https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/FMA13358.stl";
const expected="46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5";
let buf,error;
for(let i=0;i<3;i++){try{const r=await fetch(url,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error("HTTP "+r.status);buf=Buffer.from(await r.arrayBuffer());break}catch(e){error=e;if(i<2)await new Promise(r=>setTimeout(r,1000*(i+1)))}}
if(!buf)throw error;assert.equal(createHash("sha256").update(buf).digest("hex"),expected);
const n=buf.readUInt32LE(80);assert.equal(buf.length,84+50*n);assert.equal(n,227978);
const V=[],F=new Uint32Array(3*n),map=new Map(),edges=new Map(),normals=new Float64Array(3*n);
const edgeKey=(a,b)=>a<b?a+":"+b:b+":"+a;
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
for(let i=0;i<n;i++){
 for(let j=0;j<3;j++){const off=96+i*50+j*12,p=[buf.readFloatLE(off),buf.readFloatLE(off+4),buf.readFloatLE(off+8)];assert(p.every(Number.isFinite));let k=map.get(p.join(","));if(k===undefined){k=V.length/3;map.set(p.join(","),k);V.push(...p)}F[3*i+j]=k}
 const a=F[3*i],b=F[3*i+1],c=F[3*i+2];assert.equal(new Set([a,b,c]).size,3);
 const x=[0,1,2].map(k=>V[3*b+k]-V[3*a+k]),y=[0,1,2].map(k=>V[3*c+k]-V[3*a+k]),cr=cross(x,y),mag=Math.hypot(...cr);assert(mag>0);normals.set(cr.map(v=>v/mag),3*i);
 for(let j=0;j<3;j++){const k=3*i+j,u=F[k],v=F[3*i+(j+1)%3],key=edgeKey(u,v);let r=edges.get(key);if(!r)edges.set(key,r=[]);r.push(k)}
}
assert.equal(V.length/3,113929);
function dsu(n){const p=Int32Array.from({length:n},(_,i)=>i),rank=new Uint8Array(n);const root=i=>{while(p[i]!==i){p[i]=p[p[i]];i=p[i]}return i};return {root,join(a,b){a=root(a);b=root(b);if(a===b)return;if(rank[a]<rank[b])p[a]=b;else{p[b]=a;if(rank[a]===rank[b])rank[a]++}}}}
const face=dsu(n),corner=dsu(3*n),end=k=>Math.floor(k/3)*3+(k%3+1)%3;
function glue(a,b){assert.equal(F[a],F[end(b)]);assert.equal(F[end(a)],F[b]);corner.join(a,end(b));corner.join(end(a),b)}
let two=0,four=0;for(const r of edges.values()){
 if(r.length===2){two++;glue(r[0],r[1]);face.join(Math.floor(r[0]/3),Math.floor(r[1]/3))}
 else if(r.length===4)four++;
 else throw Error("unexpected source edge degree "+r.length)
}
assert.equal(four,32);
const same=(a,b)=>face.root(Math.floor(a/3))===face.root(Math.floor(b/3));
const normalDot=(a,b)=>{a=Math.floor(a/3)*3;b=Math.floor(b/3)*3;return normals[a]*normals[b]+normals[a+1]*normals[b+1]+normals[a+2]*normals[b+2]};
function score(a,b){return [Number(same(a[0],b[0]))+Number(same(a[1],b[1])),normalDot(a[0],b[0])+normalDot(a[1],b[1])]}
for(const r of edges.values())if(r.length===4){const a=r.filter(k=>F[k]<F[end(k)]),b=r.filter(k=>F[k]>F[end(k)]);assert.equal(a.length,2);assert.equal(b.length,2);const x=score(a,b),y=score(a,[b[1],b[0]]);if(y[0]>x[0]||y[0]===x[0]&&y[1]>x[1])b.reverse();glue(a[0],b[0]);glue(a[1],b[1])}
const C=[],CF=new Uint32Array(F.length),remap=new Map();
for(let k=0;k<F.length;k++){const root=corner.root(k);let i=remap.get(root);if(i===undefined){i=C.length/3;remap.set(root,i);const v=F[k]*3;C.push(V[v],V[v+1],V[v+2])}CF[k]=i}
// At this stage no anatomical attachment registry exists: zero is a
// sentinel for unassigned/free, not a clinically valid attachment map.
const gate=auditSourceSeamCandidate({sourcePositions:V,sourceFaces:F,candidatePositions:C,candidateFaces:CF,sourceOwner:new Uint8Array(V.length/3),candidateOwner:new Uint8Array(C.length/3)});
assert(gate.topologyOK&&gate.sourceExact&&gate.ownersExact);assert.equal(gate.faces,n);assert(!gate.releaseReady);assert(!gate.materialReady,"zero-volume component must not be accepted");
const material=deriveMaterialFaceView({positions:C,faces:CF,owners:new Uint8Array(C.length/3)});
assert(material.ok && material.sourceRetained && !material.releaseReady);assert.equal(material.omittedPairs.length,1);assert.equal(material.sourceFaceCount,n);assert.equal(material.derivedFaceCount,n-2);assert(material.material.topologyOK);assert.equal(material.sourceFaceIds.length,n-2);assert.equal(material.material.components.length,9);
console.log("V077_DERIVED_MATERIAL_REPORT "+JSON.stringify({scope:"Derived view only; original retained; one disconnected exact coincident opposite face pair omitted, all other source faces and positions preserved. Tiny positive components retained, no anatomical ownership or production acceptance.",sourceFaces:material.sourceFaceCount,derivedFaces:material.derivedFaceCount,omittedPairs:material.omittedPairs.length,gate:material.material,releaseReady:false}));
console.log("V077_RAW_SEAM_REPORT "+JSON.stringify({scope:"Independent actual public source seam audit; no anatomical owner registry, no geometry moved or removed, no deformation, no physical device or release approval.",rawSHA:expected,sourceEdgeTwo:two,sourceEdgeFour:four,gate}));
