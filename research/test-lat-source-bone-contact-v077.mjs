/** Research-only conservative raw source triangle contact audit. SAT
 * unresolved/overlap is not signed penetration or a medically verified
 * footprint. Source vertex identities and original geometry untouched. */
import {readPinnedSource} from "./read-pinned-lat-atlas-v077.mjs";
import {createHash} from "node:crypto";
import assert from "node:assert/strict";
const read=b=>{const n=b.readUInt32LE(80);assert.equal(b.length,84+n*50);const t=[];for(let i=0;i<n;i++){const p=[];for(let j=0;j<3;j++){const k=96+50*i+12*j;p.push([b.readFloatLE(k),b.readFloatLE(k+4),b.readFloatLE(k+8)])}t.push(p)}return t};
const sub=(a,b)=>a.map((x,i)=>x-b[i]),dot=(a,b)=>a.reduce((n,x,i)=>n+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],len=a=>Math.hypot(...a),edges=t=>[sub(t[1],t[0]),sub(t[2],t[1]),sub(t[0],t[2])];
const eps=1e-7;
function sep(A,B){const e=edges(A),f=edges(B),n=cross(e[0],e[1]),m=cross(f[0],f[1]),axes=[n,m];for(const a of e)for(const b of f)axes.push(cross(a,b));for(const a of e)axes.push(cross(n,a));for(const b of f)axes.push(cross(m,b));
 for(const a of axes){const l=len(a);if(l<1e-12)continue;const x=A.map(p=>dot(p,a)/l),y=B.map(p=>dot(p,a)/l);if(Math.max(...x)<Math.min(...y)-eps||Math.max(...y)<Math.min(...x)-eps)return true}return false}
const A=[[0,0,0],[1,0,0],[0,1,0]];
assert(sep(A,[[2,0,0],[3,0,0],[2,1,0]]));assert(sep(A,[[0,0,1],[1,0,1],[0,1,1]]));assert(!sep(A,[[.2,.2,-1],[.2,.2,1],[.5,.2,0]]));assert(!sep(A,[[0,0,0],[-1,0,0],[0,-1,0]]));assert(!sep(A,A));
const [a,b]=await Promise.all([readPinnedSource("FMA13358.stl"),readPinnedSource("FMA23130.stl")]),lat=read(a),bone=read(b),cell=3,bounds=t=>[0,1,2].map(k=>[Math.min(...t.map(p=>p[k])),Math.max(...t.map(p=>p[k]))]),range=t=>bounds(t).map(([lo,hi])=>[Math.floor((lo-eps)/cell),Math.floor((hi+eps)/cell)]),key=(x,y,z)=>x+":"+y+":"+z,bins=new Map();
const box=bone.reduce((v,t)=>{const r=bounds(t);return v.map(([lo,hi],k)=>[Math.min(lo,r[k][0]),Math.max(hi,r[k][1])])},[0,1,2].map(()=>[Infinity,-Infinity]));
for(let i=0;i<bone.length;i++){const r=range(bone[i]);for(let x=r[0][0];x<=r[0][1];x++)for(let y=r[1][0];y<=r[1][1];y++)for(let z=r[2][0];z<=r[2][1];z++){const k=key(x,y,z);let v=bins.get(k);if(!v)bins.set(k,v=[]);v.push(i)}}
let broad=0,unseparated=0;const latIds=new Set(),boneIds=new Set(),pairIds=[],zdepth=[];
for(let i=0;i<lat.length;i++){
 const t=lat[i],bb=bounds(t);if(bb.some(([lo,hi],j)=>hi<box[j][0]-eps||lo>box[j][1]+eps))continue;const r=range(t),near=new Set();
 for(let x=r[0][0];x<=r[0][1];x++)for(let y=r[1][0];y<=r[1][1];y++)for(let z=r[2][0];z<=r[2][1];z++)for(const j of bins.get(key(x,y,z))||[])near.add(j);
 for(const j of near){broad++;if(!sep(t,bone[j])){unseparated++;latIds.add(i);boneIds.add(j);pairIds.push([i,j]);}}
}
for(const i of latIds){const z=lat[i].reduce((n,p)=>n+p[2]/3,0);zdepth.push(box[2][1]-z)}
const sha=b=>createHash("sha256").update(b).digest("hex");
pairIds.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);const result={scope:"Conservative raw source triangle SAT; unseparated pairs includes touch and numeric tolerance; not signed bone penetration or an identified footprint.",latSHA:sha(a),humerusSHA:sha(b),broadCandidates:broad,unseparatedPairs:unseparated,latSourceFaces:latIds.size,humerusSourceFaces:boneIds.size,proximalDepthRangeMm:zdepth.length?[Math.min(...zdepth),Math.max(...zdepth)]:null,pairIdentitySHA:sha(Buffer.from(JSON.stringify(pairIds))),releaseReady:false};
console.log("V077_LAT_SOURCE_CONTACT "+JSON.stringify(result));
