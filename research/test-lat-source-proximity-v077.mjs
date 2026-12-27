/**
 * Research-only source-space distance audit. Uses immutable public atlas lat
 * and humerus raw triangles. Nearest surface proximity is not an identified
 * tendon footprint, bone penetration, anatomical certification, or new pin.
 */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
const root="https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/";
const sha=b=>createHash("sha256").update(b).digest("hex");
async function get(name){let err;for(let i=0;i<3;i++){try{const r=await fetch(root+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error("HTTP "+r.status+" "+name);return Buffer.from(await r.arrayBuffer())}catch(e){err=e;if(i<2)await new Promise(r=>setTimeout(r,1000*(i+1)))}}throw err}
function read(buf){const n=buf.readUInt32LE(80);assert.equal(buf.length,84+50*n);const V=[],F=new Uint32Array(n*3),map=new Map();for(let f=0;f<n;f++)for(let j=0;j<3;j++){const k=96+50*f+12*j,p=[buf.readFloatLE(k),buf.readFloatLE(k+4),buf.readFloatLE(k+8)];assert(p.every(Number.isFinite));let i=map.get(p.join(","));if(i===undefined){i=V.length;V.push(p);map.set(p.join(","),i)}F[3*f+j]=i}return {V,F,n}}
const [latBuf,humBuf]=await Promise.all([get("FMA13358.stl"),get("FMA23130.stl")]);
assert.equal(sha(latBuf),"46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5");
const lat=read(latBuf),bone=read(humBuf);assert.equal(lat.V.length,113929);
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
const bounds=V=>[0,1,2].map(k=>{let lo=Infinity,hi=-Infinity;for(const p of V){lo=Math.min(lo,p[k]);hi=Math.max(hi,p[k])}return [lo,hi]});
const bb=bounds(bone.V),lb=bounds(lat.V),radius=5,cell=5,bins=new Map();
const key=(x,y,z)=>x+":"+y+":"+z;
for(let i=0;i<bone.n;i++){
 const t=[bone.V[bone.F[3*i]],bone.V[bone.F[3*i+1]],bone.V[bone.F[3*i+2]]],a=bounds(t);
 if(a.some(([lo,hi],k)=>hi+radius<lb[k][0]||lo-radius>lb[k][1]))continue;
 const b=a.map(([lo,hi])=>[Math.floor((lo-radius)/cell),Math.floor((hi+radius)/cell)]);
 for(let x=b[0][0];x<=b[0][1];x++)for(let y=b[1][0];y<=b[1][1];y++)for(let z=b[2][0];z<=b[2][1];z++){const k=key(x,y,z);let l=bins.get(k);if(!l)bins.set(k,l=[]);l.push(i)}
}
const dist=new Float64Array(lat.V.length).fill(Infinity);
for(let i=0;i<lat.V.length;i++){const p=lat.V[i];if(bb.some(([lo,hi],j)=>p[j]<lo-radius||p[j]>hi+radius))continue;const k=key(...p.map(x=>Math.floor(x/cell)));const list=bins.get(k);if(!list)continue;let d=radius*radius+1e-10;for(const j of list)d=Math.min(d,tri2(p,bone.V[bone.F[3*j]],bone.V[bone.F[3*j+1]],bone.V[bone.F[3*j+2]]));if(d<=25)dist[i]=Math.sqrt(d)}
const proxy=[[-174,-93,1300],[-185,-92,1280]];
let minProxy=Infinity,near8=0,near5=0;for(const p of lat.V){const d=Math.sqrt(seg2(p,...proxy));minProxy=Math.min(d,minProxy);if(d<8)near8++;if(d<5)near5++}
const proxyToBone=proxy.map(p=>{let d=Infinity;for(let i=0;i<bone.n;i++)d=Math.min(d,tri2(p,bone.V[bone.F[3*i]],bone.V[bone.F[3*i+1]],bone.V[bone.F[3*i+2]]));return Math.sqrt(d)});
const counts=[.25,.5,1,2,3,5].map(r=>({radiusMm:r,vertices:Array.from(dist).filter(x=>x<=r).length}));
function components(r){const parent=Int32Array.from({length:lat.V.length},(_,j)=>j),root=i=>{while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i]}return i};for(let j=0;j<lat.F.length;j+=3){const f=[lat.F[j],lat.F[j+1],lat.F[j+2]].filter(i=>dist[i]<=r);if(f.length>=2)for(let k=1;k<f.length;k++){const a=root(f[0]),b=root(f[k]);if(a!==b)parent[b]=a}}
 const map=new Map();for(let i=0;i<lat.V.length;i++)if(dist[i]<=r){const k=root(i);let a=map.get(k);if(!a)map.set(k,a=[]);a.push(i)}
 return [...map.values()].sort((a,b)=>b.length-a.length).map(ids=>{const b=bounds(ids.map(i=>lat.V[i]));return {vertices:ids.length,extentMm:b.map(([lo,hi])=>hi-lo),proximalDepthRangeMm:[bb[2][1]-b[2][1],bb[2][1]-b[2][0]],minimumDistanceMm:Math.min(...ids.map(i=>dist[i]))}})
}
const result={scope:"Actual immutable raw atlas surface distance and connected proximity region only; not signed depth or verified tendon footprint; no pin change.",latSHA:sha(latBuf),humerusSHA:sha(humBuf),latVertices:lat.V.length,humerusTriangles:bone.n,counts,proxy:{minRawLatDistanceMm:minProxy,rawVerticesWithin5Mm:near5,rawVerticesWithin8Mm:near8,endpointUnsignedHumerusDistancesMm:proxyToBone},componentsAt2Mm:components(2),componentsAt5Mm:components(5),releaseReady:false};
console.log("V077_LAT_SOURCE_PROXIMITY "+JSON.stringify(result));
