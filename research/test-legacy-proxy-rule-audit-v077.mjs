/** Research-only legacy proxy rule audit. Anatomical landmark distance
 * is not a source-vertex owner, tendon footprint, signed penetration, or
 * clinical validation. Do not modify any source, chart, or pin. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readPinnedSource as getLat} from "./read-pinned-lat-atlas-v077.mjs";
const sha=(b,kind="sha256")=>createHash(kind).update(b).digest("hex");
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

const commit="2c83c698788cff57f6317bddcf712e7acfbea7d8",repo="Kevin-Mattheus-Moerman/BodyParts3D",folder="assets/BodyParts3D_data/stl/";
// Source path and commit are the existing application registry. Verify the
// downloaded bytes against the immutable commit's Git blob identity, not a
// mutable filename or an assumed SHA. Fail closed on any mismatch or absence.
async function readPinned(name,expectedSize=null){
 const api="https://api.github.com/repos/"+repo+"/contents/"+folder+name+"?ref="+commit;
 const opts={headers:{"Accept":"application/vnd.github+json","User-Agent":"upper-limb-anatomy-lab-research"},signal:AbortSignal.timeout(45000)};
 let meta;for(let k=0;k<3;k++){try{const r=await fetch(api,opts);if(!r.ok)throw Error("metadata HTTP "+r.status+" "+name);meta=await r.json();break}catch(e){console.warn(String(e));if(k===2)throw e;await new Promise(r=>setTimeout(r,1000*(k+1)))}}
 assert.equal(meta.name,name);assert.equal(meta.path,folder+name);assert.equal(meta.type,"file");assert.match(meta.sha,/^[a-f0-9]{40}$/);assert(Number.isSafeInteger(meta.size)&&meta.size>=84);if(expectedSize!==null)assert.equal(meta.size,expectedSize);
 const roots=["https://raw.githubusercontent.com/"+repo+"/"+commit+"/"+folder,"https://cdn.jsdelivr.net/gh/"+repo+"@"+commit+"/"+folder];
 let error;
 for(let k=0;k<3;k++)for(const root of roots){try{
  const r=await fetch(root+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error("HTTP "+r.status+" "+name);
  const b=Buffer.from(await r.arrayBuffer());assert.equal(b.length,meta.size);
  const gitSha=sha(Buffer.concat([Buffer.from("blob "+b.length+"\0"),b]),"sha1");assert.equal(gitSha,meta.sha);
  return {b,identity:{file:name,gitBlobSHA:gitSha,sha256:sha(b),bytes:b.length,commit}};
 }catch(e){error=e;console.warn(String(e));await new Promise(r=>setTimeout(r,1000*(k+1)))}}
 throw error;
}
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
function summary(mesh,ids,landmark){
 const selected=new Set(ids),parent=Int32Array.from({length:mesh.V.length},(_,i)=>i),root=i=>{while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i]}return i};
 let incidentArea=0,allSelectedArea=0,totalArea=0;
 for(let j=0;j<mesh.F.length;j+=3){
  const f=[mesh.F[j],mesh.F[j+1],mesh.F[j+2]],pts=f.map(i=>mesh.V[i]),area=norm(cross(sub(pts[1],pts[0]),sub(pts[2],pts[0])))*.5,has=f.filter(i=>selected.has(i));totalArea+=area;
  if(has.length)incidentArea+=area;if(has.length===3)allSelectedArea+=area;
  for(let i=1;i<has.length;i++){const a=root(has[0]),b=root(has[i]);if(a!==b)parent[b]=a}
 }
 const components=new Map();for(const i of ids){const k=root(i);let row=components.get(k);if(!row)components.set(k,row=[]);row.push(i)}
 const ranges=ids=>{let min=Infinity,max=-Infinity;for(const i of ids){const d=norm(sub(mesh.V[i],landmark));min=Math.min(min,d);max=Math.max(max,d)}return ids.length?[min,max]:null}
 const rows=[...components.values()].sort((a,b)=>b.length-a.length).map(x=>({vertices:x.length,boundsMm:bound(x.map(i=>mesh.V[i])),landmarkDistanceMm:ranges(x)}));
 return {vertices:ids.length,incidentSourceAreaMm2:incidentArea,allSelectedSourceAreaMm2:allSelectedArea,totalSourceAreaMm2:totalArea,componentCount:rows.length,largestComponents:rows.slice(0,12),landmarkDistanceMm:ranges(ids)};
}
const simple={V:[[0,0,0],[1,0,0],[0,1,0]],F:Uint32Array.from([0,1,2]),n:1};
const target={V:[[.2,.2,1],[.2,.2,7],[2,0,0]],F:Uint32Array.from([0,1,2]),n:1};
const test=proximity(target,simple);
assert.equal(test[0],1);assert.equal(test[1],Infinity);assert.equal(test[2],1);
assert.equal(summary(simple,[0,1,2],[0,0,0]).allSelectedSourceAreaMm2,.5);
assert.equal(summary(simple,[0],[0,0,0]).allSelectedSourceAreaMm2,0);
assert.equal(summary(simple,[0,1],[0,0,0]).componentCount,1);

import {reproduceStockGrid} from "./exact-source-grid-ownership-v077.mjs";
const s=.00555,toWorld=([x,y,z])=>[-(x+14)*s,1.70+(z-1341)*s,(y+72)*s+.08];
const H=x=>sha(Buffer.from(x.buffer,x.byteOffset,x.byteLength));
function gridDoubles(mesh,gridMm){
 const g=mesh.F.length,world=new Float64Array(g*3),centers=[],counts=[],index=new Map(),rawMap=new Map();
 for(let i=0;i<g;i++){const p=toWorld(mesh.V[mesh.F[i]]);world.set(p,i*3);const k=p.map(x=>Math.round(x/(gridMm*s))).join(",");let j=index.get(k);if(j===undefined){j=centers.length;index.set(k,j);centers.push(p.slice());counts.push(1)}else{const c=++counts[j];for(let a=0;a<3;a++)centers[j][a]+=(p[a]-centers[j][a])/c}const old=rawMap.get(mesh.F[i]);assert(old===undefined||old===j);rawMap.set(mesh.F[i],j)}
 const source=reproduceStockGrid({rawWorldCorners:world,gridWorld:s*gridMm});
 assert.equal(H(Float32Array.from(centers.flat())),H(source.vertices));
 return {centers,rawMap,restSHA:H(source.vertices)};
}
const [latB,antB,scapB,clavB]=await Promise.all([getLat("FMA13358.stl"),readPinned("FMA34680.stl",1454184),readPinned("FMA13395.stl"),readPinned("FMA13322.stl")]);
const lat=read(latB),ant=read(antB.b),scap=read(scapB.b),clav=read(clavB.b),lg=gridDoubles(lat,1.5),ag=gridDoubles(ant,1);
assert.equal(lg.restSHA,"1000ac0f0144b5f3dae57fc3a27aa85087fc276cc254662c5e43255d9cf00de0");
assert.equal(ag.restSHA,"d8fd67a56884756d658f655f01cb059c5028919e6fd6f26abb5962c0c822dcf2");
const path=(p,pts)=>Math.sqrt(seg2(p,...pts))/s;
const latTarget=[[-174,-93,1300],[-185,-92,1280]].map(toWorld),antOrigin=[[-105,-85,1344],[-140,-90,1344]].map(toWorld),antTarget=[[-213,-84,1199],[-218,-84,1188]].map(toWorld);
const lc=lg.centers.map(p=>path(p,latTarget)),ac=ag.centers.map(p=>{const a=path(p,antOrigin),b=path(p,antTarget),directOrigin=a<8&&a<b*.7,directInsert=b<8&&b<a*.7,ratioOrigin=a/Math.max(a+b,1e-9)<=.10;return {a,b,directOrigin,directInsert,ratioOnly:!directOrigin&&!directInsert&&ratioOrigin,predictedOrigin:directOrigin||!directInsert&&ratioOrigin}});
const ldist=proximity(lat,scap),ad=proximity(ant,scap),cd=proximity(ant,clav);const rows=[];
for(const r of [.5,1,2,3,5]){
 const li=Array.from(ldist.keys()).filter(i=>ldist[i]<=r),ai=Array.from(ad.keys()).filter(i=>ad[i]<=r),only=ai.filter(i=>cd[i]>r);
 const lr=li.map(i=>lc[lg.rawMap.get(i)]),as=ai.map(i=>ac[ag.rawMap.get(i)]),ao=only.map(i=>ac[ag.rawMap.get(i)]);
 rows.push({radiusMm:r,latScapula:{vertices:li.length,farFromLegacyInsertion100mm:lr.filter(x=>x>=100).length,distanceToLegacyInsertionRangeMm:[Math.min(...lr),Math.max(...lr)]},
 anteriorScapula:{vertices:ai.length,predictedOrigin:as.filter(x=>x.predictedOrigin).length,directOrigin8mm:as.filter(x=>x.directOrigin).length,ratioOnly:as.filter(x=>x.ratioOnly).length},
 anteriorScapulaOnly:{vertices:only.length,predictedOrigin:ao.filter(x=>x.predictedOrigin).length,directOrigin8mm:ao.filter(x=>x.directOrigin).length,ratioOnly:ao.filter(x=>x.ratioOnly).length}});
}
const report={scope:"Exact original grid rest reconstruction and legacy proxy threshold screen. For lat di>=100mm forces exact-zero before smoothing irrespective of rib distance; ant heuristic uses direct distance or normalized-ratio zero. Not new anatomical ownership or clinical accuracy. Actual app independent owner-binding results referenced for aggregate comparison.",restSHA:{lat:lg.restSHA,anterior:ag.restSHA},latStockPredictedByReachCutoff:lc.filter(x=>x>=100).length,latRawPredictedByReachCutoff:Array.from(lg.rawMap.values()).filter(j=>lc[j]>=100).length,anteriorStockPredictedOrigin:ac.filter(x=>x.predictedOrigin).length,anteriorRawPredictedOrigin:Array.from(ag.rawMap.values()).filter(j=>ac[j].predictedOrigin).length,actualPriorStockOwnerCounts:{latOrigin:35642,anteriorOrigin:2508},actualPriorRawOwnerCounts:{latOrigin:93788,anteriorOrigin:4223},rows,releaseReady:false};
console.log("V077_LEGACY_PROXY_RULE_AUDIT "+JSON.stringify(report));
