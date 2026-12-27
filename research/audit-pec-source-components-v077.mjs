/** Research-only original pectoral material component audit. No face
 * orientation or coordinate is altered. Separate shell winding from
 * material eligibility; nested/overlapping shells remain unresolved. */
import {readFileSync} from "node:fs";
import {join} from "node:path";
import {createHash} from "node:crypto";
import assert from "node:assert/strict";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
const cache=process.env.ATLAS_CACHE||"/tmp/upper-limb-atlas",H=b=>createHash("sha256").update(b).digest("hex"),at=(P,i)=>[P[3*i],P[3*i+1],P[3*i+2]],sub=(a,b)=>a.map((x,i)=>x-b[i]),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dot=(a,b)=>a.reduce((n,x,i)=>n+x*b[i],0);
function audit(name,file){
 const buf=readFileSync(join(cache,file)),z=exactRawMaterialSource(buf),P=z.positions,F=z.faces,n=F.length/3;assert(z.gate.sourceExact&&z.materialGate.topologyOK);
 const parent=Int32Array.from({length:n},(_,i)=>i),root=i=>{while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i]}return i},join0=(a,b)=>{a=root(a);b=root(b);if(a!==b)parent[b]=a},edges=new Map();
 for(let i=0;i<n;i++)for(let k=0;k<3;k++){const a=F[3*i+k],b=F[3*i+(k+1)%3],key=Math.min(a,b)+":"+Math.max(a,b),j=edges.get(key);if(j===undefined)edges.set(key,i);else join0(i,j)}
 const groups=new Map();for(let i=0;i<n;i++){const k=root(i);if(!groups.has(k))groups.set(k,[]);groups.get(k).push(i)}
 const material=[];
 for(const ids of groups.values()){
  const verts=[...new Set(ids.flatMap(i=>[F[3*i],F[3*i+1],F[3*i+2]]))],center=at(P,verts[0]),bounds=[0,1,2].map(k=>{let lo=Infinity,hi=-Infinity;for(const i of verts){const x=P[3*i+k];lo=Math.min(lo,x);hi=Math.max(hi,x)}return[lo,hi]});
  let signedVolume=0,area=0;const tris=[];
  for(const i of ids){const t=[0,1,2].map(k=>at(P,F[3*i+k])),[a,b,c]=t.map(x=>sub(x,center));signedVolume+=dot(a,cross(b,c))/6;area+=Math.hypot(...cross(sub(b,a),sub(c,a)))/2;tris.push(t)}
  material.push({id:material.length,ids,verts,tris,bounds,signedVolume,area,faces:ids.length,vertices:verts.length,sourceFaceFirst:z.sourceFaceIds[ids[0]]});
 }
 assert.equal(material.length,z.materialGate.components.length);
 const v0=material.map(c=>c.signedVolume).sort((a,b)=>a-b),v1=z.materialGate.components.map(c=>c.signedVolume).sort((a,b)=>a-b);assert(v0.every((v,i)=>Math.abs(v-v1[i])<1e-6));
 const pairRows=[];for(let i=0;i<material.length;i++)for(let j=i+1;j<material.length;j++){
  const a=material[i],b=material[j],overlap=a.bounds.every(([lo,hi],k)=>hi>=b.bounds[k][0]&&lo<=b.bounds[k][1]);
  if(!overlap){pairRows.push({a:i,b:j,bboxOverlap:false});continue}
  function sample(A,B){const S=makeDepthSampler(B.tris),N=Math.min(64,A.verts.length),ids=Array.from({length:N},(_,k)=>A.verts[Math.floor((k+.5)*A.verts.length/N)]);let inside=0,unresolved=0;for(const k of ids){const d=S.depth(at(P,k));if(!d.resolved)unresolved++;else inside+=Number(d.inside)}return{sampled:N,inside,unresolved}}
  pairRows.push({a:i,b:j,bboxOverlap:true,aInB:sample(a,b),bInA:sample(b,a)});
 }
 const negative=material.filter(c=>c.signedVolume< -1e-8).length,tiny=material.filter(c=>Math.abs(c.signedVolume)<=1e-8).length,disjoint=pairRows.every(x=>!x.bboxOverlap);
 const signNormalizationCandidate=negative>0&&tiny===0&&disjoint;
 return {name,file,sourceSHA:H(buf),sourceExact:z.gate.sourceExact,topologyClosed:z.materialGate.topologyOK,originalMaterialReady:z.materialGate.materialReady,sourceVertices:z.sourcePositions.length/3,sourceFaces:z.sourceFaces.length/3,materialFaces:n,sourceEdgeFour:z.sourceEdgeFour,omittedPairs:z.omittedPairs.length,components:material.map(({ids,verts,tris,...x})=>x),pairRows,negative,tiny,signNormalizationCandidate,unsignedVolumeMm3:signNormalizationCandidate||z.materialGate.materialReady?material.reduce((v,c)=>v+Math.abs(c.signedVolume),0):null,sourceModified:false,selfVerified:false,releaseReady:false};
}
const rows=[["abdominal","FMA45874.stl"],["sternocostal","FMA79979.stl"],["clavicular","FMA34690.stl"]].map(([name,file])=>{try{return audit(name,file)}catch(e){return{name,file,error:String(e),releaseReady:false}}});
console.log("V077_PEC_COMPONENTS "+JSON.stringify({scope:"Pinned exact original pectoral STL material components and signed volumes. Disjoint bbox is a sufficient no-nesting screen for separate shells, not self or internal material evidence. No normals/faces/coordinates edited.",rows,releaseReady:false}));
