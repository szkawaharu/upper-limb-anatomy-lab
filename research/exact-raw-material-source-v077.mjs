/** Exact source triangle seam split, research-only. Source triangles are
 * retained verbatim, no welding of nearby coordinates and no inferred
 * anatomical ownership. Pair original 4-incidence edges by existing
 * 2-incidence connected component, then normal agreement. The resulting
 * topology is independently audited; this hypothesis is not anatomy. */
import {auditSourceSeamCandidate} from "./source-seam-gate-v077.mjs";
import {deriveMaterialFaceView} from "./derive-material-face-view-v077.mjs";
const check=(v,m)=>{if(!v)throw Error(m)};
function exactRawMaterialSource(arrayBuffer){
 const d=ArrayBuffer.isView(arrayBuffer)?new DataView(arrayBuffer.buffer,arrayBuffer.byteOffset,arrayBuffer.byteLength):new DataView(arrayBuffer);
 check(d.byteLength>=84,"invalid STL");const n=d.getUint32(80,true);check(n>0&&84+50*n===d.byteLength,"STL count mismatch");
 const V=[],F=new Uint32Array(3*n),map=new Map(),edges=new Map(),normals=new Float64Array(3*n),rawCorners=new Float64Array(9*n);
 const edgeKey=(a,b)=>a<b?a+":"+b:b+":"+a,cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 for(let i=0;i<n;i++){
  for(let j=0;j<3;j++){const off=96+i*50+j*12,p=[d.getFloat32(off,true),d.getFloat32(off+4,true),d.getFloat32(off+8,true)];check(p.every(Number.isFinite),"nonfinite");rawCorners.set(p,(i*3+j)*3);let k=map.get(p.join(","));if(k===undefined){k=V.length/3;map.set(p.join(","),k);V.push(...p)}F[3*i+j]=k}
  const a=F[3*i],b=F[3*i+1],c=F[3*i+2];check(new Set([a,b,c]).size===3,"degenerate face");
  const x=[0,1,2].map(k=>V[3*b+k]-V[3*a+k]),y=[0,1,2].map(k=>V[3*c+k]-V[3*a+k]),cr=cross(x,y),mag=Math.hypot(...cr);check(mag>0,"zero face area");normals.set(cr.map(v=>v/mag),3*i);
  for(let j=0;j<3;j++){const k=3*i+j,u=F[k],v=F[3*i+(j+1)%3],key=edgeKey(u,v);let r=edges.get(key);if(!r)edges.set(key,r=[]);r.push(k)}
 }
 function dsu(n){const p=Int32Array.from({length:n},(_,i)=>i),rank=new Uint8Array(n);const root=i=>{while(p[i]!==i){p[i]=p[p[i]];i=p[i]}return i};return {root,join(a,b){a=root(a);b=root(b);if(a===b)return;if(rank[a]<rank[b])p[a]=b;else{p[b]=a;if(rank[a]===rank[b])rank[a]++}}}}
 const face=dsu(n),corner=dsu(3*n),end=k=>Math.floor(k/3)*3+(k%3+1)%3;
 function glue(a,b){check(F[a]===F[end(b)]&&F[end(a)]===F[b],"source orientation mismatch");corner.join(a,end(b));corner.join(end(a),b)}
 let two=0,four=0;for(const r of edges.values()){if(r.length===2){two++;glue(r[0],r[1]);face.join(Math.floor(r[0]/3),Math.floor(r[1]/3))}else if(r.length===4)four++;else throw Error("unsupported source edge degree "+r.length)}
 const same=(a,b)=>face.root(Math.floor(a/3))===face.root(Math.floor(b/3)),normalDot=(a,b)=>{a=Math.floor(a/3)*3;b=Math.floor(b/3)*3;return normals[a]*normals[b]+normals[a+1]*normals[b+1]+normals[a+2]*normals[b+2]};
 function score(a,b){return [Number(same(a[0],b[0]))+Number(same(a[1],b[1])),normalDot(a[0],b[0])+normalDot(a[1],b[1])]}
 for(const r of edges.values())if(r.length===4){const a=r.filter(k=>F[k]<F[end(k)]),b=r.filter(k=>F[k]>F[end(k)]);check(a.length===2&&b.length===2,"seam orientation");const x=score(a,b),y=score(a,[b[1],b[0]]);if(y[0]>x[0]||y[0]===x[0]&&y[1]>x[1])b.reverse();glue(a[0],b[0]);glue(a[1],b[1])}
 const C=[],CF=new Uint32Array(F.length),sourceOwnerVertex=[],remap=new Map();
 for(let k=0;k<F.length;k++){const root=corner.root(k);let i=remap.get(root);if(i===undefined){i=C.length/3;remap.set(root,i);const v=F[k]*3;C.push(V[v],V[v+1],V[v+2]);sourceOwnerVertex.push(F[k])}else check(sourceOwnerVertex[i]===F[k],"corner source ownership changed");CF[k]=i}
 // Zero owners here is strictly unassigned sentinel; source ownership for
 // deformation is inherited/mapped separately and is not an anatomical claim.
 const owners=new Uint8Array(C.length/3),gate=auditSourceSeamCandidate({sourcePositions:V,sourceFaces:F,candidatePositions:C,candidateFaces:CF,sourceOwner:new Uint8Array(V.length/3),candidateOwner:owners});check(gate.topologyOK&&gate.sourceExact,"exact source seam gate rejected");
 const material=deriveMaterialFaceView({positions:C,faces:CF,owners});check(material.ok&&material.sourceRetained&&material.material.topologyOK,"derived material gate rejected");
 const vertexSourceIds=Uint32Array.from(material.sourceVertexIds.map(i=>sourceOwnerVertex[i]));
 return {rawCorners,sourcePositions:Float64Array.from(V),sourceFaces:F,splitPositions:Float64Array.from(C),splitFaces:CF,splitSourceVertexIds:Uint32Array.from(sourceOwnerVertex),positions:Float64Array.from(material.positions),faces:Uint32Array.from(material.faces),sourceFaceIds:Uint32Array.from(material.sourceFaceIds),sourceVertexIds:vertexSourceIds,gate,materialGate:material.material,omittedPairs:material.omittedPairs.map(x=>({faceIds:x.faceIds,sourceVertexIds:x.sourceVertexIds.map(i=>sourceOwnerVertex[i])})),sourceEdgeTwo:two,sourceEdgeFour:four,releaseReady:false};
}
export {exactRawMaterialSource};
