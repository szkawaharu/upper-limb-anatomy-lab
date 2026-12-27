/**
 * Research-only derived material view of an already exact, oriented,
 * seam-split source. Removes no input data; returns a new face selection
 * only when an edge-isolated component is exactly a pair of opposite
 * coincident triangular faces. Distinct positive-volume components and
 * ambiguous duplicates remain untouched. No attachment assignment.
 */
import {auditSourceSeamCandidate} from "./source-seam-gate-v077.mjs";
function deriveMaterialFaceView({positions,faces,owners}){
 const base=auditSourceSeamCandidate({sourcePositions:positions,sourceFaces:faces,candidatePositions:positions,candidateFaces:faces,sourceOwner:owners,candidateOwner:owners});
 if(!base.topologyOK)return {ok:false,reason:"source topology is not independently closed",base};
 const n=faces.length/3,parent=Int32Array.from({length:n},(_,i)=>i),root=i=>{while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i]}return i};
 const edges=new Map();for(let i=0;i<n;i++)for(let k=0;k<3;k++){const a=faces[3*i+k],b=faces[3*i+(k+1)%3],key=a<b?a+":"+b:b+":"+a;const j=edges.get(key);if(j===undefined)edges.set(key,i);else{const u=root(i),v=root(j);if(u!==v)parent[v]=u}}
 const comp=new Map();for(let i=0;i<n;i++){const k=root(i);let row=comp.get(k);if(!row)comp.set(k,row=[]);row.push(i)}
 const remove=new Set(),omittedPairs=[];
 for(const row of comp.values())if(row.length===2){
  const [i,j]=row,a=Array.from(faces.slice(3*i,3*i+3)),b=Array.from(faces.slice(3*j,3*j+3));
  const reverse=[a[0],a[2],a[1]];let opposite=false;for(let r=0;r<3;r++){if(b.every((v,k)=>v===reverse[(k+r)%3]))opposite=true}
  if(!opposite)return {ok:false,reason:"ambiguous two-face component",base};
  remove.add(i);remove.add(j);omittedPairs.push({faceIds:[i,j],sourceVertexIds:a});
 }
 const faceIds=[],vertexIds=[],p=[],f=[],o=[],remap=new Map();
 for(let i=0;i<n;i++)if(!remove.has(i)){faceIds.push(i);for(let k=0;k<3;k++){const u=faces[3*i+k];let v=remap.get(u);if(v===undefined){v=p.length/3;remap.set(u,v);vertexIds.push(u);p.push(positions[3*u],positions[3*u+1],positions[3*u+2]);o.push(owners[u])}f.push(v)}}
 if(!f.length)return {ok:false,reason:"no material face remains",base,omittedPairs};
 const material=auditSourceSeamCandidate({sourcePositions:p,sourceFaces:f,candidatePositions:p,candidateFaces:f,sourceOwner:o,candidateOwner:o});
 if(!material.topologyOK)return {ok:false,reason:"material view topology rejected",base,material,omittedPairs};
 // Independent corner-by-corner provenance: source face index and exact
 // original vertex index retained, including original fixed ownership.
 for(let i=0;i<faceIds.length;i++)for(let k=0;k<3;k++){
  const u=faces[3*faceIds[i]+k],v=f[3*i+k];
  if(vertexIds[v]!==u||owners[u]!==o[v]||[0,1,2].some(j=>positions[3*u+j]!==p[3*v+j]))return {ok:false,reason:"derived view moved or remapped a source corner"};
 }
 return {ok:true,sourceRetained:true,sourceFaceCount:n,derivedFaceCount:f.length/3,faces:f,positions:p,owners:o,sourceFaceIds:faceIds,sourceVertexIds:vertexIds,omittedPairs,base,material,releaseReady:false};
}
export {deriveMaterialFaceView};
