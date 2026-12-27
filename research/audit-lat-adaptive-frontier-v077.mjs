/** Research-only rigid source owner contact audit using normal app pose snapshots
 * onto exact raw atlas points. Existing ownership only, never infer new pins.
 * Report source-space proximity, not signed depth or clinical attachment. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {reproduceStockGrid,transferExactGridWeights} from "./exact-source-grid-ownership-v077.mjs";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
import {readFileSync} from "node:fs";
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


/** Counterfactual only: evaluate whether a bounded unsupported-legacy
 * origin patch could slide. Original source, normal rig, exact weights and
 * precise accepted charts remain intact; working positions are a separate
 * diagnostic array. Proximity cannot exclude fascia attachment. */
const add3=(a,b)=>a.map((x,i)=>x+b[i]),mul3=(a,t)=>a.map(x=>x*t),len=a=>Math.hypot(...a);
function rotate(q,v){const u=q.slice(0,3),c=cross(u,v);return add3(v,add3(mul3(c,2*q[3]),mul3(cross(u,c),2)))}
function pose(t,v){return add3(rotate(t.q,sub(v,t.rest)),t.p)}
function unpose(t,v){return add3(rotate([-t.q[0],-t.q[1],-t.q[2],t.q[3]],sub(v,t.p)),t.rest)}
function materialMesh(buf,raw){
 const z=exactRawMaterialSource(buf),V=Array.from({length:z.positions.length/3},(_,i)=>Array.from(z.positions.subarray(i*3,i*3+3))),F=z.faces;
 const W=Float32Array.from(z.sourceVertexIds,(j,i)=>{assert.deepEqual(V[i],raw.mesh.V[j]);return raw.weights[j]});
 assert.equal(V.length,113996);assert.equal(W.filter(x=>x===0).length,93849);assert(z.materialGate.topologyOK&&z.materialGate.materialReady);
 return {V,F,W,sourceIds:z.sourceVertexIds,sourceFaceIds:z.sourceFaceIds,volume:z.materialGate.components.reduce((s,x)=>s+x.signedVolume,0)};
}
function adjacency(V,F,W){
 const nei=Array.from({length:V.length},()=>new Map()),eligible=Uint8Array.from(W,x=>x!==1?1:0);
 for(let f=0;f<F.length;f+=3){
  const ids=[F[f],F[f+1],F[f+2]];
  // Non-origin neighbors are allowed only because this mixed pilot uses actual inherited normal field positions and never changes their positions.
  for(let j=0;j<3;j++){const a=ids[j],b=ids[(j+1)%3],d=len(sub(V[a],V[b]));if(d<=0)throw Error("degenerate graph edge");nei[a].set(b,d);nei[b].set(a,d)}
 }
 return {nei,eligible};
}
function distances(seeds,nei,eligible,radius){
 const d=new Map(),queue=[];for(const i of seeds){assert(eligible[i],"seed must not be fixed insertion");d.set(i,0);queue.push([i,0])}
 while(queue.length){queue.sort((a,b)=>b[1]-a[1]);const [i,di]=queue.pop();if(di!==d.get(i)||di>=radius)continue;
  for(const [j,L] of nei[i])if(eligible[j]){const t=di+L;if(t<radius&&t<(d.get(j)??Infinity)){d.set(j,t);queue.push([j,t])}}
 }
 return d;
}
function difference(sampler,rest,position){const a=sampler.depth(rest),b=sampler.depth(position);return a.resolved&&b.resolved?b.depth-a.depth:null}
function correction(sampler,rest,base){
 let q=base.slice(),steps=[];
 for(let it=0;it<35;it++){
  const z=difference(sampler,rest,q);if(z===null)return{resolved:false,reason:"ambiguous seed"};
  if(z<=.04)return{resolved:true,offset:sub(q,base),steps,final:z};
  const grad=[0,1,2].map(k=>{let a=q.slice(),b=q.slice();a[k]+=.02;b[k]-=.02;const p=sampler.depth(a),r=sampler.depth(b);return p.resolved&&r.resolved?(p.depth-r.depth)/.04:NaN});
  if(grad.some(x=>!Number.isFinite(x))||len(grad)<.05)return{resolved:false,reason:"ambiguous seed gradient"};
  const u=mul3(grad,-1/len(grad));let chosen=null;
  for(const factor of [1,.5,.25]){const candidate=add3(q,mul3(u,Math.min(.4,z-.03)*factor)),v=difference(sampler,rest,candidate);if(v!==null&&v<z-1e-6){chosen={candidate,v};break}}
  if(!chosen)return{resolved:false,reason:"seed projection did not reduce sampled depth"};q=chosen.candidate;steps.push(chosen.v);
 }
 return{resolved:false,reason:"seed projection iteration cap"};
}
function bary(a,b,c,u,v){return a.map((x,i)=>x*(1-u-v)+b[i]*u+c[i]*v)}
function evalPatch({M,source,base,field,region,sampler,seedSet,vertexBaseline}){
 const displaced=new Map(),at=i=>displaced.get(i)||base[i];let maxMove=0;
 for(const [i,offset] of field){const q=add3(base[i],offset);displaced.set(i,q);maxMove=Math.max(maxMove,len(offset))}
 const faces=[],edgeSet=new Set();let areaMin=Infinity,areaMax=0,edgeMin=Infinity,edgeMax=0,areaViolations=0,edgeViolations=0,baselineAreaViolations=0,baselineEdgeViolations=0,newAreaViolations=0,newEdgeViolations=0,volDelta=0;
 const volume=t=>dot(t[0],cross(t[1],t[2]))/6;
 const vertices=new Set(region.keys());
 for(let f=0;f<M.F.length;f+=3){
  const ids=[M.F[f],M.F[f+1],M.F[f+2]];if(!ids.some(i=>region.has(i)))continue;
  assert(ids.every(i=>!region.has(i)||M.W[i]!==1),"candidate must not displace insertion vertices");faces.push(f/3);for(const i of ids)vertices.add(i);
  const rest=ids.map(i=>source[i]),b=ids.map(i=>base[i]),q=ids.map(at);
  const ar=t=>len(cross(sub(t[1],t[0]),sub(t[2],t[0]))),r=ar(q)/ar(rest);areaMin=Math.min(areaMin,r);areaMax=Math.max(areaMax,r);const br=ar(b)/ar(rest),bad=r<.5||r>2,baseBad=br<.5||br>2;if(bad)areaViolations++;if(baseBad)baselineAreaViolations++;if(bad&&!baseBad)newAreaViolations++;
  volDelta+=volume(q)-volume(b);
  for(let k=0;k<3;k++){const a=ids[k],j=ids[(k+1)%3],key=a<j?a+":"+j:j+":"+a;if(edgeSet.has(key))continue;edgeSet.add(key);const L=len(sub(source[a],source[j]));if(L<.5)continue;const r=len(sub(at(a),at(j)))/L;edgeMin=Math.min(edgeMin,r);edgeMax=Math.max(edgeMax,r);const br=len(sub(base[a],base[j]))/L,bad=r<.5||r>2,baseBad=br<.5||br>2;if(bad)edgeViolations++;if(baseBad)baselineEdgeViolations++;if(bad&&!baseBad)newEdgeViolations++}
 }
 let vertexBad=0,vertexUnresolved=0,newVertexBad=0,maxVertex=-Infinity,seedBad=0;
 for(const i of vertices){const before=vertexBaseline.get(i)??difference(sampler,source[i],base[i]),after=difference(sampler,source[i],at(i));if(before===null||after===null){vertexUnresolved++;continue}maxVertex=Math.max(maxVertex,after);if(after>.1){vertexBad++;if(before<=.1)newVertexBad++;if(seedSet.has(i))seedBad++}}
 let sampled=0,badBefore=0,badAfter=0,newBad=0,ambiguous=0,worstBefore=-Infinity,worstAfter=-Infinity;
 // Affected triangles, including boundary and interior samples. Displacement
 // feasibility is intentionally a sample test, never a continuous proof.
 for(const f of faces){const ids=[M.F[3*f],M.F[3*f+1],M.F[3*f+2]];for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++){
   const src=bary(source[ids[0]],source[ids[1]],source[ids[2]],a/6,b/6),p0=bary(base[ids[0]],base[ids[1]],base[ids[2]],a/6,b/6),p1=bary(at(ids[0]),at(ids[1]),at(ids[2]),a/6,b/6);
   const q0=difference(sampler,src,p0),q1=difference(sampler,src,p1);sampled++;
   if(q0===null||q1===null){ambiguous++;continue}worstBefore=Math.max(worstBefore,q0);worstAfter=Math.max(worstAfter,q1);if(q0>.1)badBefore++;if(q1>.1)badAfter++;if(q0<=.1&&q1>.1)newBad++;
 }}
 return {affectedFaces:faces.length,affectedVertices:region.size,sourceBoundaryVertices:vertices.size-region.size,maxDisplacementMm:maxMove,areaRatio:[areaMin,areaMax],edgeRatio:[edgeMin,edgeMax],areaViolations,edgeViolations,baselineAreaViolations,baselineEdgeViolations,newAreaViolations,newEdgeViolations,incrementalVolumeMm3:volDelta,sourceVolumeFractionDelta:volDelta/M.volume,vertex:{bad:vertexBad,newBad:newVertexBad,seedBad,unresolved:vertexUnresolved,maxAdditionalDepthMm:maxVertex},faceSample:{samples:sampled,baselineBad:badBefore,candidateBad:badAfter,newBad,unresolved:ambiguous,worstBefore,worstAfter},localSampleGate:!areaViolations&&!edgeViolations&&!vertexBad&&!vertexUnresolved&&!badAfter&&!ambiguous,releaseReady:false};
}

// Necessary feasibility conditions for a bounded patch: any immutable
// edge outside the strict source ratio makes this region impossible to
// fully certify, regardless of how its movable vertices are optimized.
// A passing lower bound is not a sufficient certificate.
function fixedBoundaryLowerBound({M,source,base,field,region,seedSet}){
 const q=i=>field.has(i)?add3(base[i],field.get(i)):base[i],immutable=i=>!region.has(i)||seedSet.has(i)||M.W[i]===1;
 let affectedFaces=0,edges=0,immutableEdges=0,immutableFaces=0;const edgeBad=[],faceBad=[],seen=new Set();
 for(let f=0;f<M.F.length;f+=3){
  const ids=Array.from(M.F.subarray(f,f+3));if(!ids.some(i=>region.has(i)))continue;affectedFaces++;
  if(ids.every(immutable)){
   immutableFaces++;const A=t=>len(cross(sub(t[1],t[0]),sub(t[2],t[0]))),baseRatio=A(ids.map(i=>source[i])),ratio=A(ids.map(q))/baseRatio;
   if(ratio<.5||ratio>2)faceBad.push({face:f/3,ids,ratio,seedCount:ids.filter(i=>seedSet.has(i)).length});
  }
  for(let k=0;k<3;k++){
   const i=ids[k],j=ids[(k+1)%3],key=i<j?i+":"+j:j+":"+i;
   if(seen.has(key))continue;seen.add(key);const L=len(sub(source[i],source[j]));if(L<.5)continue;edges++;
   if(!immutable(i)||!immutable(j))continue;immutableEdges++;
   const ratio=len(sub(q(i),q(j)))/L;
   if(ratio<.5||ratio>2)edgeBad.push({ids:[i,j],ratio,sourceLengthMm:L,seedCount:Number(seedSet.has(i))+Number(seedSet.has(j)),insertionCount:Number(M.W[i]===1)+Number(M.W[j]===1)});
  }
 }
 return {affectedFaces,edges,immutableEdges,immutableFaces,immutableEdgeViolations:edgeBad.length,immutableFaceViolations:faceBad.length,immutableEdgeExamples:edgeBad.sort((a,b)=>Math.max(.5-a.ratio,a.ratio-2)-Math.max(.5-b.ratio,b.ratio-2)).slice(-12),immutableFaceExamples:faceBad.slice(0,12),impossibleUnderFixedBoundary:edgeBad.length>0||faceBad.length>0,releaseReady:false};
}


const sourceBoneFiles={"T7":{"file":"FMA9968.stl","sha256":"e1ee58047e8e28646aeb1d94a4afa20395aed9573509de6a659db31ddfa8b8fd"},"T8":{"file":"FMA9991.stl","sha256":"80b1dc4d2ef0c3e2828d9fb56c4f079d3b8007531c0ac21069f9e47bc784bb0f"},"T9":{"file":"FMA10014.stl","sha256":"9b44be02a7fc5a136a79d77bbbaa8d7c1642df160b281a8a7220f338db954d2f"},"T10":{"file":"FMA10037.stl","sha256":"a7453a5baca48e378e8bdbdfd1cf3733e9a84445f7139e43605b5997f29c7083"},"T11":{"file":"FMA10059.stl","sha256":"fbdbd603ced5d3e0cb29597deb56bd2e84788228d1cb2c8b056f9709b23759cd"},"T12":{"file":"FMA10081.stl","sha256":"a5c83982e93be05165e2aa51eb2ae9abcd92b6bfbb9abb076bca29aa17ecad74"},"R1":{"file":"FMA7857.stl","sha256":"60aaf884bbba890b825cc96036ab3af04ab8ba9a8d283752ba5c86105927b265"},"R2":{"file":"FMA7882.stl","sha256":"be841be06ebe7f2554655e222a5c5237a40103335816eb6c2d51dae28bb9a7b0"},"R3":{"file":"FMA7909.stl","sha256":"942b53665d37f1541b49772e092d557ffee0407fa917205eb204c612c707710a"},"R4":{"file":"FMA7957.stl","sha256":"f09aed293efeaca491348e4b0d68aba243ad69b12da16c99ca0af8dfdbbe1537"},"R5":{"file":"FMA8066.stl","sha256":"692ce079c288c646d05f30bd656554c2ea5efb382390a2cfa5f1f3215a57fb4c"},"R6":{"file":"FMA8175.stl","sha256":"c7ceddf05e6f5b31a51f5cd5017659f10496fc004007052c45c0fddce2cbcf90"},"R7":{"file":"FMA8229.stl","sha256":"035891a2b0a602bc07206e6a560c43ace3270f9111fda00d3407a95991a69e3f"},"R8":{"file":"FMA8283.stl","sha256":"bb77ea1b25858457b67e2be43a09077a2de0e2a3c662c3bc2b1528f28b458b84"},"R9":{"file":"FMA8364.stl","sha256":"22f08d07eb9edcd51a3de7d3bb59df3cf848cc091808ec9e7080a937620a06fe"},"R10":{"file":"FMA8445.stl","sha256":"74b03c2cd1d227d262d848aa0564b2022f1944bcaf6d3b469cceb5310da07c70"},"R11":{"file":"FMA8531.stl","sha256":"e2bc61ccb59923b00048f093cb5d105c5a4a03f5d4cabce2be147df0192af269"},"R12":{"file":"FMA8533.stl","sha256":"eb47b3d7b6b8440a90fe27f333c8f30f72c6ae82694f4d0737ca6279b04e0b74"}};
function dijkstraBounded(seeds,graph,cap){
 const d=new Map(),heap=[];
 const push=(i,x)=>{let j=heap.length;heap.push([i,x]);while(j){const p=(j-1)>>1;if(heap[p][1]<=x)break;heap[j]=heap[p];j=p;heap[j]=[i,x]}};
 const pop=()=>{const a=heap[0],z=heap.pop();if(heap.length){heap[0]=z;let i=0;for(;;){let l=i*2+1,r=l+1;if(l>=heap.length)break;let k=r<heap.length&&heap[r][1]<heap[l][1]?r:l;if(heap[i][1]<=heap[k][1])break;[heap[i],heap[k]]=[heap[k],heap[i]];i=k}}return a};
 for(const i of seeds){d.set(i,0);push(i,0)}
 while(heap.length){const [i,x]=pop();if(d.get(i)!==x)continue;
  for(const [j,L]of graph.nei[i])if(graph.eligible[j]){const y=x+L;if(y<=cap&&y<(d.get(j)??Infinity)){d.set(j,y);push(j,y)}}
 }
 return d;
}
const area3=t=>len(cross(sub(t[1],t[0]),sub(t[2],t[0])));
function classifyStock(M,source,base){
 const owners=i=>owner(M.W[i]),faceGroups={},edgeGroups={},seen=new Set(),n=M.V.length;
 const group=(m,k,r)=>{const x=m[k]??={count:0,violating:0,minimum:Infinity,maximum:0};x.count++;x.violating+=Number(r<.5||r>2);x.minimum=Math.min(x.minimum,r);x.maximum=Math.max(x.maximum,r)};
 for(let f=0;f<M.F.length;f+=3){
  const ids=Array.from(M.F.subarray(f,f+3)),a=area3(ids.map(i=>source[i]));assert(a>0);
  group(faceGroups,ids.map(owners).sort().join("+"),area3(ids.map(i=>base[i]))/a);
  for(let k=0;k<3;k++){const i=ids[k],j=ids[(k+1)%3],key=Math.min(i,j)*n+Math.max(i,j);if(seen.has(key))continue;seen.add(key);const L=len(sub(source[i],source[j]));if(L<.5)continue;group(edgeGroups,[owners(i),owners(j)].sort().join("+"),len(sub(base[i],base[j]))/L)}
 }
 return{faceGroups,edgeGroups};
}
function adaptiveFrontier({M,source,base,graph,seedSet,rigid,translation,sourceSupport}){
 const n=M.V.length,capMax=50,d=dijkstraBounded([...seedSet],graph,capMax),incident=Array.from({length:n},()=>[]);
 for(let f=0;f<M.F.length;f+=3)for(let k=0;k<3;k++)incident[M.F[f+k]].push(f);
 const q=i=>seedSet.has(i)?add3(rigid[i],translation):base[i];
 function boundary(region,cap){
  const affected=new Set();for(const i of region)for(const f of incident[i])affected.add(f);
  const immutable=i=>!region.has(i)||seedSet.has(i)||M.W[i]===1,seen=new Set(),add=new Set(),badEdges=[],badFaces=[];
  const expand=i=>{if(!region.has(i)&&!seedSet.has(i)&&M.W[i]!==1&&(d.get(i)??Infinity)<=cap)add.add(i)};
  for(const f of affected){
   const ids=Array.from(M.F.subarray(f,f+3));
   if(ids.every(immutable)){
    const r=area3(ids.map(q))/area3(ids.map(i=>source[i]));if(r<.5||r>2){badFaces.push({face:f/3,ids,ratio:r});ids.forEach(expand)}
   }
   for(let k=0;k<3;k++){const i=ids[k],j=ids[(k+1)%3],key=Math.min(i,j)*n+Math.max(i,j);if(seen.has(key))continue;seen.add(key);
    if(!immutable(i)||!immutable(j))continue;
    const L=len(sub(source[i],source[j]));if(L<.5)continue;const ratio=len(sub(q(i),q(j)))/L;
    if(ratio<.5||ratio>2){badEdges.push({ids:[i,j],ratio,distances:[d.get(i)??null,d.get(j)??null],seedCount:Number(seedSet.has(i))+Number(seedSet.has(j)),insertionCount:Number(M.W[i]===1)+Number(M.W[j]===1)});expand(i);expand(j)}
   }
  }
  return{affectedFaces:affected.size,badEdges,badFaces,add};
 }
 const trials=[],regions=[];
 for(const cap of [12,20,35,50]){
  const region=new Set([...d].filter(([,x])=>x<6).map(([i])=>i)),history=[];let r,stop="iteration-limit";
  for(let it=0;it<64;it++){
   r=boundary(region,cap);history.push({round:it,vertices:region.size,badEdges:r.badEdges.length,badFaces:r.badFaces.length,eligibleAdd:r.add.size});
   if(!r.badEdges.length&&!r.badFaces.length){stop="necessary-boundary-condition-clear";break}
   if(!r.add.size){stop="source-distance-cap-or-immutable-seed/insertion";break}
   if(region.size+r.add.size>15000){stop="research-size-cap";break}
   for(const i of r.add)region.add(i);
  }
  r=boundary(region,cap);const ids=[...region],classes=count(M.W,ids);
  const dup=new Map();for(const i of ids){const k=M.V[i].join(",");dup.set(k,(dup.get(k)||0)+1)}
  const result={capMm:cap,vertexCount:ids.length,affectedFaces:r.affectedFaces,classes,maxSourceGeodesicMm:Math.max(...ids.map(i=>d.get(i))),history,stop,immutableEdgeViolations:r.badEdges.length,immutableFaceViolations:r.badFaces.length,eligibleAddRemaining:r.add.size,edgeExamples:r.badEdges.slice(0,20),faceExamples:r.badFaces.slice(0,10),duplicateCoordinateGroups:[...dup.values()].filter(x=>x>1).length,necessaryBoundaryConditionClear:r.badEdges.length===0&&r.badFaces.length===0,releaseReady:false};
  trials.push(result);regions.push(ids);
 }
 // Direct source bone distances of the expanded review vertices, not the
 // old seed-distance minus radius extrapolation. This does not assign pins.
 const union=[...new Set(regions.flat())],index=new Map(union.map((i,k)=>[i,k])),rawTarget={V:union.map(i=>M.V[i])};
 const rib=new Float64Array(union.length).fill(Infinity),thoracic=new Float64Array(union.length).fill(Infinity),all=new Float64Array(union.length).fill(Infinity);
 const perBone=[];
 for(const [id,meta]of Object.entries(sourceBoneFiles)){
  const b=sourceSupport[id];assert.equal(sha(b),meta.sha256,"support source bone identity "+id);
  const dist=proximity(rawTarget,read(b),10);
  const group=id.startsWith("R")?rib:thoracic;
  let near=0;
  for(let i=0;i<union.length;i++){group[i]=Math.min(group[i],dist[i]);all[i]=Math.min(all[i],dist[i]);near+=Number(dist[i]<=10)}
  perBone.push({id,within10mm:near,sha256:meta.sha256});
 }
 const bins=(ids,dist)=>({within2mm:ids.filter(i=>dist[index.get(i)]<=2).length,within5mm:ids.filter(i=>dist[index.get(i)]<=5).length,within10mm:ids.filter(i=>dist[index.get(i)]<=10).length,originWithin2mm:ids.filter(i=>M.W[i]===0&&dist[index.get(i)]<=2).length});
 for(let k=0;k<trials.length;k++){trials[k].sourceBoneSurfaceProximity={ribs:bins(regions[k],rib),thoracic:bins(regions[k],thoracic),combined:bins(regions[k],all)}}
 return {trials,perBone,unionVertices:union.length,capMax,allNoAnatomicalAssignment:true};
}

function prepareLatRawField(records,buffers){
 for(const [k,v] of Object.entries(identities))assert.equal(sha(buffers[k]),v);
 const record=records.find(x=>x.spec.id==='v59Lat'),lat=mapOwners(record,buffers.lat,1.5,true),material=materialMesh(buffers.lat,lat);
 const rawWorldCorners=Float64Array.from(Array.from(lat.mesh.F).flatMap(i=>toWorld(lat.mesh.V[i]))),candidateRawPositions=Float64Array.from(material.V.flatMap(toWorld));
 const mapped=transferExactGridWeights({rawWorldCorners,gridWorld:scale*1.5,stockRest:Float32Array.from(record.rest),stockWeights:Float32Array.from(record.weights),candidateRawPositions});
 assert(mapped.stockRestExact&&mapped.sourceOwnersInherited);assert(mapped.weights.every((w,i)=>w===material.W[i]));
 return {points:Array.from(candidateRawPositions),owners:Array.from(mapped.owner)};
}
function auditLatSlidingPilot(records,buffers,poses,rawPosed,sourceSupport){
 for(const [k,v] of Object.entries(identities))assert.equal(sha(buffers[k]),v);
 const lat=mapOwners(records.find(x=>x.spec.id==="v59Lat"),buffers.lat,1.5,true),p=poses.find(x=>x.angle===84.0625);
 assert(p.actualAngle===84.0625&&p.loaded===17&&p.glError===0);
 const prior=JSON.parse(readFileSync("research/v077-20261227-1100-rigid-owner-depth-webkit-ci-result.json","utf8")),rawFailures=prior.rows.find(x=>x.target==="lat"&&x.angle===84.0625).vertex.worst;
 const support=JSON.parse(readFileSync("research/v077-20261227-1100-source-origin-support-ci-result.json","utf8"));
 assert(rawFailures.length===21&&support.lat.points===21&&support.lat.closestRib.rangeMm[0]>13&&support.lat.closestLowerRib.rangeMm[0]>64);
 const rawIds=new Set(rawFailures.map(x=>x.rawVertex));assert(support.lat.rows.every(x=>rawIds.has(x.rawVertex)));
 const M=materialMesh(buffers.lat,lat),graph=adjacency(M.V,M.F,M.W);
 const source=M.V.map(v=>mul(toWorld(v),1/scale));assert(Array.isArray(rawPosed)&&rawPosed.length===M.V.length*3&&rawPosed.every(Number.isFinite));const base=M.V.map((v,i)=>mul(unpose(p.transforms.scap,rawPosed.slice(i*3,i*3+3)),1/scale));let originFieldError=0;for(let i=0;i<M.V.length;i++)if(M.W[i]===0){const expected=mul(unpose(p.transforms.scap,pose(p.transforms.lat,toWorld(M.V[i]))),1/scale);originFieldError=Math.max(originFieldError,len(sub(expected,base[i])))}assert(originFieldError<.0001,'actual source point field origin differs from rigid owner');
 const bone=exactRawMaterialSource(buffers.scap);assert(bone.materialGate.topologyOK&&bone.materialGate.materialReady&&bone.gate.sourceExact);
 const bonePos=Array.from({length:bone.positions.length/3},(_,i)=>mul(toWorld(Array.from(bone.positions.subarray(3*i,3*i+3))),1/scale)),boneTriangles=Array.from({length:bone.faces.length/3},(_,i)=>[0,1,2].map(k=>bonePos[bone.faces[i*3+k]])),sampler=makeDepthSampler(boneTriangles);
 const seeds=Array.from(M.sourceIds.keys()).filter(i=>rawIds.has(M.sourceIds[i]));
 assert.equal(seeds.length,21,"unexpected material seam duplicate in sampled patch");assert(seeds.every(i=>M.W[i]===0),"seed itself not inherited origin");const eligibleSeeds=seeds.filter(i=>graph.eligible[i]),mixedBoundarySeeds=seeds.filter(i=>!graph.eligible[i]).map(i=>({materialVertex:i,rawVertex:M.sourceIds[i]}));
 const seedOffsets=new Map(),vertexBaseline=new Map(),unresolved=[];
 for(const i of eligibleSeeds){
  const sourceRaw=rawFailures.find(x=>x.rawVertex===M.sourceIds[i]);assert.deepEqual(sourceRaw.sourceAtlasMm,M.V[i]);
  const d=difference(sampler,source[i],base[i]);assert(d!==null&&Math.abs(d-sourceRaw.additionalDepthMm)<.0001);
  vertexBaseline.set(i,d);const c=correction(sampler,source[i],base[i]);if(c.resolved)seedOffsets.set(i,c.offset);else unresolved.push({vertex:i,...c});
 }
 const output={scope:"Adaptive necessary fixed-interface shape feasibility and directly measured source rib/thoracic proximity in legacy lat region and nearby legacy free tissue, using actual inherited stock normal field. Insertion and outside region unchanged. Existing original weight classes are unchanged and no precise geometry adopted. Bone-only source distance does not prove fascia is absent; no clinical/continuous/intermuscle/device acceptance.",sourceIdentity:identities,actualRawNormalFieldSamples:true,originFieldErrorMm:originFieldError,sourceVertices:M.V.length,sourceFaces:M.F.length,rawSeedCount:21,materialSeedCount:seeds.length,eligibleSeedCount:eligibleSeeds.length,unresolvedMixedBoundarySeeds:mixedBoundarySeeds,seedProjectionUnresolved:unresolved,pilots:[],releaseReady:false};
 if(unresolved.length||!eligibleSeeds.length)return output;
 const S=new Set(eligibleSeeds),coordMap=new Map();
 for(let i=0;i<M.V.length;i++){const key=M.V[i].join(",");let a=coordMap.get(key);if(!a)coordMap.set(key,a=[]);a.push(i)}
 // Hypothetical coherent transported tissue core. Keep source, immutable
 // baseline classes, and all points outside source-supported review patch.
 // This is not new anatomical assignment: the fascia is not modeled.
 const rigid=M.V.map(v=>mul(unpose(p.transforms.scap,pose(p.transforms.lat,toWorld(v))),1/scale));
 let translation=[0,0,0],unresolvedCommon=[],steps=[];
 for(let pass=0;pass<60;pass++){
  let count=0,max=-Infinity;
  for(const i of eligibleSeeds){
   const q=add3(rigid[i],translation),z=difference(sampler,source[i],q);if(z===null){unresolvedCommon.push({i,reason:"ambiguous current"});break}
   max=Math.max(max,z);if(z<=.04)continue;
   const grad=[0,1,2].map(k=>{const a=q.slice(),b=q.slice();a[k]+=.02;b[k]-=.02;const x=sampler.depth(a),y=sampler.depth(b);return x.resolved&&y.resolved?(x.depth-y.depth)/.04:NaN});
   if(grad.some(x=>!Number.isFinite(x))||len(grad)<.05){unresolvedCommon.push({i,reason:"ambiguous gradient"});break}
   const unit=mul3(grad,-1/len(grad));let move=null;
   for(const factor of [1,.5,.25]){const t=add3(translation,mul3(unit,Math.min(.35,z-.03)*factor));const q1=add3(rigid[i],t),v=difference(sampler,source[i],q1);if(v!==null&&v<z-1e-6){move=t;break}}
   if(!move){unresolvedCommon.push({i,reason:"projection no improvement"});break}translation=move;count++;
  }
  steps.push({pass,adjusted:count,worstDuringPassMm:max,translation:translation.slice()});if(unresolvedCommon.length||!count)break;
 }
 const commonDepth=eligibleSeeds.map(i=>difference(sampler,source[i],add3(rigid[i],translation)));
 output.commonTransport={translationMm:translation,unresolvedCommon,steps,allSeedsWithinPoint1:commonDepth.every(x=>x!==null&&x<=.1),worstAdditionalMm:commonDepth.some(x=>x===null)?null:Math.max(...commonDepth)};
 if(unresolvedCommon.length||!output.commonTransport.allSeedsWithinPoint1)return output;
 output.globalStockShape=classifyStock(M,source,base);
 output.adaptiveBoundary=adaptiveFrontier({M,source,base,graph,seedSet:S,rigid,translation,sourceSupport});
  return output;
}
export {auditLatSlidingPilot,prepareLatRawField};