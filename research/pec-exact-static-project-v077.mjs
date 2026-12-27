/** Research-only exact original pectoralis abdominal material field and
 * static constrained shape projection. No source vertex or inherited
 * rigid endpoint is altered. Not an anatomy or continuous release gate. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {reproduceStockGrid,transferExactGridWeights} from "./exact-source-grid-ownership-v077.mjs";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
const scale=.00555,world=([x,y,z])=>[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08],H=b=>createHash("sha256").update(b).digest("hex"),B=x=>Buffer.from(x.buffer,x.byteOffset,x.byteLength);
const at=(x,i)=>[x[3*i],x[3*i+1],x[3*i+2]],add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),mul=(a,s)=>a.map(x=>x*s),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],len=a=>Math.hypot(...a);
function mappedMaterial(record,buf){
 const z=exactRawMaterialSource(buf);assert(z.gate.sourceExact&&z.materialGate.topologyOK&&z.materialGate.materialReady,"closed exact source material gate");
 const rawWorld=new Float64Array(z.rawCorners.length);for(let i=0;i<z.rawCorners.length;i+=3)rawWorld.set(world(z.rawCorners.subarray(i,i+3)),i);
 const points=new Float64Array(z.positions.length);for(let i=0;i<z.positions.length;i+=3)points.set(world(z.positions.subarray(i,i+3)),i);
 const stockRest=Float32Array.from(record.rest),stockWeights=Float32Array.from(record.weights);
 const grid=reproduceStockGrid({rawWorldCorners:rawWorld,gridWorld:scale});assert.equal(H(B(grid.vertices)),H(B(stockRest)),"stock grid not exact");
 const M=transferExactGridWeights({rawWorldCorners:rawWorld,gridWorld:scale,stockRest,stockWeights,candidateRawPositions:points});
 assert(M.stockRestExact&&M.sourceOwnersInherited);
 const fixed=Uint8Array.from(M.weights,w=>Number(w===0||w===1));
 const stats={sourceHash:H(buf),rawVertices:z.sourcePositions.length/3,sourceFaces:z.sourceFaces.length/3,materialVertices:points.length/3,materialFaces:z.faces.length/3,sourceRetained:true,materialReady:true,stockExact:true,stockVertices:stockWeights.length,stockRestSHA:H(B(stockRest)),rawWeightSHA:H(B(M.weights)),origin:M.weights.filter(w=>w===0).length,insertion:M.weights.filter(w=>w===1).length,free:fixed.filter(w=>!w).length,sourceEdgeFour:z.sourceEdgeFour,omittedPairs:z.omittedPairs.length};
 return {points:Array.from(points),owners:Array.from(M.owner),fixed,weights:M.weights,F:z.faces,stats};
}
function triangleArea(P,i,j,k){return len(cross(sub(at(P,j),at(P,i)),sub(at(P,k),at(P,i))))}
function volume(P,F,center){let v=0;for(let f=0;f<F.length;f+=3){const a=sub(at(P,F[f]),center),b=sub(at(P,F[f+1]),center),c=sub(at(P,F[f+2]),center);v+=dot(a,cross(b,c))/6}return v}
function prepare(P,F,fixed){
 const n=P.length/3,edges=[],seen=new Set(),fa=new Float64Array(F.length/3);let center=[0,0,0];
 for(let i=0;i<n;i++)center=add(center,at(P,i));center=mul(center,1/n);
 for(let f=0;f<F.length;f+=3){const ids=[F[f],F[f+1],F[f+2]];fa[f/3]=triangleArea(P,...ids);assert(fa[f/3]>0);
  for(let k=0;k<3;k++){const i=ids[k],j=ids[(k+1)%3],key=Math.min(i,j)*n+Math.max(i,j);if(seen.has(key))continue;seen.add(key);const L=len(sub(at(P,i),at(P,j)));assert(L>0);edges.push({i,j,L,eligible:L>=.5})}
 }
 const V=volume(P,F,center);assert(Number.isFinite(V)&&Math.abs(V)>1e-6);return {P,F,fixed,n,fa,edges,V,center};
}
function shape(M,Q,base=null){
 const {P,F,fixed,fa,edges,V,center}=M,area={n:fa.length,bad:0,newBad:0,fixedBad:0,min:Infinity,max:0},edge={n:0,bad:0,newBad:0,fixedBad:0,min:Infinity,max:0};
 const put=(s,r,old,f)=>{const bad=r<.5||r>2;s.bad+=Number(bad);s.fixedBad+=Number(bad&&f);s.newBad+=Number(bad&&old>=.5&&old<=2);s.min=Math.min(s.min,r);s.max=Math.max(s.max,r)};
 for(let f=0;f<F.length;f+=3){const i=F[f],j=F[f+1],k=F[f+2],r=triangleArea(Q,i,j,k)/fa[f/3],old=base?triangleArea(base,i,j,k)/fa[f/3]:r;put(area,r,old,fixed[i]&&fixed[j]&&fixed[k])}
 for(const e of edges){if(!e.eligible)continue;edge.n++;const r=len(sub(at(Q,e.i),at(Q,e.j)))/e.L,old=base?len(sub(at(base,e.i),at(base,e.j)))/e.L:r;put(edge,r,old,fixed[e.i]&&fixed[e.j])}
 let fixedError=0,maxMove=0;for(let i=0;i<M.n;i++){const d=base?len(sub(at(Q,i),at(base,i))):0;if(fixed[i])fixedError=Math.max(fixedError,d);maxMove=Math.max(maxMove,d)}
 const ratio=volume(Q,F,center)/V;
 return {area,edge,volumeRatio:ratio,fixedErrorMm:fixedError,maxMoveMm:maxMove,shapeGate:!area.bad&&!edge.bad&&ratio>=.95&&ratio<=1.05&&fixedError===0,releaseReady:false};
}
function project(M,Q,steps,tether){
 const {P,F,fixed,edges,fa,V,center}=M,X=Float64Array.from(Q),G=new Float64Array(Q.length);
 function move(i,g,lambda,cap=.7){if(fixed[i])return;const d=mul(g,lambda),n=len(d),k=n>cap?cap/n:1;for(let j=0;j<3;j++)X[3*i+j]+=d[j]*k}
 function constrainVolume(){G.fill(0);let cur=0;for(let f=0;f<F.length;f+=3){const ids=[F[f],F[f+1],F[f+2]],a=sub(at(X,ids[0]),center),b=sub(at(X,ids[1]),center),c=sub(at(X,ids[2]),center),gs=[cross(b,c),cross(c,a),cross(a,b)];cur+=dot(a,gs[0])/6;
  for(let k=0;k<3;k++){if(fixed[ids[k]])continue;for(let j=0;j<3;j++)G[3*ids[k]+j]+=gs[k][j]/6}}
 const r=cur/V,target=Math.max(.975,Math.min(1.025,r))*V,d=cur-target;if(Math.abs(d)<1e-10)return;let sum=0;for(const x of G)sum+=x*x;if(sum<1e-12)return;const lambda=-.55*d/sum;for(let i=0;i<M.n;i++)if(!fixed[i])move(i,at(G,i),lambda,.45);
 }
 for(let it=0;it<steps;it++){
  const order=(it%2===0?edges:edges.slice().reverse());
  for(const e of order){if(fixed[e.i]&&fixed[e.j])continue;const d=sub(at(X,e.j),at(X,e.i)),L=len(d);if(L<1e-12)continue;const t=Math.max(.63*e.L,Math.min(1.6*e.L,L)),err=L-t;if(Math.abs(err)<1e-10)continue;const g=mul(d,1/L),den=2-fixed[e.i]-fixed[e.j],lam=.65*err/den;move(e.i,g,lam);move(e.j,g,-lam)}
  for(let s=0;s<fa.length;s++){const f=(it%2===0?s:fa.length-1-s)*3,i=F[f],j=F[f+1],k=F[f+2];if(fixed[i]&&fixed[j]&&fixed[k])continue;const a=at(X,i),b=at(X,j),c=at(X,k),cr=cross(sub(b,a),sub(c,a)),A=len(cr);if(A<1e-10)continue;const target=Math.max(.64*fa[f/3],Math.min(1.58*fa[f/3],A));if(Math.abs(A-target)<1e-10)continue;const n=mul(cr,1/A),g=[cross(sub(b,c),n),cross(sub(c,a),n),cross(sub(a,b),n)],ids=[i,j,k];let norm=0;for(let x=0;x<3;x++)if(!fixed[ids[x]])norm+=dot(g[x],g[x]);if(norm<1e-12)continue;const l=-.55*(A-target)/norm;for(let x=0;x<3;x++)move(ids[x],g[x],l)}
  constrainVolume();
  if(tether>0&&it%4===0)for(let i=0;i<M.n;i++)if(!fixed[i])move(i,sub(at(Q,i),at(X,i)),tether,.15);
 }
 assert(X.every(Number.isFinite));for(let i=0;i<M.n;i++)if(fixed[i])for(let j=0;j<3;j++)assert.equal(X[3*i+j],Q[3*i+j]);
 return X;
}
function rotate(q,v){const u=q.slice(0,3),c=cross(u,v);return add(v,add(mul(c,2*q[3]),mul(cross(u,c),2)))}
function relative(t,p){if(!t)return p;return mul(add(rotate([-t.q[0],-t.q[1],-t.q[2],t.q[3]],sub(mul(p,scale),t.p)),t.rest),1/scale)}
function contactSampler(buf){const z=exactRawMaterialSource(buf);assert(z.gate.sourceExact&&z.materialGate.materialReady);const V=Array.from({length:z.positions.length/3},(_,i)=>mul(world(at(z.positions,i)),1/scale));return makeDepthSampler(Array.from({length:z.faces.length/3},(_,i)=>[0,1,2].map(k=>V[z.faces[3*i+k]])))}
function sampleContact(M,Q,X,pose,bones){
 const ids=new Set(Array.from({length:Math.min(384,M.n)},(_,k)=>Math.floor((k+.5)*M.n/Math.min(384,M.n))));
 const moved=Array.from({length:M.n},(_,i)=>({i,d:len(sub(at(Q,i),at(X,i)))})).sort((a,b)=>b.d-a.d).slice(0,32);for(const x of moved)ids.add(x.i);
 const rows=[];
 for(const bone of bones){
  let sampler;try{sampler=contactSampler(bone.buf)}catch(e){rows.push({bone:bone.name,error:String(e),unresolved:ids.size});continue}
  const t=pose.transforms[bone.name]??null;let n=0,unresolved=0,baselineBad=0,candidateBad=0,newBad=0,maxBaseline=0,maxCandidate=0,maxAdditional=0;
  for(const i of ids){const d=sampler.depth(at(M.P,i)),q=sampler.depth(relative(t,at(Q,i))),x=sampler.depth(relative(t,at(X,i)));if(!d.resolved||!q.resolved||!x.resolved){unresolved++;continue}
   const a=q.depth-d.depth,b=x.depth-d.depth;n++;baselineBad+=Number(a>.1);candidateBad+=Number(b>.1);newBad+=Number(a<=.1&&b>.1);maxBaseline=Math.max(maxBaseline,a);maxCandidate=Math.max(maxCandidate,b);maxAdditional=Math.max(maxAdditional,x.depth-q.depth)}
  rows.push({bone:bone.name,sampled:ids.size,resolved:n,unresolved,baselineBad,candidateBad,newBad,maxBaselineMm:maxBaseline,maxCandidateMm:maxCandidate,maxAdditionalVsBaselineMm:maxAdditional});
 }
 return rows;
}
function auditPec(mapped,poses,bones){
 const P=Float64Array.from(mapped.points,x=>x/scale),M=prepare(P,mapped.F,mapped.fixed),rows=[];let candidate=null;
 for(const pose of poses){assert(pose.actualAngle===pose.angle&&pose.loaded===17&&pose.glError===0);const Q=Float64Array.from(pose.points,x=>x/scale),stock=shape(M,Q);rows.push({angle:pose.angle,stock});
  if(pose.angle!==90)continue;
  const options=[];let best=null;
  for(const [steps,tether] of [[100,.01],[240,.004],[480,0]]){const X=project(M,Q,steps,tether),s=shape(M,X,Q);const score=s.area.bad+s.edge.bad+Math.abs(s.volumeRatio-1)*1000;options.push({steps,tether,shape:s,score});if(!best||score<best.score)best={steps,tether,shape:s,score,X}}
  const contact=sampleContact(M,Q,best.X,pose,bones);candidate={angle:90,options,best:{steps:best.steps,tether:best.tether,shape:best.shape},selectedSampleContact:contact,shapeGate:best.shape.shapeGate,completeContactGate:false,continuousGate:false,selfGate:false,releaseReady:false};
 }
 return {scope:"Actual original source pectoralis abdominal material at exact inherited stock point fields; separate static free-only edge/area/total-volume projection at p90 elevation90. All inherited fixed positions retained; selected vertex bone-depth sampling only, not full contact, self, local volume, clinical, visual or release verification.",...mapped.stats,rows,candidate,physicalDevice:false,releaseReady:false};
}
export {mappedMaterial,auditPec};
