/** Research-only actual raw field decomposition. No source, weights, owner
 * assignment, geometry, rig or normal application is changed. Cross-owner
 * attribute combinations are diagnostic counterfactuals, not valid anatomy. */
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
export {prepareLatRawField} from "./audit-lat-coherent-transport-pilot-v077.mjs";
const scale=.00555,sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,t)=>a.map(x=>x*t),norm=a=>Math.hypot(...a);
const className=w=>w===0?"origin":w===1?"insertion":"free";
const bucket=r=>r<.5?"compressed":r>2?"stretched":"within";
function prepareEdgeSamples(records,buffers,prep,rawPosed){
 const z=exactRawMaterialSource(buffers.lat),M=z.faces,n=z.positions.length/3,record=records.find(x=>x.spec.id==="v59Lat");
 assert.equal(createHash("sha256").update(buffers.lat).digest("hex"),"46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5");
 assert(z.materialGate.topologyOK&&z.materialGate.materialReady&&n===113996&&M.length===683928);
 assert(prep.points.length===n*3&&prep.owners.length===n&&rawPosed.length===n*3);
 assert(record.weights.length===record.lane.length&&record.lane.length===record.material.length);
 const at=(a,i)=>a.slice(3*i,3*i+3),attrs=i=>{const j=prep.owners[i];assert(j>=0&&j<record.weights.length);return [record.weights[j],record.lane[j],record.material[j]]};
 const seen=new Set(),groups=new Map(),counts={};
 for(let f=0;f<M.length;f+=3)for(let k=0;k<3;k++){
   const i=Math.min(M[f+k],M[f+(k+1)%3]),j=Math.max(M[f+k],M[f+(k+1)%3]),key=i*n+j;if(seen.has(key))continue;seen.add(key);
   const P=at(prep.points,i),Q=at(prep.points,j),L=norm(sub(P,Q));if(L/scale<.5)continue;
   const A=at(rawPosed,i),B=at(rawPosed,j),r=norm(sub(A,B))/L,ai=attrs(i),aj=attrs(j),kind=[className(ai[0]),className(aj[0])].sort().join("+")+"/"+bucket(r);
   const h=counts[kind]??={edges:0,sameOwner:0,sameWeight:0,sameLane:0,sameMaterial:0};h.edges++;h.sameOwner+=Number(prep.owners[i]===prep.owners[j]);h.sameWeight+=Number(ai[0]===aj[0]);h.sameLane+=Number(ai[1]===aj[1]);h.sameMaterial+=Number(ai[2]===aj[2]);
   let g=groups.get(kind);if(!g)groups.set(kind,g=[]);g.push({i,j,kind,Lmm:L/scale,ratio:r});
 }
 const samples=[];
 for(const [kind,g]of groups){g.sort((a,b)=>a.ratio-b.ratio||a.i-b.i||a.j-b.j);const m=Math.min(96,g.length);for(let k=0;k<m;k++){const a=g[Math.floor((k+.5)*g.length/m)],{i,j}=a;samples.push({...a,ownerA:prep.owners[i],ownerB:prep.owners[j],pA:at(prep.points,i),pB:at(prep.points,j),qA:at(rawPosed,i),qB:at(rawPosed,j),attrsA:attrs(i),attrsB:attrs(j)})}}
 return{counts,samples};
}
const q=(x,p)=>{const a=x.slice().sort((a,b)=>a-b);return a[Math.min(a.length-1,Math.floor(p*(a.length-1)))]};
const quantiles=a=>({min:q(a,0),median:q(a,.5),p95:q(a,.95),max:q(a,1)});
function vectorShapley(values){
 const x=Array.from({length:3},()=>[0,0,0]),weight=[1/3,1/6,1/3];
 for(let i=0;i<3;i++)for(let mask=0;mask<8;mask++)if(!(mask&(1<<i))){const k=(mask&1)+((mask>>1)&1)+((mask>>2)&1);x[i]=add(x[i],mul(sub(values[mask|(1<<i)],values[mask]),weight[k]))}
 assert(norm(sub(x.reduce(add,[0,0,0]),sub(values[7],values[0])))<1e-9);
 return x;
}
export function auditEdgeDecomposition(prepared,evaluations,pose){
 assert.equal(pose.actualAngle,84.0625);assert.equal(pose.loaded,17);assert.equal(pose.glError,0);assert.equal(evaluations.length,prepared.samples.length);
 const groups=new Map();let maxEndpointError=0;
 for(let i=0;i<evaluations.length;i++){
   const a=prepared.samples[i],e=evaluations[i];assert(e.atA.length===8&&e.atB.length===8&&e.atA.flat().every(Number.isFinite)&&e.atB.flat().every(Number.isFinite));
   maxEndpointError=Math.max(maxEndpointError,norm(sub(e.atA[0],a.qA))/scale,norm(sub(e.atB[7],a.qB))/scale);
   const l=a.Lmm*scale,rA=norm(sub(e.atB[0],e.atA[0]))/l,rB=norm(sub(e.atB[7],e.atA[7]))/l;
   const phiA=vectorShapley(e.atA),phiB=vectorShapley(e.atB),phi=phiA.map((v,k)=>(norm(v)+norm(phiB[k]))/(2*scale));
   const r={i:a.i,j:a.j,kind:a.kind,ownerA:a.ownerA,ownerB:a.ownerB,Lmm:a.Lmm,ratio:a.ratio,sameOwnerRatioA:rA,sameOwnerRatioB:rB,attrJumpMm:(norm(sub(e.atA[7],e.atA[0]))+norm(sub(e.atB[7],e.atB[0])))/(2*scale),shapleyMagnitudeMm:phi,weightChange:Math.abs(a.attrsB[0]-a.attrsA[0]),laneChange:Math.abs(a.attrsB[1]-a.attrsA[1]),materialChange:Math.abs(a.attrsB[2]-a.attrsA[2])};
   let g=groups.get(a.kind);if(!g)groups.set(a.kind,g=[]);g.push(r);
 }
 assert(maxEndpointError<.0001,"sample identity mismatch");
 return{scope:"Actual normal raw lat source edge field decomposition at 84.0625 degrees, exact inherited grid owners. Same endpoint attribute subsets isolate model field discontinuity but are not anatomical assignments. Deterministic ratio-quantile sampling; no new geometry, clinical, continuous, intermuscle or device acceptance.",maxEndpointErrorMm:maxEndpointError,globalCounts:prepared.counts,sampleCount:prepared.samples.length,groups:[...groups].map(([kind,g])=>({kind,samples:g.length,actualRatio:quantiles(g.map(x=>x.ratio)),sameAttrRatioA:quantiles(g.map(x=>x.sameOwnerRatioA)),sameAttrRatioB:quantiles(g.map(x=>x.sameOwnerRatioB)),bothSameAttrWithin:g.filter(x=>bucket(x.sameOwnerRatioA)==="within"&&bucket(x.sameOwnerRatioB)==="within").length,eitherSameAttrWithin:g.filter(x=>bucket(x.sameOwnerRatioA)==="within"||bucket(x.sameOwnerRatioB)==="within").length,attrJumpMm:quantiles(g.map(x=>x.attrJumpMm)),attrJumpPerSourceLength:quantiles(g.map(x=>x.attrJumpMm/x.Lmm)),shapleyMagnitudeMm:{weight:quantiles(g.map(x=>x.shapleyMagnitudeMm[0])),lane:quantiles(g.map(x=>x.shapleyMagnitudeMm[1])),material:quantiles(g.map(x=>x.shapleyMagnitudeMm[2]))},dominantAttribute:[0,1,2].map(k=>g.filter(x=>x.shapleyMagnitudeMm[k]>1e-9&&x.shapleyMagnitudeMm[k]===Math.max(...x.shapleyMagnitudeMm)).length),representatives:[g[0],g[Math.floor(g.length/2)],g.at(-1)]})),releaseReady:false};
}
export {prepareEdgeSamples};
