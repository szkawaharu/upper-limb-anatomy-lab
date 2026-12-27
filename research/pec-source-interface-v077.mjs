/** Research-only original pectoralis abdominal/sternal part interface
 * nearest-distance audit. Exact inherited source material and actual
 * original point field; unsigned proximity is not intersection or tissue
 * attachment evidence. No changes to source. */
import assert from "node:assert/strict";
import {makeDepthSampler} from "./closed-source-depth-sampler-v077.mjs";
import {exactRawMaterialSource} from "./exact-raw-material-source-v077.mjs";
import {reproduceStockGrid,transferExactGridWeights} from "./exact-source-grid-ownership-v077.mjs";
import {createHash} from "node:crypto";
const scale=.00555,at=(P,i)=>[P[3*i],P[3*i+1],P[3*i+2]],sub=(a,b)=>a.map((x,i)=>x-b[i]),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],len=a=>Math.hypot(...a);
// Unsigned nearest geometry does not require a material volume. Preserve
// all original source faces even when the material/volume hypothesis failed.
function mapSourceSurface(record,buf){
 const z=exactRawMaterialSource(buf);assert(z.gate.sourceExact,"exact original source required");
 const world=([x,y,z])=>[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08],H=b=>createHash("sha256").update(b).digest("hex"),bytes=x=>Buffer.from(x.buffer,x.byteOffset,x.byteLength);
 const corners=new Float64Array(z.rawCorners.length),points=new Float64Array(z.sourcePositions.length);
 for(let i=0;i<corners.length;i+=3)corners.set(world(z.rawCorners.subarray(i,i+3)),i);
 for(let i=0;i<points.length;i+=3)points.set(world(z.sourcePositions.subarray(i,i+3)),i);
 const stockRest=Float32Array.from(record.rest),stockWeights=Float32Array.from(record.weights),grid=reproduceStockGrid({rawWorldCorners:corners,gridWorld:scale});
 assert.equal(H(bytes(grid.vertices)),H(bytes(stockRest)),"stock original grid identity");
 const m=transferExactGridWeights({rawWorldCorners:corners,gridWorld:scale,stockRest,stockWeights,candidateRawPositions:points});assert(m.stockRestExact&&m.sourceOwnersInherited);
 const fixed=Uint8Array.from(m.weights,w=>Number(w===0||w===1));
 return {points:Array.from(points),owners:Array.from(m.owner),fixed,F:z.sourceFaces,stats:{sourceHash:H(buf),sourceVertices:points.length/3,sourceFaces:z.sourceFaces.length/3,sourceExact:true,stockGridExact:true,materialReady:z.materialGate.materialReady,sourceEdgeFour:z.sourceEdgeFour,origin:m.weights.filter(w=>w===0).length,insertion:m.weights.filter(w=>w===1).length}};
}
function surface(P,F){
 const triangles=[];let degenerate=0;
 for(let i=0;i<F.length;i+=3){const t=[at(P,F[i]),at(P,F[i+1]),at(P,F[i+2])];if(len(cross(sub(t[1],t[0]),sub(t[2],t[0])))<=1e-9){degenerate++;continue}triangles.push(t)}
 assert(triangles.length>0);return{sampler:makeDepthSampler(triangles),degenerate,triangles:triangles.length};
}
function quantile(values,q){if(!values.length)return null;const s=[...values].sort((a,b)=>a-b);return s[Math.min(s.length-1,Math.floor(q*(s.length-1)))]}
function nearest(P,S,ids){return ids.map(i=>Math.sqrt(S.sampler.nearest2(at(P,i))))}
function originalSide(mapped,other){
 const P=Float64Array.from(mapped.points,x=>x/scale),O=Float64Array.from(other.points,x=>x/scale);
 const s=surface(O,other.F);assert.equal(s.degenerate,0);const ids=Array.from({length:P.length/3},(_,i)=>i),d=nearest(P,s,ids);
 const mask=Uint8Array.from(d,x=>Number(x<=2)),near=ids.filter(i=>mask[i]),faces=[];
 for(let f=0;f<mapped.F.length;f+=3){const ids=[mapped.F[f],mapped.F[f+1],mapped.F[f+2]];if(ids.some(i=>mask[i])){const [a,b,c]=ids.map(i=>at(P,i));faces.push({ids:ids.filter(i=>mask[i]),area:len(cross(sub(b,a),sub(c,a)))/2})}}
 return {P,near,d,faces,stats:{vertices:ids.length,sourceWithin1:d.filter(x=>x<=1).length,sourceWithin2:near.length,sourceWithin5:d.filter(x=>x<=5).length,sourceInterfaceAreaMm2:faces.reduce((n,f)=>n+f.area,0),sourceNearFixed:near.filter(i=>mapped.fixed[i]).length}};
}
function row(side,Q,S,neutral,mapped){
 const d=nearest(Q,S,side.near),tab=new Map(side.near.map((i,k)=>[i,d[k]])),delta=d.map((x,k)=>x-side.d[side.near[k]]),neutralDelta=neutral?d.map((x,k)=>x-neutral[k]):null;
 const worst=side.near.map((i,k)=>({id:i,sourceDistanceMm:side.d[i],distanceMm:d[k],deltaMm:delta[k],neutralDeltaMm:neutralDelta?.[k]??null,fixed:!!mapped.fixed[i],sourceWorldMm:at(side.P,i)})).sort((a,b)=>b.deltaMm-a.deltaMm).slice(0,12);
 return {nearSourceVertices:side.near.length,posedWithin2:d.filter(x=>x<=2).length,posedOver5:d.filter(x=>x>5).length,posedOver10:d.filter(x=>x>10).length,medianMm:quantile(d,.5),p90Mm:quantile(d,.9),maxMm:quantile(d,1),maxDeltaFromSourceMm:quantile(delta,1),p90DeltaFromNeutralMm:neutralDelta?quantile(neutralDelta,.9):null,faceAreaTouchingInterfaceWithAnyNearVertexOver5Mm2:side.faces.filter(f=>f.ids.some(i=>tab.get(i)>5)).reduce((n,f)=>n+f.area,0),worst,distances:d};
}
function auditInterface(A,B,poses){
 const a=originalSide(A,B),b=originalSide(B,A),rows=[];let neutralA=null,neutralB=null;
 for(const p of poses){assert(p.actualAngle===p.angle&&p.loaded===17&&p.glError===0);const X=Float64Array.from(p.abd,x=>x/scale),Y=Float64Array.from(p.stern,x=>x/scale);const sx=surface(X,A.F),sy=surface(Y,B.F);
  const x=row(a,X,sy,neutralA,A),y=row(b,Y,sx,neutralB,B);if(p.angle===0){neutralA=x.distances;neutralB=y.distances}
  const {distances:dx,...xa}=x,{distances:dy,...ya}=y;rows.push({angle:p.angle,plane:p.plane,posedDegenerateAbd:sx.degenerate,posedDegenerateStern:sy.degenerate,abdToStern:xa,sternToAbd:ya});
 }
 return {scope:"Actual original exact source surface point fields of pectoralis abdominal and sternal parts, source vertices within 2 model mm of other original source surface tracked through p90 static poses. Unsigned nearest distances only; no intersection, clinical attachment, continuous, visual or precise candidate acceptance. No source/ownership changes.",sourceAbd:A.stats,sourceStern:B.stats,originalInterface:{abdToStern:a.stats,sternToAbd:b.stats},rows,releaseReady:false,physicalDevice:false};
}
export {mapSourceSurface,auditInterface};
