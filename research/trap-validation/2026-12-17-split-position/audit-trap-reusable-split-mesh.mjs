import {makeReusableSplitMesh} from './trap-reusable-split-mesh.mjs';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {performance} from 'node:perf_hooks';
const hash=x=>createHash('sha256').update(x).digest('hex');
const typed=(bytes,T)=>new T(bytes.buffer.slice(bytes.byteOffset,bytes.byteOffset+bytes.byteLength));
const base='trap-split-precision-render-check/webkit';
const tbuf=readFileSync('../preview-direction-motion/research/trap-preview/data/triangles.u32le');
const topology=typed(tbuf,Uint32Array);
const fixture=JSON.parse(readFileSync(`${base}/bound-payloads.json`, 'utf8'));
const tests=Object.values(fixture).sort((a,b)=>a.case-b.case);
const fixtures=tests.map(({case:i,origin})=>{
  const high=typed(readFileSync(`${base}/case-${i}-high.f32le`),Float32Array);
  const low=typed(readFileSync(`${base}/case-${i}-low.f32le`),Float32Array);
  return {origin, src:Float64Array.from(high,(x,j)=>origin[j%3]+x+low[j]), high, low};
});
assert.equal(fixtures.length,3);
const n=fixtures[0].src.length/3, mesh=makeReusableSplitMesh(topology,n,fixtures[0].origin);
assert.equal(mesh.buffers.indices.length,topology.length);
assert.deepEqual(Array.from(mesh.buffers.indices),Array.from(topology));
function ref(positions) {
 const v=[];for(let i=0;i<positions.length;i+=3)v.push([...positions.subarray(i,i+3)]);
 const norms=v.map(()=>[0,0,0]);
 const sub=(a,b)=>a.map((x,i)=>x-b[i]);
 const cross=(u,v)=>[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
 for(let i=0;i<topology.length;i+=3){
  const a=topology[i],b=topology[i+1],c=topology[i+2];
  const nn=cross(sub(v[b],v[a]),sub(v[c],v[a]));
  for(const j of [a,b,c])norms[j]=norms[j].map((w,t)=>w+nn[t]);
 }
 return Float32Array.from(norms.flatMap(nn=>{
  const l=1/(Math.hypot(...nn)||1);return nn.map(x=>x*l);
 }));
}
const rawDiffs=[];
for(const f of fixtures){
 const w=mesh.update(f.src);
 assert.equal(w,mesh.buffers); assert.deepEqual(f.origin,fixtures[0].origin);
 const r=ref(f.src);
 let mm=0,v=0;
 for(let i=0;i<f.src.length;i++){
  mm=Math.max(mm,Math.abs(w.high[i]+w.low[i]-f.high[i]-f.low[i]));
  v=Math.max(v,Math.abs(w.normal[i]-r[i]));
 }
 assert.equal(v,0);
 assert(mm<3e-15);
 rawDiffs.push({maxStoredCoordinateDifferenceWorld:mm,maxNormalDifference:v});
}
const refTimes=[],newTimes=[];
for(let i=0;i<60;i++){
 const f=fixtures[i%3];
 let t=performance.now();mesh.update(f.src);let u=performance.now();ref(f.src);let v=performance.now();
 if(i>=12){newTimes.push(u-t);refTimes.push(v-u);}
}
const percent=(a,p)=>a.slice().sort((x,y)=>x-y)[Math.floor((a.length-1)*p)];
const receipt={scope:"Cloud Node host-only pack-and-normals replay, three measured geometric fixtures; reconstructs model coordinates from recorded encoding. Not renderer, GPU cache, graphics FPS, mobile or release validation.",topologySHA:hash(tbuf),vertices:n,triangles:topology.length/3,rawDiffs,typedArrayBytesIncludingFloat64NormalAccumulator:mesh.allocatedBytes,singleWorkspaceForAllPoses:true,benchmarkMs:{sampleCount:newTimes.length,reusableIncludesSplitAndNormals:{median:percent(newTimes,.5),p95:percent(newTimes,.95)},referenceNormalsOnly:{median:percent(refTimes,.5),p95:percent(refTimes,.95)}},releaseEligible:false};
writeFileSync('trap-reusable-split-mesh-audit.json',JSON.stringify(receipt,null,2)+'\n');console.log(JSON.stringify(receipt));
