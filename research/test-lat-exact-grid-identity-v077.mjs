import {readPinnedSource} from "./read-pinned-lat-atlas-v077.mjs";
import {reproduceStockGrid,transferExactGridWeights} from "./exact-source-grid-ownership-v077.mjs";
import {createHash} from "node:crypto";
import assert from "node:assert/strict";
const b=await readPinnedSource("FMA13358.stl"),n=b.readUInt32LE(80),s=.00555,world=new Float64Array(n*9),unique=new Map();
assert.equal(b.length,84+n*50);
for(let i=0;i<n;i++)for(let j=0;j<3;j++){const k=96+50*i+12*j,p=[b.readFloatLE(k),b.readFloatLE(k+4),b.readFloatLE(k+8)],q=[-(p[0]+14)*s,1.70+(p[2]-1341)*s,(p[1]+72)*s+.08];world.set(q,(i*3+j)*3);unique.set(q.join(","),q)}
const g=reproduceStockGrid({rawWorldCorners:world,gridWorld:1.5*s}),H=x=>createHash("sha256").update(Buffer.from(x.buffer,x.byteOffset,x.byteLength)).digest("hex");assert.equal(g.vertices.length/3,41914);const hash=H(g.vertices),expected="1000ac0f0144b5f3dae57fc3a27aa85087fc276cc254662c5e43255d9cf00de0";
// Published 09:00 actual stock ordinary CPU rest SHA. A mismatch is a
// rejection, not silently relaxed. No stock weight bytes are available here.
assert.equal(hash,expected);
const candidate=Float64Array.from([...unique.values()].flat());assert.equal(candidate.length/3,113929);
const dummy=Float32Array.from({length:g.vertices.length/3},(_,i)=>i%3===0?0:i%3===1?1:.5);
const mapped=transferExactGridWeights({rawWorldCorners:world,gridWorld:1.5*s,stockRest:g.vertices,stockWeights:dummy,candidateRawPositions:candidate});
assert(mapped.stockRestExact&&mapped.sourceOwnersInherited&&!mapped.releaseReady);assert.equal(mapped.weights.length,candidate.length/3);assert.equal(mapped.origin+mapped.insertion+mapped.free,candidate.length/3);
const wrong=g.vertices.slice();wrong[0]+=0.001;assert.throws(()=>transferExactGridWeights({rawWorldCorners:world,gridWorld:1.5*s,stockRest:wrong,stockWeights:dummy,candidateRawPositions:candidate}));
const moved=candidate.slice();moved[0]+=.0000001;assert.throws(()=>transferExactGridWeights({rawWorldCorners:world,gridWorld:1.5*s,stockRest:g.vertices,stockWeights:dummy,candidateRawPositions:moved}));
console.log("V077_LAT_GRID_IDENTITY "+JSON.stringify({scope:"Actual pinned public raw lat; normal incremental cluster rest exactly matches earlier real app stock CPU data. Transfer tested with synthetic weights only; no actual pin assignment or final geometry approval.",rawVertices:candidate.length/3,rawTriangles:n,stockVertices:g.vertices.length/3,stockRestSHA:hash,expectedStockRestSHA:expected,matched:true,syntheticWeightTransfer:true,sourceMovedRejected:true,wrongStockRejected:true,releaseReady:false}));
