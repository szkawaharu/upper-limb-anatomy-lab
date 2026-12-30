import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
import {exactRawMaterialSource} from '../work0330/repo/research/exact-raw-material-source-v077.mjs';
const name='FMA13398.stl',D='work0830/results/source-components',buf=fs.readFileSync('/tmp/atlas0530/'+name),sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const atlas=JSON.parse(fs.readFileSync('work0330/atlas.log','utf8').split('V077_PINNED_ATLAS_PREFETCH ').at(-1)).verified;assert.equal(sha(buf),atlas.find(x=>x.file===name||x.id+'.stl'===name)?.sha256);
const count=buf.readUInt32LE(80),omit=[],keep=[],raw=[];
for(let i=0;i<count;i++){
 const p=Array.from({length:3},(_,j)=>Array.from({length:3},(_,a)=>buf.readFloatLE(96+i*50+12*j+4*a))),same=new Set(p.map(x=>x.join(','))).size<3;
 if(same){omit.push({faceID:i,rawCorners:p,rawFaceSHA:sha(buf.subarray(84+50*i,84+50*(i+1))),reason:'exact repeated source corner, area exactly zero'});continue}
 keep.push(i);raw.push(buf.subarray(84+50*i,84+50*(i+1)));
}
assert.equal(omit.length,2);assert.deepEqual(omit.map(x=>x.faceID),[171010,171021]);
const head=Buffer.from(buf.subarray(0,84));head.writeUInt32LE(keep.length,80);const filtered=Buffer.concat([head,...raw]);const result=exactRawMaterialSource(new Uint8Array(filtered));
assert(result.gate.sourceExact&&result.materialGate.topologyOK);const sourceIDs=Uint32Array.from(result.sourceFaceIds,i=>keep[i]);
const rawSourceRemap=Array.from(result.omittedPairs,x=>({faceIDs:x.faceIds.map(i=>keep[i]),sourceVertexIDs:x.sourceVertexIds}));
const F=result.faces,V=result.positions;
for(let i=0;i<F.length/3;i++){const j=sourceIDs[i];for(let q=0;q<3;q++)for(let a=0;a<3;a++)assert.equal(V[F[3*i+q]*3+a],buf.readFloatLE(96+j*50+12*q+4*a))}
const report={scope:'Non-destructive derived material view. Full source exact hash retained; only two repeated-corner zero-area source triangles excluded before existing closed-material proof. Opposite isolated triangle pairs documented separately. No attachment/deformation/release approval.',sourceSHA:sha(buf),sourceFaces:count,excludedDegenerate:omit,filteredSHA:sha(filtered),filteredFaces:keep.length,sourceEdgeTwo:result.sourceEdgeTwo,sourceEdgeFour:result.sourceEdgeFour,cancelingPairs:rawSourceRemap,materialVertices:V.length/3,materialFaces:F.length/3,materialComponents:result.materialGate.components,materialReady:result.materialGate.materialReady,materialTopologyOK:result.materialGate.topologyOK,sourceExact:result.gate.sourceExact,materialSourceFaceIdsSHA:sha(Buffer.from(sourceIDs.buffer)),materialPositionsSHA:sha(Buffer.from(V.buffer)),materialFacesSHA:sha(Buffer.from(F.buffer)),releaseReady:false};
console.log(JSON.stringify(report));fs.writeFileSync(D+'/serratus-source0830.json',JSON.stringify(report,null,2));
