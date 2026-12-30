/** Exact separate material solver source selection, no original source deletion.
 * Three closed coplanar zero-thickness components proved to have equal
 * opposite support and no isolated original fixed coarse point.
 * Keep all negative cavity-like shells and their orientation unchanged. */
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
import {auditSourceSeamCandidate} from '../work0330/repo/research/source-seam-gate-v077.mjs';
const O='work0830/results',P=O+'/component-mesh',T=O+'/derived-material';fs.mkdirSync(T,{recursive:true});
const proof=JSON.parse(fs.readFileSync(O+'/source-planar-cancel0830.json')).rows,owners=JSON.parse(fs.readFileSync(O+'/planar-cancel-owners0830.json')).rows,src=JSON.parse(fs.readFileSync(O+'/source-component-nesting0830.json')).rows;
const H=a=>crypto.createHash('sha256').update(Buffer.from(a.buffer,a.byteOffset,a.byteLength)).digest('hex'),read=(p,T)=>{const b=fs.readFileSync(p);return new T(b.buffer,b.byteOffset,b.length/T.BYTES_PER_ELEMENT)};
const out=[];
for(const x of owners){
 const k=x.muscle,V=read(P+'/'+k+'-positions.bin',Float32Array),F=read(P+'/'+k+'-faces.bin',Uint32Array),ID=read(P+'/'+k+'-sourceFaceIds.bin',Uint32Array),keep=new Set(x.excludedSourceFaces);assert(x.restHashExact&&!x.isolatedOwnerPins.length);
 for(const t of proof.filter(y=>y.muscle===k)){
  assert(t.equalSupportOppositeOrientationExact&&t.allSourceVerticesCoplanarExactly&&t.sourceRetained)
  const q=src.find(y=>y.muscle===k&&y.component===t.component);assert(q.exactVolumeNumerator==='0'&&q.positiveComparisons.every(v=>!v.exactTriangleHits.length));
 }
 const map=new Map(),vv=[],ff=[],sf=[],ignored=[];
 for(let i=0;i<ID.length;i++){if(keep.has(ID[i])){ignored.push(ID[i]);continue}sf.push(ID[i]);for(let j=0;j<3;j++){const p=F[3*i+j];let n=map.get(p);if(n===undefined){n=vv.length/3;map.set(p,n);vv.push(V[3*p],V[3*p+1],V[3*p+2])}ff.push(n)}}
 assert.deepEqual(ignored.sort((a,b)=>a-b),[...keep].sort((a,b)=>a-b));const v=Float32Array.from(vv),f=Uint32Array.from(ff),s=Uint32Array.from(sf),o=new Uint8Array(v.length/3);
 const gate=auditSourceSeamCandidate({sourcePositions:v,sourceFaces:f,candidatePositions:v,candidateFaces:f,sourceOwner:o,candidateOwner:o});assert(gate.topologyOK&&gate.materialReady);
 // Prove exact source-corner and orientation correspondence against original retained derived source.
 const ref=new Map(Array.from(ID,(id,i)=>[id,i]));for(let i=0;i<s.length;i++){const j=ref.get(s[i]);for(let q=0;q<3;q++)for(let a=0;a<3;a++)assert.equal(v[f[i*3+q]*3+a],V[F[j*3+q]*3+a])}
 for(const[n,a]of Object.entries({positions:v,faces:f,sourceFaceIds:s}))fs.writeFileSync(T+'/'+k+'-'+n+'.bin',Buffer.from(a.buffer,a.byteOffset,a.byteLength));
 const row={muscle:k,oldDerivedFaces:ID.length,newDerivedFaces:s.length,sourceExactCornerPreservation:true,omittedZeroThicknessSourceFaces:ignored,oldFixedPointsLost:0,materialTopologyOK:gate.topologyOK,positiveVolumeComponentGate:gate.materialReady,components:gate.components,positionSHA:H(v),facesSHA:H(f),sourceFaceIdsSHA:H(s),releaseReady:false};out.push(row);console.log(k,JSON.stringify(row));
}
fs.writeFileSync(T+'/receipt.json',JSON.stringify({scope:'Separate volumetric material selection; source atlas and stock/render bindings untouched; exact planar zero-thickness proof; only source topology/positive shell check, not all contacts/material deformation/release.',rows:out},null,2));
