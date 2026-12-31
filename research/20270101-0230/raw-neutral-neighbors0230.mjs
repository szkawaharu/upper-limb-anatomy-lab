/** Derived exact raw material triangle views for all 16 neighboring
 * muscles. Immutable source STL hashes, source face identities, no
 * inferred owner, no source or public changes. */
import fs from 'node:fs';import assert from 'node:assert/strict';import crypto from 'node:crypto';
import {exactRawMaterialSource} from '../exact-raw-material-source-v077.mjs';
const G='../grid0230/raw-neighbors',H=b=>crypto.createHash('sha256').update(b).digest('hex');
const prev=JSON.parse(fs.readFileSync('research/20270101-0200/all-muscle-source-topology0200.json'));const serr=JSON.parse(fs.readFileSync('research/20270101-0200/serratus-zero-face-audit0200.json'));const out=[];
for(const r of prev.rows){
 if(r.id==='v59TrapLower')continue;
 const src=fs.readFileSync('/tmp/atlas0530/'+r.file);assert.equal(H(src),r.sourceSHA);let buf=src,map=null;
 if(r.id==='v58Serratus'){
  const n=src.readUInt32LE(80),bad=new Set(serr.zeroAreaFaceIndices);assert.equal(bad.size,2);assert.equal(serr.sourceSHA,r.sourceSHA);
  buf=Buffer.alloc(src.length-100);src.copy(buf,0,0,84);buf.writeUInt32LE(n-2,80);map=new Uint32Array(n-2);
  let j=0;for(let i=0;i<n;i++)if(!bad.has(i)){src.copy(buf,84+50*j,84+50*i,134+50*i);map[j++]=i;}
 }
 const a=exactRawMaterialSource(new Uint8Array(buf));assert(a.gate.sourceExact&&a.materialGate.topologyOK);
 const ids=map?Uint32Array.from(a.sourceFaceIds.map(i=>map[i])):a.sourceFaceIds;
 for(let i=0;i<ids.length;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)assert.equal(a.positions[3*a.faces[3*i+j]+k],src.readFloatLE(96+50*ids[i]+12*j+4*k));
 const F=Buffer.from(a.faces.buffer,a.faces.byteOffset,a.faces.byteLength),V=Buffer.from(a.positions.buffer,a.positions.byteOffset,a.positions.byteLength),I=Buffer.from(ids.buffer,ids.byteOffset,ids.byteLength);
 fs.writeFileSync(G+'/'+r.id+'.f64',V);fs.writeFileSync(G+'/'+r.id+'.u32',F);fs.writeFileSync(G+'/'+r.id+'.source.u32',I);
 const q={id:r.id,file:r.file,sourceSHA:r.sourceSHA,vertices:a.positions.length/3,faces:a.faces.length/3,positionSHA:H(V),faceSHA:H(F),sourceFaceIdSHA:H(I),sourceExact:true,closedOriented:true};
 out.push(q);fs.writeFileSync(G+'/muscles.json',JSON.stringify({scope:'Immutable raw material view exact coordinates and source identities; research only.',rows:out},null,2));console.log(r.id,q.vertices,q.faces);
}
