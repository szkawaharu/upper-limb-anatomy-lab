/** Research only: two zero-area source records excluded in a derived
 * material view; original source bytes and exact nonzero triangles
 * immutable. No ownership or anatomical claim. */
import fs from 'node:fs';import assert from 'node:assert/strict';import crypto from 'node:crypto';
import {exactRawMaterialSource} from '../exact-raw-material-source-v077.mjs';
const G='../grid0200',H=b=>crypto.createHash('sha256').update(b).digest('hex');
const z=JSON.parse(fs.readFileSync(G+'/serratus-zero-face-audit0200.json'));
const src=fs.readFileSync('/tmp/atlas0530/FMA13398.stl');assert.equal(H(src),z.sourceSHA);
const N=src.readUInt32LE(80),bad=new Set(z.zeroAreaFaceIndices);assert.equal(N,z.rawFaces);assert.equal(bad.size,2);
const B=Buffer.alloc(84+50*(N-bad.size));src.copy(B,0,0,84);B.writeUInt32LE(N-bad.size,80);
const sourceFaceMap=new Uint32Array(N-bad.size);let j=0;
for(let i=0;i<N;i++)if(!bad.has(i)){src.copy(B,84+50*j,84+50*i,134+50*i);sourceFaceMap[j++]=i;}
const raw=exactRawMaterialSource(new Uint8Array(B));
const ids=Uint32Array.from(raw.sourceFaceIds.map(i=>sourceFaceMap[i]));
let verified=0;
for(let i=0;i<ids.length;i++){const k=ids[i];for(let j=0;j<3;j++){const v=raw.faces[3*i+j];for(let a=0;a<3;a++)assert.equal(raw.positions[3*v+a],src.readFloatLE(96+50*k+12*j+4*a));}verified++}
const e=new Map();for(let i=0;i<raw.faces.length;i+=3)for(let j=0;j<3;j++){const a=raw.faces[i+j],b=raw.faces[i+(j+1)%3],k=a<b?a+':'+b:b+':'+a;let x=e.get(k);if(!x)e.set(k,x=[0,0]);x[0]++;x[1]+=a<b?1:-1}
assert([...e.values()].every(x=>x[0]===2&&x[1]===0));
const r={scope:'Derived nonzero material view only; original STL unchanged; no attachment inference.',sourceSHA:z.sourceSHA,sourceFaces:N,excludedZeroAreaSourceFaceIds:[...bad],retainedTrianglesExact:verified,vertices:raw.positions.length/3,faces:raw.faces.length/3,omittedOppositePairs:raw.omittedPairs.map(x=>({sourceFaces:x.faceIds.map(i=>sourceFaceMap[i]),sourceVertexIds:x.sourceVertexIds})),sourceGate:raw.gate.sourceExact,materialGate:raw.materialGate.topologyOK,edgeCount:e.size,allEdgesTwoDirectedBalanced:true,retainedSourceFaceIdSHA:H(Buffer.from(ids.buffer)),materialPositionsSHA:H(Buffer.from(raw.positions.buffer)),materialFacesSHA:H(Buffer.from(raw.faces.buffer)),releaseReady:false};fs.writeFileSync(G+'/serratus-raw-diagnostic0200.json',JSON.stringify(r,null,2));console.log({...r,omittedOppositePairs:r.omittedOppositePairs.length});
