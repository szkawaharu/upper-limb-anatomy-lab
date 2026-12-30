import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
import {exactRawMaterialSource} from '../work0330/repo/research/exact-raw-material-source-v077.mjs';
const ROOT='work0330/repo',OUT='work0830/results/source-components',S=.00555;fs.mkdirSync(OUT,{recursive:true});const H=b=>crypto.createHash('sha256').update(b).digest('hex'),B=a=>Buffer.from(a.buffer,a.byteOffset,a.byteLength);
const atlas=JSON.parse(fs.readFileSync('work0330/atlas.log','utf8').split('V077_PINNED_ATLAS_PREFETCH ').at(-1)).verified;
const html=fs.readFileSync(ROOT+'/index.html','utf8'),specs=[...html.matchAll(/\{id:'(v\d+\w+)',file:'([^']+)',bytes:(\d+),a:'([^']+)',b:'([^']+)'/g)].map(m=>({id:m[1],file:m[2],bytes:+m[3],a:m[4],b:m[5]}));
const out=[];
for(const spec of specs){
 const data=fs.readFileSync('/tmp/atlas0530/'+spec.file),row={...spec}; assert.equal(data.length,spec.bytes); assert.equal(H(data),atlas.find(x=>x.file===spec.file||x.id+'.stl'===spec.file)?.sha256);
 const d=new DataView(data.buffer,data.byteOffset,data.byteLength),count=d.getUint32(80,true),world=p=>[-(p[0]+14)*S,1.70+(p[2]-1341)*S,(p[1]+72)*S+.08],grid=S*(['v58Serratus','v59Lat'].includes(spec.id)?1.5:1),lookup=new Map(),vertices=[],faces=[],counts=[],seen=new Map(),parentFaces=new Int32Array(count).fill(-1);
 for(let i=0;i<count;i++){const tri=[];for(let j=0;j<3;j++){const k=96+i*50+j*12,p=world([d.getFloat32(k,true),d.getFloat32(k+4,true),d.getFloat32(k+8,true)]),key=p.map(x=>Math.round(x/grid)).join(',');let n=lookup.get(key);if(n===undefined){n=vertices.length;lookup.set(key,n);vertices.push(p);counts.push(1)}else{const c=++counts[n],v=vertices[n];for(let a=0;a<3;a++)v[a]+=(p[a]-v[a])/c}tri.push(n)}
  if(new Set(tri).size!==3)continue;const key=tri.slice().sort((a,b)=>a-b).join(',');if(!seen.has(key)){seen.set(key,faces.length/3);faces.push(...tri)}parentFaces[i]=seen.get(key);
 }
 const stockV=Float32Array.from(vertices.flat()),stockF=Uint32Array.from(faces),ref='/tmp/gh-composite-stock0830/reference/'+spec.id;
 assert.equal(H(B(stockV)),H(fs.readFileSync(ref+'-rest.bin')));assert.equal(H(B(stockF)),H(fs.readFileSync(ref+'-faces.bin')));
 row.rawFaces=count;row.coarseVertices=vertices.length;row.coarseFaces=faces.length/3;row.collapsedRawFaces=parentFaces.filter(x=>x===-1).length;row.duplicateRawFaces=count-row.collapsedRawFaces-row.coarseFaces;
 try{
  const exact=exactRawMaterialSource(new Uint8Array(data)),V=exact.positions,F=exact.faces,rawWorld=Float64Array.from(Array.from({length:V.length/3},(_,i)=>world(V.subarray(3*i,3*i+3))).flat()),parent=Uint32Array.from({length:V.length/3},(_,i)=>{const p=rawWorld.subarray(3*i,3*i+3);const n=lookup.get(Array.from(p,x=>Math.round(x/grid)).join(','));assert(n!==undefined);return n});
  const sf=exact.sourceFaceIds,faceP=Int32Array.from(sf,i=>parentFaces[i]),cornerCount=new Uint32Array(parent.length),stockMean=Array.from({length:vertices.length},()=>[0,0,0]),stockCounts=new Uint32Array(vertices.length);
  // Material face corner multiplicity reproduces coarse source arithmetic,
  // except source zero-volume cancelling pairs, which remain in raw archive.
  for(const j of F){cornerCount[j]++;stockCounts[parent[j]]++;for(let a=0;a<3;a++)stockMean[parent[j]][a]+=rawWorld[3*j+a]}
  let maxError=0,unsupported=0;for(let i=0;i<vertices.length;i++){if(!stockCounts[i]){unsupported++;continue}for(let a=0;a<3;a++)maxError=Math.max(maxError,Math.abs(stockMean[i][a]/stockCounts[i]-vertices[i][a])/S)}
  row.exactVertices=V.length/3;row.exactFaces=F.length/3;row.omittedPairs=exact.omittedPairs.length;row.sourceEdgeTwo=exact.sourceEdgeTwo;row.sourceEdgeFour=exact.sourceEdgeFour;row.derivedMeanErrorMm=maxError;row.unsupportedCoarseGroups=unsupported;row.materialOK=exact.materialGate.topologyOK;row.sourceExact=exact.gate.sourceExact;row.materialReady=exact.materialGate.materialReady;row.components=exact.materialGate.components;
  // Each source pair of cancelling triangles remains documented, not silently filled.
  if(false){
   const p=OUT+'/'+spec.id;for(const [n,a] of Object.entries({rest64:rawWorld,faces:F,parent,faceP,cornerCount,sourceFaceIds:sf,sourceVertexIds:exact.sourceVertexIds,coarse64:Float64Array.from(vertices.flat()),coarseFaceParents:parentFaces}))fs.writeFileSync(p+'-'+n+'.bin',B(a));fs.writeFileSync(p+'-omitted.json',JSON.stringify(exact.omittedPairs));
  }
 }catch(e){row.error=String(e)}
 out.push(row);console.log(JSON.stringify(row));fs.writeFileSync(OUT+'/receipt.json',JSON.stringify({scope:'Source exact topology research; source triangles unchanged, only documented cancelling pairs omitted from material view. Coarse mapping exact stock buffers; no release.',rows:out},null,2));
}
