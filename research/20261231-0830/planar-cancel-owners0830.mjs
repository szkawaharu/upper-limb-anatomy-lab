import fs from 'node:fs';import assert from 'node:assert/strict';import crypto from 'node:crypto';
const O='work0830/results',P='/tmp/gh-composite-stock0830/reference',S=.00555,H=b=>crypto.createHash('sha256').update(b).digest('hex'),arr=JSON.parse(fs.readFileSync(O+'/source-planar-cancel0830.json')).rows,rs=JSON.parse(fs.readFileSync(O+'/raw/receipt.json')).rows;
const out=[];
for(const k of [...new Set(arr.map(x=>x.muscle))]){
 const q=rs.find(x=>x.id===k),b=fs.readFileSync('/tmp/atlas0530/'+q.file),d=new DataView(b.buffer,b.byteOffset,b.byteLength),n=d.getUint32(80,true),lookup=new Map(),verts=[],counts=[],map=new Uint32Array(n*3),grid=S;
 for(let i=0;i<n;i++)for(let j=0;j<3;j++){
  const t=96+i*50+j*12,p=[-(d.getFloat32(t,true)+14)*S,1.70+(d.getFloat32(t+8,true)-1341)*S,(d.getFloat32(t+4,true)+72)*S+.08],key=p.map(x=>Math.round(x/grid)).join(',');let a=lookup.get(key);if(a===undefined){a=verts.length;lookup.set(key,a);verts.push(p);counts.push(1)}else{const n=++counts[a],v=verts[a];for(let l=0;l<3;l++)v[l]+=(p[l]-v[l])/n}map[i*3+j]=a
 }
 assert.equal(H(Buffer.from(Float32Array.from(verts.flat()).buffer)),H(fs.readFileSync(P+'/'+k+'-rest.bin')));const wt=fs.readFileSync(P+'/'+k+'-weights.bin'),w=new Float32Array(wt.buffer,wt.byteOffset,wt.length/4);const omit=new Set(arr.filter(x=>x.muscle===k).flatMap(x=>x.sourceFaceIDs));const used=new Set(),excluded=new Set();for(let i=0;i<n;i++)for(let j=0;j<3;j++)(omit.has(i)?excluded:used).add(map[i*3+j]);
 const row={muscle:k,excludedSourceFaces:[...omit],coarseGroups:[...excluded].map(i=>({id:i,weight:w[i],alsoInRetainedSourceFace:used.has(i)})),isolatedOwnerPins:[...excluded].filter(i=>!used.has(i)&&(w[i]===0||w[i]===1)),restHashExact:true};out.push(row);console.log(k,JSON.stringify(row));
}
fs.writeFileSync(O+'/planar-cancel-owners0830.json',JSON.stringify({scope:'Source virtual coarse attachment group provenance for exact zero-thickness sheets; no original pin deleted or reassigned.',rows:out,releaseReady:false},null,2))
