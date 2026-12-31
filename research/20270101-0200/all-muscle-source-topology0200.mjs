/** Immutable atlas source and exact coarse stock topology comparison for
 * all 17 visible deep/surface muscle IDs. Research-only audit; no changes
 * to rendered surfaces, attachment ownership, or user model. */
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
import {exactRawMaterialSource} from '../exact-raw-material-source-v077.mjs';
const G='../grid0200',stock='/tmp/stock-midpoint0030',H=b=>crypto.createHash('sha256').update(b).digest('hex');
const r=JSON.parse(fs.readFileSync(stock+'/receipt.json'));assert(r.allPassed);const atlas=JSON.parse(fs.readFileSync('research/20261231-0330/atlas-receipt0330.json')).verified;
const html=fs.readFileSync('index.html','utf8'),specs=[...html.matchAll(/\{id:'(v\d+\w+)',file:'([^']+)',bytes:(\d+),a:'([^']+)',b:'([^']+)'/g)].map(m=>({id:m[1],file:m[2],bytes:+m[3],a:m[4],b:m[5]}));
function topo(F){const e=new Map();for(let i=0;i<F.length;i+=3)for(let j=0;j<3;j++){const a=F[i+j],b=F[i+(j+1)%3],k=a<b?a+':'+b:b+':'+a;let x=e.get(k);if(!x)e.set(k,x=[0,0]);x[0]++;x[1]+=a<b?1:-1}const c={};let imb=0;for(const [n,b]of e.values()){c[n]=(c[n]||0)+1;if(b!==0)imb++}return{edgeIncidence:c,directedImbalances:imb,closedOriented:imb===0&&Object.keys(c).length===1&&c[2]>0}}
const rows=[];
for(const s of r.source){
 const p=specs.find(x=>x.id===s.id);assert(p);
 const b=fs.readFileSync('/tmp/atlas0530/'+p.file);assert.equal(b.length,p.bytes);assert.equal(H(b),atlas.find(x=>x.id+'.stl'===p.file).sha256);
 const fb=fs.readFileSync(stock+'/reference/'+s.files.faces.name);assert.equal(H(fb),s.files.faces.sha);const F=new Uint32Array(fb.buffer,fb.byteOffset,fb.length/4);
 const q={id:s.id,file:p.file,rawSTLFaces:b.readUInt32LE(80),coarseVertices:s.vertices,coarseFaces:F.length/3,coarseTopology:topo(F),sourceSHA:H(b),coarseFacesSHA:H(fb)};
 try{const raw=exactRawMaterialSource(new Uint8Array(b));q.raw={vertices:raw.positions.length/3,faces:raw.faces.length/3,sourceEdgeTwo:raw.sourceEdgeTwo,sourceEdgeFour:raw.sourceEdgeFour,omittedPairs:raw.omittedPairs.length,sourceExact:raw.gate.sourceExact,materialOK:raw.materialGate.topologyOK,rawTopology:topo(raw.faces),retainedSourceFacesSHA:H(Buffer.from(raw.faces.buffer,raw.faces.byteOffset,raw.faces.byteLength))}}catch(e){q.rawError=String(e)}
 rows.push(q);console.log(s.id,q.coarseTopology.closedOriented,q.raw?.rawTopology.closedOriented,q.rawError||'');fs.writeFileSync(G+'/all-muscle-source-topology0200.json',JSON.stringify({scope:'Immutable source exact material vs coarse stock topology, no anatomical or release claim.',rows,releaseReady:false},null,2))
}
