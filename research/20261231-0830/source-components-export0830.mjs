import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
import {exactRawMaterialSource} from '../work0330/repo/research/exact-raw-material-source-v077.mjs';
const O='work0830/results/component-mesh';fs.mkdirSync(O,{recursive:true});
const rs=JSON.parse(fs.readFileSync('work0830/results/source-components/receipt.json')).rows;
const ser=JSON.parse(fs.readFileSync('work0830/results/source-components/serratus-source0830.json'));rs.push({id:'v58Serratus',file:'FMA13398.stl',materialReady:ser.materialReady,components:ser.materialComponents});
const atlas=JSON.parse(fs.readFileSync('work0330/atlas.log','utf8').split('V077_PINNED_ATLAS_PREFETCH ').at(-1)).verified;const H=b=>crypto.createHash('sha256').update(b).digest('hex');
for(const s of rs.filter(x=>Array.isArray(x.components)&&!x.materialReady)){
 let b=fs.readFileSync('/tmp/atlas0530/'+s.file);assert.equal(H(b),atlas.find(x=>x.file===s.file||x.id+'.stl'===s.file)?.sha256);let keep=null;
 if(s.id==='v58Serratus'){
  keep=Array.from({length:b.readUInt32LE(80)},(_,i)=>i).filter(i=>i!==171010&&i!==171021);const head=Buffer.from(b.subarray(0,84));head.writeUInt32LE(keep.length,80);b=Buffer.concat([head,...keep.map(i=>b.subarray(84+i*50,84+(i+1)*50))]);
 }
 const r=exactRawMaterialSource(new Uint8Array(b));assert(r.materialGate.topologyOK&&!r.materialGate.materialReady);const f=r.faces,v=Float32Array.from(r.positions),ids=Uint32Array.from(r.sourceFaceIds,i=>keep?keep[i]:i);
 for(const [suffix,a]of Object.entries({positions:v,faces:f,sourceFaceIds:ids}))fs.writeFileSync(O+'/'+s.id+'-'+suffix+'.bin',Buffer.from(a.buffer,a.byteOffset,a.byteLength));
 console.log(s.id,r.materialGate.components.length);
}
