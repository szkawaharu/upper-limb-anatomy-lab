// Compare real browser bone transforms against the released reference asset.
// No experimental shoulder field injection; no renderer substitution.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
import {createLevatorPoseGate} from '../engine/levator-pose-gate.mjs';
const path=process.env.QA_ASSET,output=process.env.QA_OUTPUT;
assert(path&&output);
const m=JSON.parse(readFileSync(join(path,'manifest.json'),'utf8'));
const src=JSON.parse(readFileSync(join(output,'levator-solid-frames.json'),'utf8'));
assert.equal(src.productAccepted,false);
assert.equal(src.side,'right');
assert.equal(m.frameIndices.length,161);
assert.equal(src.frames.length,161);
assert.deepEqual(m.frameIndices,Array.from({length:161},(_,i)=>i));
const gate=createLevatorPoseGate(m);
const rows=[];
const distance=(a,b)=>Math.hypot(...a.map((x,i)=>x-b[i]));
for(let i=0;i<161;i++){
 const f=src.frames[i],ref=m.boneFrames[i];
 assert.equal(f.index,i);assert.equal(f.elev,i*.375);assert.equal(f.neck,f.elev);assert.equal(f.plane,40);
 assert.equal(f.backend,'validated-field','Normal production backend required');
 const pose={...f,side:'right',optIn:true};
 const result=gate(pose);
 // A reference containing a different shoulder backend must never be accepted.
 if(ref.backend!==f.backend)assert.equal(result.ok,false);
 for(const bad of [{...pose,optIn:false},{...pose,side:'left'},{...pose,neck:f.neck+.125},{...pose,plane:41},{...pose,elev:f.elev+.01}]){
   assert.equal(gate(bad).ok,false);
 }
 const boneDifferences=Object.fromEntries(Object.keys(ref.bones).map(k=>{
  const a=f.bones[k],b=ref.bones[k];
  assert.ok([...a.q,...a.p,...a.rest].every(Number.isFinite));
  return [k,{positionMm:distance(a.p,b.p)/m.scale,restMm:distance(a.rest,b.rest)/m.scale,quaternionChord:Math.min(distance(a.q,b.q),distance(a.q,b.q.map(x=>-x)))}];
 }));
 rows.push({index:i,angleDeg:f.elev,referenceBackend:ref.backend,productBackend:f.backend,result,boneDifferences});
}
const accepted=rows.filter(x=>x.result.ok),rejected=rows.filter(x=>!x.result.ok);
const reasons={};for(const row of rejected)reasons[row.result.reason]=(reasons[row.result.reason]||0)+1;
const report={actualBrowserPoseTested:true,productRendererSubstituted:false,productAccepted:false,frames:rows.length,accepted:accepted.length,rejected:rejected.length,acceptedAngles:accepted.map(x=>x.angleDeg),rejectionReasons:reasons,manifestSHA256:createHash('sha256').update(readFileSync(join(path,'manifest.json'))).digest('hex'),sourceHashes:src.sourceHashes,rows};
writeFileSync(join(output,'product-pose-compatibility.json'),JSON.stringify(report,null,2)+'\n');
console.log('LEVATOR_PRODUCT_POSE_COMPATIBILITY_REPORT '+JSON.stringify({...report,rows:undefined,sourceHashes:undefined}));
