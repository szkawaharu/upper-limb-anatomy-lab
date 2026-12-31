/* Numerical evaluation of the original shoulder pose solver for the
same plane90 right-arm axis as the six recorded actual WebKit poses.
This is not an actual browser gesture or physical device test. */
import fs from 'node:fs';import assert from 'node:assert/strict';import zlib from 'node:zlib';import crypto from 'node:crypto';
for(const p of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','anatomy/thorax-contact-data-v076.js','engine/convex-contact.js','engine/shoulder-kinematics.js'])await import('../../'+p);
const f=fs.readFileSync('tests/fixtures/shoulder-v076-field-calibration.json'),fixture=JSON.parse(f),model=new ShoulderKinematics.ShoulderModel(fixture),source=JSON.parse(zlib.gunzipSync(fs.readFileSync('research/20261231-0330/stock-broad-receipt0330.json.gz'))),rows=[],checks=[];
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),norm=(p,q)=>Math.hypot(...p.map((x,i)=>x-q[i])),qd=(p,q)=>Math.min(norm(p,q),norm(p,q.map(x=>-x)));
for(let i=0;i<=1368;i++){
 const a=i*.125,p=model.pose({elev:a,plane:90,axial:0});rows.push({angle:a,bones:p.bones});
 const old=source.poses.find(x=>x.angle===a);if(old){
  const q=old.meta.bones,ck={angle:a,bones:{}};
  for(const k of Object.keys(q)){
   const v=p.bones[k],t=q[k],d={q:qd(v.q,t.q),p:norm(v.p,t.p),rest:norm(v.rest,t.rest)};assert(Math.max(...Object.values(d))<2e-12,[k,a,d]);ck.bones[k]=d;
  }
  checks.push(ck);
 }
}
assert(checks.length===6);
const out={scope:'Current original pose solver dense sampled plane90; six measured WebKit anchors independently near machine precision. Not native actual continuous render.',fixtureSHA:H(f),sourceReceiptSHA:H(fs.readFileSync('research/20261231-0330/stock-broad-receipt0330.json.gz')),plane:90,step:.125,anchorChecks:checks,rows,releaseReady:false};
fs.writeFileSync('../grid1500/rig-dense-eighth1500.json',JSON.stringify(out));console.log('rig',rows.length,'anchor max',Math.max(...checks.flatMap(x=>Object.values(x.bones).flatMap(v=>Object.values(v)))));
