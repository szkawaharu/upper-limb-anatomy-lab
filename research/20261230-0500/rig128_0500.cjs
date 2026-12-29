/* Read-only exact validated-field bone rig sample. Match actual ordinary
 * browser p90 stock path before new anatomical geometry proposal. */
const fs=require('fs'),path=require('path'),assert=require('assert');
const root=path.resolve('user-review-1222/2300/v7-code-fixture/dist');
for(const n of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','engine/shoulder-kinematics.js'])require(path.join(root,n));
const s=.00555,atlasToWorld=p=>[-(p[0]+14)*s,1.70+(p[2]-1341)*s,(p[1]+72)*s+.08];
const L=Object.fromEntries(Object.entries(ShoulderRigData.landmarks).map(([k,p])=>[k,atlasToWorld(p)]));const model=new ShoulderKinematics.ShoulderModel({landmarks:L,scale:s,contact:null});model.field=ShoulderPoseFieldData;model.fieldReason='verified-reference-field-only';
function get(e,p){const r=model.pose({elev:e,plane:p,axial:0,sync:true,fit:true,backend:'auto'});assert(r.diagnostics.backend==='validated-field');return {elev:e,plane:p,bones:Object.fromEntries(['clavicle','scapula','humerus'].map(k=>[k,{q:Array.from(r.bones[k].q),p:Array.from(r.bones[k].p),rest:Array.from(r.bones[k].rest)}]))}}
const rec=JSON.parse(fs.readFileSync('recovery1200/work/dynamic-two-frame/progress.json'));const actual=rec.gestures[0].drawn.filter(x=>x.plane===90);assert(actual.length>=4);let maxQ=0,maxP=0,maxRest=0;for(const row of actual){let r=get(row.angle,90);for(const [k,b] of Object.entries(r.bones)){const a=row.snapshot.bones[k];maxQ=Math.max(maxQ,Math.min(Math.hypot(...a.q.map((x,i)=>x-b.q[i])),Math.hypot(...a.q.map((x,i)=>x+b.q[i]))));maxP=Math.max(maxP,Math.hypot(...a.p.map((x,i)=>x-b.p[i])));maxRest=Math.max(maxRest,Math.hypot(...a.rest.map((x,i)=>x-b.rest[i])))}}
console.log('actual plane90 match',actual.length,maxQ,maxP,maxRest);assert(maxQ<1e-12&&maxP<1e-12&&maxRest<1e-12);

const rows=[];for(let k=87*128;k<=90*128;k++)rows.push(get(k/128,90));
const old=JSON.parse(fs.readFileSync('rig090_0500.json')).rows.filter(r=>r.plane===90&&r.elev>=87);const map=new Map(rows.map(r=>[r.elev,r]));for(const r of old)assert.deepStrictEqual(map.get(r.elev),r);console.log('high native 1/128 rig exact historical knots',old.length);
fs.writeFileSync('rig87-90-128_0500.json',JSON.stringify({rows},null,2));
