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
const rows=[];for(const p of [57,90])for(let k=0;k<=2880;k++)rows.push(get(k/32,p));

for(const f of ['recovery1300/work/1300-rig-plane90-dense.json','recovery1400/work/1400-rig-plane90-dense.json','recovery1430/work/1430-rig-plane90-dense.json','recovery1500/work/1500-rig-plane90-dense.json']){
 const old=JSON.parse(fs.readFileSync(f)); const map=new Map(rows.map(x=>[x.plane+':'+x.elev,x]));for(const r of old.rows) assert.deepStrictEqual(map.get(r.plane+':'+r.elev),r);console.log('exact archived rig rows',f,old.rows.length)
}
const source=JSON.parse(fs.readFileSync('user-review-1222/0730/2100-native-p57-55-90-exact-rig.json'));const M=new Map(rows.map(x=>[x.plane+':'+x.elev,x]));for(const r of source.rows)assert.deepStrictEqual(M.get(r.plane+':'+r.elev),r);console.log('exact source high rows',source.rows.length);
fs.writeFileSync('rig090_0500.json',JSON.stringify({scope:'Pinned validated-field reconstruction with matched archive rows',rows},null,2));
