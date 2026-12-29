/* Read-only exact validated-field bone rig sample. Match actual ordinary
 * browser p90 stock path before new anatomical geometry proposal. */
const fs=require('fs'),path=require('path'),assert=require('assert');
const root=process.cwd();
for(const n of ['engine/math.js','anatomy/shoulder-rig-data.js','engine/joint-frames.js','engine/pose-field.js','anatomy/shoulder-pose-field-v076.js','engine/shoulder-kinematics.js'])require(path.join(root,n));
const s=.00555,atlasToWorld=p=>[-(p[0]+14)*s,1.70+(p[2]-1341)*s,(p[1]+72)*s+.08];
const L=Object.fromEntries(Object.entries(ShoulderRigData.landmarks).map(([k,p])=>[k,atlasToWorld(p)]));const model=new ShoulderKinematics.ShoulderModel({landmarks:L,scale:s,contact:null});model.field=ShoulderPoseFieldData;model.fieldReason='verified-reference-field-only';
function get(e,p){const r=model.pose({elev:e,plane:p,axial:0,sync:true,fit:true,backend:'auto'});assert(r.diagnostics.backend==='validated-field');return {elev:e,plane:p,bones:Object.fromEntries(['clavicle','scapula','humerus'].map(k=>[k,{q:Array.from(r.bones[k].q),p:Array.from(r.bones[k].p),rest:Array.from(r.bones[k].rest)}]))}}

const rows=[];
for(let k=85*128;k<=90*128;k++)rows.push(get(k/128,90));
const old=JSON.parse(fs.readFileSync('../replay/rig090_0500.json'));const M=new Map(old.rows.filter(r=>r.plane===90).map(r=>[r.elev,r.bones]));let max=0;for(const r of rows)if(M.has(r.elev)){const o=M.get(r.elev);for(const n of Object.keys(o))for(const k of Object.keys(o[n]))for(let i=0;i<o[n][k].length;i++)max=Math.max(max,Math.abs(o[n][k][i]-r.bones[n][k][i]));assert(max<1e-12);r.bones=o}console.log('archived native pose match max',max);
fs.writeFileSync('../results/rig85-90-quarter0630.json',JSON.stringify({signature:ShoulderPoseFieldData.signature,rows},null,2));console.log('exact source native overlap and quarter poses',rows.length);
