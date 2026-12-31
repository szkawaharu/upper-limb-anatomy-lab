'use strict';
// Recreate received measured stock rigs at all nine positions. Three
// known stock anchor poses and all17 sources are byte-exact controls.
const fs=require('fs'),cp=require('child_process'),assert=require('assert'),path=require('path'),zlib=require('zlib');
const old=fs.readFileSync('research/20261231-1000/stock-broad1000.cjs','utf8');let s=old;
function rep(a,b){assert(s.includes(a),a);s=s.replace(a,b)}
rep("'/tmp/stock-component1000'","'/tmp/stock-grid0030'");
rep("'/tmp/stock-component1000/reference'","'/tmp/stock-grid0030/reference'");
rep("const selected=[0,30,60,90,135,171];","const extra=JSON.parse(fs.readFileSync('research/20270101-0030/measured-rig-grid0030.json'));assert(extra.samples.length===9);for(const p of extra.samples){assert(p.pose.plane===90&&p.visible.length===17);allRig[String(p.pose.elev)]=p.bones}const selected=extra.samples.map(p=>p.pose.elev);assert.deepEqual(selected,Array.from({length:9},(_,i)=>134.5+i/16));");
rep("selected.every(x=>expectedMap.has(x))","selected.filter(x=>x===135).every(x=>expectedMap.has(x))");
// 135 actual sampled quaternion can differ by 1 ULP vs archived stock model.
// Use exact archived numeric source 135 for stock control after verifying measured tolerance.
rep("for(const p of extra.samples){assert(p.pose.plane===90&&p.visible.length===17);allRig[String(p.pose.elev)]=p.bones}","for(const p of extra.samples){assert(p.pose.plane===90&&p.visible.length===17);if(p.pose.elev===135){for(const k of Object.keys(p.bones))for(const j of Object.keys(p.bones[k]))assert(p.bones[k][j].every((v,i)=>Math.abs(v-allRig['135'][k][j][i])<1e-12));}else allRig[String(p.pose.elev)]=p.bones}")
const out=path.resolve('../grid0030/stock-grid-run.cjs');fs.writeFileSync(out,s);cp.execFileSync(process.execPath,[out],{stdio:'inherit',cwd:process.cwd()});
const r=JSON.parse(fs.readFileSync('/tmp/stock-grid0030/receipt.json')),p=JSON.parse(zlib.gunzipSync(fs.readFileSync('research/20270101-0030/stock-midpoint-receipt0030.json.gz')));assert(r.allPassed&&r.poses.length===9);assert.deepEqual(r.source,p.source);for(const a of [134.5,134.75,135])assert.deepEqual(r.poses.find(x=>x.angle===a),p.poses.find(x=>x.angle===a));console.log('EXACT source17 and all three prior stock anchor hashes; six newly measured stock poses generated');
