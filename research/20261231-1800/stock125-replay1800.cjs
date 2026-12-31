// Original stock source binding and CPU pose computation, exact same
// source manifest. Add measured solver rig 125 as diagnostic only,
// verify original anchor 0. Separate directory avoids concurrent writes.
const fs=require('fs'),assert=require('assert');
let s=fs.readFileSync('research/20261231-1000/stock-broad1000.cjs','utf8');
const start="const allRig=Object.fromEntries(archived.poses.map(p=>[String(p.angle),p.meta.bones]));const selected=[0,30,60,90,135,171];const rig=Object.fromEntries(selected.map(x=>[String(x),allRig[String(x)]]));assert(selected.every(x=>rig[String(x)])&&selected.every(x=>expectedMap.has(x)));";
const next="const allRig=Object.fromEntries(archived.poses.map(p=>[String(p.angle),p.meta.bones]));const probe=JSON.parse(fs.readFileSync('../grid1500/rig-dense-current1500.json')).rows.find(x=>x.angle===125);assert(probe);allRig[125]=probe.bones;const selected=[0,125];const rig=Object.fromEntries(selected.map(x=>[String(x),allRig[String(x)]]));assert(selected.every(x=>rig[String(x)]));";
assert(s.includes(start));s=s.replace(start,next).replaceAll('/tmp/stock-component1000','/tmp/stock-component125-1800');new Function('require',s)(require);
