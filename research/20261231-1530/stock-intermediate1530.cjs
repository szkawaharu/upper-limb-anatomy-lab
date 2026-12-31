// Same existing source binding and CPU deformation, original known anchor
// hashes preserved. Additional poses sourced from actual WebKit receipt;
// not a fresh native stock buffer capture.
const fs=require('fs'),vm=require('vm'),assert=require('assert');
let s=fs.readFileSync('research/20261231-1000/stock-broad1000.cjs','utf8');
const start="const allRig=Object.fromEntries(archived.poses.map(p=>[String(p.angle),p.meta.bones]));const selected=[0,30,60,90,135,171];const rig=Object.fromEntries(selected.map(x=>[String(x),allRig[String(x)]]));assert(selected.every(x=>rig[String(x)])&&selected.every(x=>expectedMap.has(x)));";
const next="const allRig=Object.fromEntries(archived.poses.map(p=>[String(p.angle),p.meta.bones]));const actualReceipt=JSON.parse(fs.readFileSync('../grid1500/intermediate-actual/receipt.json'));assert(actualReceipt.complete&&!actualReceipt.errors.length);for(const x of actualReceipt.frames){if(!allRig[x.angle])allRig[x.angle]=x.bones;else if(!expectedMap.has(x.angle))assert.deepEqual(allRig[x.angle],x.bones)}const selected=[0,30,45,60,75,90,105,130,132,135,171];const rig=Object.fromEntries(selected.map(x=>[String(x),allRig[String(x)]]));assert(selected.every(x=>rig[String(x)]));";
assert(s.includes(start));s=s.replace(start,next);
new Function('require',s)(require);
