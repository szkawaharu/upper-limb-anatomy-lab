'use strict';
// Replay measured 134.5, 134.75 and 135 bone rigs using unchanged stock source.
// Both existing endpoint stock receipts are byte controls; no deployment.
const fs=require('fs'),cp=require('child_process'),assert=require('assert'),path=require('path'),zlib=require('zlib');
const old=fs.readFileSync('research/20261231-1000/stock-broad1000.cjs','utf8');let s=old;
function rep(a,b){assert(s.includes(a),a);s=s.replace(a,b)}
rep("'/tmp/stock-component1000'","'/tmp/stock-midpoint0030'");
rep("'/tmp/stock-component1000/reference'","'/tmp/stock-midpoint0030/reference'");
rep("const selected=[0,30,60,90,135,171];","const extra=JSON.parse(fs.readFileSync('research/20270101-0000/neighbor-rig0000.json'));const mid=JSON.parse(fs.readFileSync('research/20270101-0000/neighbor-rig134p75-0000.json'));assert(extra.pose.elev===134.5&&mid.pose.elev===134.75&&extra.pose.plane===90&&mid.pose.plane===90);allRig['134.5']=extra.boneRig;allRig['134.75']=mid.boneRig;const selected=[134.5,134.75,135];");
rep("selected.every(x=>expectedMap.has(x))","selected.filter(x=>x===135).every(x=>expectedMap.has(x))");
fs.mkdirSync('../grid0030',{recursive:true});const out=path.resolve('../grid0030/stock-midpoint-run.cjs');fs.writeFileSync(out,s);cp.execFileSync(process.execPath,[out],{stdio:'inherit',cwd:process.cwd()});
const r=JSON.parse(fs.readFileSync('/tmp/stock-midpoint0030/receipt.json')),prior=JSON.parse(zlib.gunzipSync(fs.readFileSync('research/20270101-0000/stock-neighbor-receipt0000.json.gz')));assert(r.allPassed&&r.source.length===17&&r.poses.length===3);assert.deepEqual(r.source,prior.source);for(const a of [134.5,135])assert.deepEqual(r.poses.find(x=>x.angle===a),prior.poses.find(x=>x.angle===a));console.log('EXACT both prior endpoints, same source 17, new measured134.75 stock replay independently generated');
