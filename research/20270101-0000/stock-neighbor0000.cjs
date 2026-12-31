'use strict';
// Replay a measured neighboring rig using the unchanged stock deformation
// source. The 135° known pose is an exact hash control. No new release claim.
const fs=require('fs'),cp=require('child_process'),assert=require('assert'),path=require('path');
const old=fs.readFileSync('research/20261231-1000/stock-broad1000.cjs','utf8');let s=old;
function rep(a,b){assert(s.includes(a),a);s=s.replace(a,b)}
rep("'/tmp/stock-component1000'","'/tmp/stock-neighbor0000'");
rep("'/tmp/stock-component1000/reference'","'/tmp/stock-neighbor0000/reference'");
rep("const selected=[0,30,60,90,135,171];","const extra=JSON.parse(fs.readFileSync('research/20270101-0000/neighbor-rig0000.json'));assert(extra.pose.elev===134.5&&extra.pose.plane===90);allRig['134.5']=extra.boneRig;const selected=[134.5,135];");
rep("selected.every(x=>expectedMap.has(x))","selected.filter(x=>x!==134.5).every(x=>expectedMap.has(x))");
fs.mkdirSync('../grid0000',{recursive:true});const out=path.resolve('../grid0000/stock-neighbor-run.cjs');fs.writeFileSync(out,s);cp.execFileSync(process.execPath,[out],{stdio:'inherit',cwd:process.cwd()});
