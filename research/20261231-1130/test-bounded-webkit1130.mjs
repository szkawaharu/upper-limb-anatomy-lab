import fs from 'node:fs';import os from 'node:os';import path from 'node:path';import {spawnSync} from 'node:child_process';import assert from 'node:assert/strict';
const dir=fs.mkdtempSync(path.join(os.tmpdir(),'v077-render-watchdog-'));
try{
 const tests=[
  {name:'partial',source:"import fs from 'node:fs';fs.writeFileSync(process.env.QA_OUT+'/receipt.json',JSON.stringify({partial:true}));setInterval(()=>{},1000);",code:124,state:'timeout',receipt:true},
  {name:'success',source:"import fs from 'node:fs';fs.writeFileSync(process.env.QA_OUT+'/receipt.json',JSON.stringify({complete:true}));",code:0,state:'renderer-exited-zero',receipt:true},
  {name:'before-receipt',source:'setInterval(()=>{},1000);',code:124,state:'timeout',receipt:false}
 ];
 for(const t of tests){
  const script=path.join(dir,t.name+'.mjs'),out=path.join(dir,t.name);fs.writeFileSync(script,t.source);
  const result=spawnSync(process.execPath,['research/20261231-1130/bounded-webkit1130.mjs',script],{timeout:8000,env:{...process.env,QA_OUT:out,QA_WATCHDOG_BOOT_MS:1000,QA_WATCHDOG_FRAME_MS:250,QA_WATCHDOG_POLL_MS:25},encoding:'utf8'});
  assert.equal(result.status,t.code,result.stderr);const q=JSON.parse(fs.readFileSync(path.join(out,'watchdog.json')));assert.equal(q.state,t.state);assert.equal(q.receivedReceipt,t.receipt);assert.equal(fs.existsSync(path.join(out,'receipt.json')),t.receipt);
  console.log('PASS',t.name,q.state,q.receivedReceipt);
 }
}finally{fs.rmSync(dir,{recursive:true,force:true})}
