// Research-only CI wrapper. Preserve partial renderer receipts if a browser
// hangs: timeout is explicit failure, never a pass or real-device claim.
import fs from 'node:fs';
import path from 'node:path';
import {spawn} from 'node:child_process';
import assert from 'node:assert/strict';
const script=process.argv[2]||'research/20261231-1030/actual-component90-1030.mjs';
const out=path.resolve(process.env.QA_OUT||'test-results/v077-bounded-webkit1130');
fs.mkdirSync(out,{recursive:true});
const receipt=path.join(out,'receipt.json'),report=path.join(out,'watchdog.json');
const boot=Number(process.env.QA_WATCHDOG_BOOT_MS||300000),frame=Number(process.env.QA_WATCHDOG_FRAME_MS||180000),poll=Number(process.env.QA_WATCHDOG_POLL_MS||5000);
assert(boot>0&&frame>0&&poll>0&&poll<=Math.min(boot,frame));
const start=Date.now();let last=start,seen=false,mtime=null,timedOut=false,killer=null;
try{mtime=fs.statSync(receipt).mtimeMs}catch(e){if(e.code!=='ENOENT')throw e}
const child=spawn(process.execPath,[script,...process.argv.slice(3)],{env:{...process.env,QA_OUT:out},cwd:process.cwd(),stdio:'inherit',detached:true});
function signal(s){if(!child.pid)return;try{process.kill(-child.pid,s)}catch(e){if(e.code!=='ESRCH')console.error(e.message)}}
function write(state,extra={}){
 const q={scope:'Renderer watchdog; partial receipts preserved on failure; no release or physical device claim.',state,script,elapsedMs:Date.now()-start,receivedReceipt:seen,bootTimeoutMs:boot,frameTimeoutMs:frame,...extra};
 fs.writeFileSync(report,JSON.stringify(q,null,2));
}
const check=setInterval(()=>{
 let m=null;try{m=fs.statSync(receipt).mtimeMs}catch(e){if(e.code!=='ENOENT')console.error(e.message)}
 if(m!==null&&m!==mtime){mtime=m;last=Date.now();seen=true}
 if(!timedOut&&Date.now()-last>(seen?frame:boot)){
  timedOut=true;write('timeout',{idleMs:Date.now()-last});console.error('RENDER WATCHDOG: no new receipt, ending browser process group; partial evidence only');signal('SIGTERM');
  killer=setTimeout(()=>signal('SIGKILL'),10000);killer.unref();
 }
},poll);
child.once('error',e=>{clearInterval(check);write('spawn-error',{error:String(e)});process.exitCode=1});
child.once('exit',(code,sig)=>{clearInterval(check);try{if(fs.statSync(receipt).mtimeMs!==mtime)seen=true}catch(e){if(e.code!=='ENOENT')console.error(e.message)};if(killer)clearTimeout(killer);if(timedOut)signal('SIGKILL');write(timedOut?'timeout':code===0?'renderer-exited-zero':'renderer-failed',{exitCode:code,signal:sig});process.exitCode=timedOut?124:code??1});
for(const s of ['SIGINT','SIGTERM'])process.once(s,()=>{timedOut=true;signal(s);write('interrupted',{signal:s});setTimeout(()=>signal('SIGKILL'),10000).unref()});
