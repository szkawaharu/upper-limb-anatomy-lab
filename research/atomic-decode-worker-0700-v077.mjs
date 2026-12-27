import {decodeAtomicShard} from './atomic-shard-decoder-0700-v077.mjs';
async function handle(x,send){
 const {id,bytes,row,N}=x;try{const d=await decodeAtomicShard(bytes,row,N);send({id,ok:true,...d},[d.buffer])}catch(e){send({id,ok:false,error:String(e)},[])}
}
// The same decoder works in browser module Worker or Node worker_threads.
// No remote service, no additional data exposure.
if(typeof self!=='undefined'&&typeof self.postMessage==='function')self.onmessage=e=>handle(e.data,(x,t)=>self.postMessage(x,t));
else{const {parentPort}=await import('node:worker_threads');parentPort.on('message',x=>handle(x,(v,t)=>parentPort.postMessage(v,t)))}
