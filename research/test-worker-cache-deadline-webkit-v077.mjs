/** Research-only normal WebKit dedicated-worker cache resilience test.
 * Generated small known payload, not source anatomy or app operation timing. */
import {readFileSync} from "node:fs";
import {createServer} from "node:http";
import {createHash} from "node:crypto";
import {gzipSync} from "node:zlib";
import assert from "node:assert/strict";
import {webkit} from "playwright";
const old=readFileSync("research/exact-worker-packed-cache-pilot-v077.js","utf8"),patched=readFileSync("research/exact-worker-packed-cache-deadline-v077.js","utf8");
const raw=Buffer.alloc(32),encoded=Buffer.alloc(32),vals=[1,2,3,4,7,8,9,10],stride=4;
vals.forEach((v,i)=>{raw.writeUInt32LE(v,i*4);encoded.writeUInt32LE(i<stride?v:v^vals[i-stride],i*4)});
const packed=gzipSync(encoded),corrupt=Buffer.from(packed);corrupt[15]^=1;
const H=x=>createHash("sha256").update(x).digest("hex"),c={encoding:"xor-gzip",count:2,rawBytes:raw.length,bytes:packed.length,sha:H(packed),rawSHA:H(raw),file:"synthetic-known-exact-payload"};
const CACHE="lab-research-worker-packed-1300";
const prefix=(fault)=>fault==="none"?"":`const caches={open:async name=>{
 if(${JSON.stringify(fault)}==="open-hang")return new Promise(()=>{});
 if(${JSON.stringify(fault)}==="open")throw Error("forced cache open failure");
 const store=await self.caches.open(name);
 return {match:async url=>{
  if(${JSON.stringify(fault)}==="match-hang")return new Promise(()=>{});
  if(${JSON.stringify(fault)}==="read-hang")return {ok:true,arrayBuffer:()=>new Promise(()=>{})};
  if(${JSON.stringify(fault)}==="delete-hang")return new Response(new Uint8Array([0]));
  if(${JSON.stringify(fault)}==="match")throw Error("forced cache match failure");
  if(${JSON.stringify(fault)}==="read")return {ok:true,arrayBuffer:async()=>{throw Error("forced cached response read failure")}};
  if(${JSON.stringify(fault)}==="delete")return new Response(new Uint8Array([0]));
  return store.match(url);
 },delete:async url=>{if(${JSON.stringify(fault)}==="delete-hang")return new Promise(()=>{});if(${JSON.stringify(fault)}==="delete")throw Error("forced cache delete failure");return store.delete(url)},
 put:async(url,response)=>{if(${JSON.stringify(fault)}==="write-hang")return new Promise(()=>{});if(${JSON.stringify(fault)}==="write")throw Error("forced cache put failure");return store.put(url,response)}};
 }};\n`;
let requests=0;
const server=createServer((req,res)=>{const u=new URL(req.url,"http://127.0.0.1");
 if(u.pathname==="/"){res.setHeader("Content-Type","text/html");return res.end("<!doctype html><title>worker cache resilience</title>")}
 if(u.pathname==="/old.js"||u.pathname==="/patched.js"){res.setHeader("Content-Type","text/javascript");return res.end(prefix(u.searchParams.get("fault")||"none")+(u.pathname==="/old.js"?old:patched))}
 if(u.pathname.startsWith("/asset")){requests++;res.setHeader("Cache-Control","no-store");res.setHeader("Content-Type","application/octet-stream");
  if(u.pathname==="/asset-503"){res.statusCode=503;return res.end("unavailable")}
  if(u.pathname==="/asset-slow")return setTimeout(()=>res.end(packed),500);
  return res.end(u.pathname==="/asset-corrupt"?corrupt:packed);
 }
 res.statusCode=404;res.end();
});
await new Promise(r=>server.listen(0,"127.0.0.1",r));const base="http://127.0.0.1:"+server.address().port;
const browser=await webkit.launch({headless:true}),page=await browser.newPage();
try{
 await page.goto(base);
 assert(await page.evaluate(()=>!!window.caches&&isSecureContext&&!!crypto.subtle));
 const rows=[];
 async function run({kind="patched",fault="none",prime="none",asset="/asset",rawBad=false,cacheEnabled=true,cancel=false,expect,errorKind}){
  const url=base+asset;
  await page.evaluate(async({CACHE,url,prime,bytes})=>{await caches.delete(CACHE);if(prime!=="none"){const store=await caches.open(CACHE);await store.put(url,new Response(Uint8Array.from(bytes),{headers:{"Content-Type":"application/octet-stream"}}))}},{CACHE,url,prime,bytes:[...(prime==="bad"?corrupt:packed)]});
  const before=requests,started=performance.now();
  const out=await page.evaluate(({kind,fault,url,c,stride,cacheEnabled,cancel})=>new Promise((resolve,reject)=>{
   const worker=new Worker("/"+kind+".js?fault="+fault);const timer=setTimeout(()=>{worker.terminate();reject(Error("worker timeout"))},10000);
   worker.onerror=e=>{clearTimeout(timer);worker.terminate();reject(Error(e.message))};
   worker.onmessage=e=>{clearTimeout(timer);worker.terminate();const v=e.data;resolve({...v,raw:v.raw?[...new Uint8Array(v.raw)]:null})};
   worker.postMessage({id:17,c,url,stride,cacheEnabled});if(cancel)setTimeout(()=>worker.postMessage({id:17,cancel:true}),25);
  }),{kind,fault,url,c:rawBad?{...c,rawSHA:"0".repeat(64)}:c,stride,cacheEnabled,cancel});
  const net=requests-before;const result={kind,fault,prime,asset,rawBad,cacheEnabled,cancel,networkRequests:net,wallMs:performance.now()-started,exact:out.raw!==null&&H(Buffer.from(out.raw))===c.rawSHA,fromCache:out.fromCache??false,cacheFault:out.cacheFault??null,cacheInvalid:out.cacheInvalid??false,cancelled:out.cancelled??false,error:out.error??null};
  if(expect==="exact")assert(result.exact&&!result.error,JSON.stringify(result));
  if(expect==="error")assert(!result.exact&&result.error&&(!errorKind||result.error.includes(errorKind)),JSON.stringify(result));
  if(expect==="cancel")assert(result.cancelled&&!result.exact,JSON.stringify(result));
  if(expect==="exact"&&prime==="good"&&cacheEnabled&&fault==="none")assert(result.fromCache&&net===0);
  if(expect==="exact"&&fault!=="none"){const label=fault.endsWith("-hang")?(fault==="write-hang"?"write-timeout":"read-timeout"):(fault==="write"?"write":"read");assert(result.cacheFault===label&&net===1,JSON.stringify(result));if(fault.endsWith("-hang"))assert(result.wallMs<1500,JSON.stringify(result));}
  if(cancel&&fault==="open-hang")assert(result.wallMs<500&&net===0,JSON.stringify(result));
  if(expect==="exact"&&prime==="bad")assert(result.cacheInvalid&&net===1);
  rows.push(result);
 }
 await run({fault:"open-hang",expect:"exact"});await run({fault:"match-hang",expect:"exact"});await run({fault:"read-hang",expect:"exact"});await run({fault:"delete-hang",expect:"exact"});await run({fault:"write-hang",expect:"exact"});await run({fault:"open-hang",cancel:true,expect:"cancel"});
 await run({kind:"old",fault:"open",expect:"error",errorKind:"forced cache open"});
 for(const fault of ["open","match","read","delete","write"])await run({fault,expect:"exact"});
 await run({prime:"good",expect:"exact"});await run({prime:"bad",expect:"exact"});
 await run({cacheEnabled:false,prime:"good",expect:"exact"});
 await run({fault:"open",asset:"/asset-corrupt",expect:"error",errorKind:"packed asset integrity"});
 await run({fault:"write",rawBad:true,expect:"error",errorKind:"decoded asset integrity"});
 await run({fault:"match",asset:"/asset-503",expect:"error",errorKind:"packed asset integrity"});
 await run({fault:"open",asset:"/asset-slow",cancel:true,expect:"cancel"});
 console.log("V077_WORKER_CACHE_DEADLINE "+JSON.stringify({scope:"Actual dedicated worker in normal WebKit; generated verifiable payload, injected cache I/O rejection and never-settling promises, exact packed and raw checks; no app input, real anatomy, real device or performance acceptance.",payloadSHA:c.rawSHA,packedSHA:c.sha,rows,pass:true,physicalDevice:false,releaseReady:false}));
}finally{await browser.close();await new Promise(r=>server.close(r))}
