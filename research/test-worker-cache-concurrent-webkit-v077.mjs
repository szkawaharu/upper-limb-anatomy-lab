/** Research-only actual WebKit worker concurrency test. Known synthetic
 * data; verifies request identity and cancellation, not visible app speed. */
import {readFileSync} from "node:fs";
import {createServer} from "node:http";
import {createHash} from "node:crypto";
import {gzipSync} from "node:zlib";
import assert from "node:assert/strict";
import {webkit} from "playwright";
const H=x=>createHash("sha256").update(x).digest("hex"),stride=4096,count=4,raw=Buffer.alloc(stride*count*4),enc=Buffer.alloc(raw.length);
for(let k=0;k<count;k++)for(let j=0;j<stride;j++){const i=k*stride+j,v=((j*2654435761)^(k*65537))>>>0;raw.writeUInt32LE(v,i*4);enc.writeUInt32LE(k?(v^raw.readUInt32LE((i-stride)*4))>>>0:v,i*4)}
const packed=gzipSync(enc),bad=Buffer.from(packed);bad[15]^=1;
const c={encoding:"xor-gzip",count,rawBytes:raw.length,bytes:packed.length,sha:H(packed),rawSHA:H(raw),file:"synthetic-concurrent-exact"};
const worker=readFileSync("research/exact-worker-packed-cache-deadline-v077.js","utf8");
const prefix=`const caches={open:async name=>{const real=await self.caches.open(name);return{match:url=>new URL(url).pathname.includes("hang")?new Promise(()=>{}):real.match(url),delete:url=>real.delete(url),put:(url,r)=>real.put(url,r)}}};\n`;
const requests=[];const server=createServer((req,res)=>{const path=new URL(req.url,"http://127.0.0.1").pathname;
 if(path==="/"){res.setHeader("Content-Type","text/html");return res.end("<!doctype html><title>concurrent decoder</title>")}
 if(path==="/worker.js"){res.setHeader("Content-Type","text/javascript");return res.end(prefix+worker)}
 if(path.startsWith("/asset")){requests.push(path);res.setHeader("Cache-Control","no-store");res.setHeader("Content-Type","application/octet-stream");
  if(path.includes("slow"))return setTimeout(()=>res.end(packed),500);
  return res.end(path.includes("invalid")?bad:packed)}
 res.statusCode=404;res.end();
});
await new Promise(r=>server.listen(0,"127.0.0.1",r));const base="http://127.0.0.1:"+server.address().port,browser=await webkit.launch({headless:true}),page=await browser.newPage({viewport:{width:390,height:844},isMobile:true,hasTouch:true,deviceScaleFactor:3});
try{
 await page.goto(base);const cases=[
  {id:1,path:"/asset-warm",expect:"warm"},{id:2,path:"/asset-warm",expect:"warm"},{id:3,path:"/asset-cache-corrupt",expect:"corrupt"},
  {id:4,path:"/asset-hang-recover",expect:"timeout"},{id:5,path:"/asset-hang-cancel",expect:"cancel"},{id:6,path:"/asset-slow-cancel",expect:"cancel"},
  {id:7,path:"/asset-invalid",expect:"invalid"},{id:8,path:"/asset-cold",expect:"cold"},{id:9,path:"/asset-cold-other",expect:"cold"}
 ];
 await page.evaluate(async({base,valid,bad})=>{const cache=await caches.open("lab-research-worker-packed-1300");await cache.put(base+"/asset-warm",new Response(Uint8Array.from(valid)));await cache.put(base+"/asset-cache-corrupt",new Response(Uint8Array.from(bad)))},{base,valid:[...packed],bad:[...bad]});
 const rows=await page.evaluate(({base,cases,c,stride})=>new Promise((resolve,reject)=>{
  const w=new Worker("/worker.js"),seen=new Set(),out=[],start=performance.now();
  const finish=()=>{clearTimeout(timer);setTimeout(()=>{w.terminate();resolve(out)},150)};
  const timer=setTimeout(()=>{w.terminate();reject(Error("missing effects "+JSON.stringify([...seen])))},5000);
  w.onerror=e=>{clearTimeout(timer);w.terminate();reject(Error(e.message))};
  w.onmessage=e=>{const v=e.data;if(seen.has(v.id)){w.terminate();reject(Error("duplicate id "+v.id));return}seen.add(v.id);out.push({...v,raw:v.raw?[...new Uint8Array(v.raw)]:null,wallMs:performance.now()-start});if(out.length===cases.length)finish()};
  for(const q of cases)w.postMessage({id:q.id,c,url:base+q.path,stride,cacheEnabled:true});
  setTimeout(()=>{for(const q of cases.filter(q=>q.expect==="cancel"))w.postMessage({id:q.id,cancel:true})},25);
 }),{base,cases,c,stride});
 assert.equal(rows.length,cases.length);const final=rows.map(v=>{const q=cases.find(x=>x.id===v.id);assert(q);const exact=v.raw!==null&&H(Buffer.from(v.raw))===c.rawSHA;
  if(["warm","corrupt","timeout","cold"].includes(q.expect))assert(exact&&!v.error&&!v.cancelled,JSON.stringify({id:v.id,error:v.error}));
  if(q.expect==="warm")assert(v.fromCache&&requests.filter(x=>x===q.path).length===0);
  if(q.expect==="corrupt")assert(v.cacheInvalid&&requests.filter(x=>x===q.path).length===1);
  if(q.expect==="timeout")assert(v.cacheFault==="read-timeout"&&requests.filter(x=>x===q.path).length===1);
  if(q.expect==="cancel")assert(v.cancelled&&!exact&&v.wallMs<500);
  if(q.expect==="invalid")assert(!exact&&v.error.includes("packed asset integrity"));
  if(q.expect==="cold")assert(requests.filter(x=>x===q.path).length===1);
  return {id:v.id,expected:q.expect,exact,wallMs:v.wallMs,cacheFault:v.cacheFault??null,fromCache:v.fromCache??false,cacheInvalid:v.cacheInvalid??false,cancelled:v.cancelled??false,error:v.error??null};
 });
 assert(!requests.includes("/asset-hang-cancel"));
 console.log("V077_WORKER_CONCURRENT "+JSON.stringify({scope:"Actual normal mobile-emulated WebKit dedicated worker, one worker and nine overlapping requests, generated exact 64KiB raw payload; proves request identity, integrity, cancellation and fallback only. No app gesture or actual geometry performance.",rawBytes:raw.length,packedBytes:packed.length,requests,rows:final,pass:true,physicalDevice:false,releaseReady:false}));
}finally{await browser.close();await new Promise(r=>server.close(r))}
