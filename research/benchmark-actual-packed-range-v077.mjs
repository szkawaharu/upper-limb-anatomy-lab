/** Research-only: exact original stock field payloads from actual normal
 * WebKit body, no precision chart, app gesture, clinical or device gate.
 * Range bundle vs individual worker requests under identical latency. */
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {gzipSync} from "node:zlib";
import {createServer} from "node:http";
import assert from "node:assert/strict";
const H=b=>createHash("sha256").update(b).digest("hex");
function addFieldPair(shards,a,b,angle){
 assert.equal(a.length,b.length);assert.equal(a.length,3);
 for(let i=0;i<a.length;i++){
  const x=a[i],y=b[i];assert.equal(x.id,y.id);assert.equal(x.vertices,y.vertices);assert(x.vertices>1000);
  const p=Buffer.from(x.b64,"base64"),q=Buffer.from(y.b64,"base64");assert.equal(p.length,x.vertices*12);assert.equal(q.length,p.length);
  const raw=Buffer.concat([p,q]),enc=Buffer.from(raw);
  for(let h=0;h<p.length;h+=4)enc.writeUInt32LE((p.readUInt32LE(h)^q.readUInt32LE(h))>>>0,p.length+h);
  const packed=gzipSync(enc,{level:6}),name=x.id+"-"+angle+".bin";
  shards.push({name,packed,stride:p.length/4,angle,vertices:x.vertices,meta:{encoding:"xor-gzip",count:2,rawBytes:raw.length,bytes:packed.length,sha:H(packed),rawSHA:H(raw),file:name},originalFrameSHA:[H(p),H(q)]});
 }
}
async function benchmarkActualPackedRanges(browser,shards,meta){
 assert(shards.length===36&&meta.loaded===17);
 const byName=new Map(shards.map(x=>[x.name,x]));assert.equal(byName.size,shards.length);
 const bundle=Buffer.concat(shards.map(x=>x.packed));let offset=0;
 const entries=shards.map(s=>{const e={name:s.name,offset,bytes:s.packed.length,sha:s.meta.sha};offset+=s.packed.length;return e});
 assert.equal(offset,bundle.length);
 const worker=readFileSync("research/exact-worker-packed-cache-deadline-v077.js","utf8"),range=readFileSync("research/packed-range-prefetch-v077.mjs","utf8"),delay=300,requests=[];
 const server=createServer((req,res)=>{const u=new URL(req.url,"http://127.0.0.1"),path=u.pathname;
  if(path==="/"){res.setHeader("Content-Type","text/html");return res.end("<!doctype html><title>packed range research</title>")}
  if(path==="/worker.js"||path==="/range.mjs"){res.setHeader("Content-Type","text/javascript");return res.end(path==="/worker.js"?worker:range)}
  if(path.startsWith("/asset/")||path.startsWith("/asset-invalid/")){
   const name=path.split("/").at(-1),s=byName.get(name);if(!s){res.statusCode=404;return res.end()}
   requests.push({kind:"individual",path,bytes:s.packed.length});const bytes=Buffer.from(s.packed);if(path.startsWith("/asset-invalid/"))bytes[15]^=1;
   res.setHeader("Content-Type","application/octet-stream");res.setHeader("Cache-Control","no-store");res.setHeader("Content-Length",bytes.length);return setTimeout(()=>res.end(bytes),delay);
  }
  if(path.startsWith("/bundle")){
   const m=/^bytes=(\d+)-(\d+)$/.exec(req.headers.range||"");if(!m){res.statusCode=416;return res.end()}
   const a=Number(m[1]),b=Number(m[2]);if(a<0||b<a||b>=bundle.length){res.statusCode=416;return res.end()}
   const bytes=Buffer.from(bundle.subarray(a,b+1));if(path==="/bundle-corrupt")bytes[0]^=1;
   requests.push({kind:"range",path,start:a,end:b,bytes:bytes.length});res.setHeader("Content-Type","application/octet-stream");res.setHeader("Cache-Control","no-store");res.setHeader("Content-Length",bytes.length);
   res.statusCode=206;res.setHeader("Content-Range",`bytes ${path==="/bundle-bad-header"?a+1:a}-${b}/${bundle.length}`);
   return setTimeout(()=>res.end(bytes),delay);
  }
  res.statusCode=404;res.end();
 });
 await new Promise(r=>server.listen(0,"127.0.0.1",r));const base="http://127.0.0.1:"+server.address().port,page=await browser.newPage({viewport:{width:390,height:844},deviceScaleFactor:3,isMobile:true,hasTouch:true});
 try{
  await page.goto(base);assert(await page.evaluate(()=>isSecureContext&&!!caches&&!!crypto.subtle));
  const all=entries.map(e=>({...e,url:base+"/asset/"+e.name})),jobs=shards.map(s=>({url:base+"/asset/"+s.name,c:s.meta,stride:s.stride})),limit=2*1024*1024,CACHE="lab-research-worker-packed-1300";
  const clear=()=>page.evaluate(name=>caches.delete(name),CACHE);
  const snap=(from)=>{const r=requests.slice(from);return{individual:r.filter(x=>x.kind==="individual").length,ranges:r.filter(x=>x.kind==="range").length,bytes:r.reduce((n,x)=>n+x.bytes,0)}};
  async function decode(js,cacheEnabled){
   return page.evaluate(async({jobs,cacheEnabled})=>{
    const H=async b=>Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",b)),x=>x.toString(16).padStart(2,"0")).join("");
    const start=performance.now(),w=new Worker("/worker.js"),pending=new Map(),results=[];
    try{
     w.onmessage=e=>{const v=e.data,f=pending.get(v.id);if(!f)throw Error("unexpected worker result");pending.delete(v.id);f(v)};
     const request=(j,i)=>new Promise((resolve,reject)=>{const timer=setTimeout(()=>{pending.delete(i);reject(Error("decode timeout"))},20000);pending.set(i,v=>{clearTimeout(timer);resolve(v)});w.postMessage({id:i,url:j.url,c:j.c,stride:j.stride,cacheEnabled})});
     let next=0;
     async function lane(){for(;;){const i=next++;if(i>=jobs.length)return;const j=jobs[i],v=await request(j,i);if(v.error||!v.raw||v.cancelled)throw Error(v.error||"missing decoded source");const sha=await H(v.raw);if(sha!==j.c.rawSHA||v.raw.byteLength!==j.c.rawBytes)throw Error("raw identity");results.push({id:i,sha,fromCache:v.fromCache,cacheFault:v.cacheFault??null})}}
     await Promise.all([lane(),lane(),lane()]);return{ms:performance.now()-start,count:results.length,cacheHits:results.filter(x=>x.fromCache).length,results:results.sort((a,b)=>a.id-b.id)};
    }finally{w.terminate()}
   },{jobs:js,cacheEnabled});
  }
  const prime=(es,path)=>page.evaluate(async({es,bundleURL,total,limit,CACHE})=>{
   const {groups,prefetchPacked}=await import("/range.mjs"),g=groups(es,total,limit);let badOverlap=false;try{groups([...es,es[0]],total,limit)}catch{badOverlap=true}
   const start=performance.now(),p=await prefetchPacked({bundleURL,total,entries:es,limit,cacheName:CACHE});
   return {ms:performance.now()-start,groups:g.length,badOverlap,...p};
  },{es,bundleURL:base+path,total:bundle.length,limit,CACHE});
  await clear();let at=requests.length;const cold=await decode(jobs,false),coldNetwork=snap(at);assert(cold.count===36&&cold.cacheHits===0&&coldNetwork.individual===36&&coldNetwork.ranges===0);
  await clear();at=requests.length;const pre=await prime(all,"/bundle"),preNet=snap(at);assert(pre.stats.verified===36&&pre.stats.stored===36&&pre.stats.individual===0&&pre.badOverlap);assert.equal(preNet.ranges,pre.groups);
  at=requests.length;const warm=await decode(jobs,true),warmNetwork=snap(at);assert(warm.count===36&&warm.cacheHits===36&&warmNetwork.individual===0&&warmNetwork.ranges===0);assert.deepEqual(cold.results.map(x=>x.sha),warm.results.map(x=>x.sha));
  const faults=[];for(const path of ["/bundle-bad-header","/bundle-corrupt"]){await clear();at=requests.length;const p=await prime(all.slice(0,3),path),net=snap(at);assert(p.stats.verified===3&&p.stats.stored===3);if(path.includes("bad-header"))assert(p.stats.invalidRanges===1&&p.stats.individual===3);else assert(p.stats.invalidShards===1&&p.stats.individual===1);at=requests.length;const d=await decode(jobs.slice(0,3),true);assert(d.cacheHits===3&&snap(at).individual===0);faults.push({path,prime:p.stats,network:net,decoded:d.count})}
  await clear();let rejected=false;try{await prime([{...all[0],url:base+"/asset-invalid/"+all[0].name}],"/bundle-bad-header")}catch(e){rejected=String(e).includes("individual packed integrity")}assert(rejected);
  const {results:cr,...c0}=cold,{results:wr,...w0}=warm;
  return {scope:"Actual source stock CPU-deformed original normal WebKit 17-muscle body fields, three muscles, 12 angle pairs, 36 gzip XOR packed shards. Independent real WebKit worker transfer benchmark, controlled per-request latency; does not use accepted precision candidate, gestures, actual drawing speed, or physical device. No production change.",sourceRig:meta,shards:shards.length,angles:[...new Set(shards.map(x=>x.angle))],payloads:shards.map(x=>({name:x.name,vertices:x.vertices,packed:x.packed.length,raw:x.meta.rawBytes,rawSHA:x.meta.rawSHA,sourceFrameSHA:x.originalFrameSHA})),bundleBytes:bundle.length,bundleSHA:H(bundle),delayMs:delay,cold:{...c0,network:coldNetwork},bundlePrime:{...pre,network:preNet},warm:{...w0,network:warmNetwork},combinedMs:pre.ms+warm.ms,faults,rejectedInvalidIndividual:rejected,exactRawAcrossBoth:true,releaseReady:false,physicalDevice:false};
 }finally{await page.close();await new Promise(r=>server.close(r))}
}
export {addFieldPair,benchmarkActualPackedRanges};
