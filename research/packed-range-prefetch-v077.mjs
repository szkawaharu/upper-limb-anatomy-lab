/** Research only: optionally prefetch a set of immutable packed chart
 * shards as contiguous HTTP ranges. The manifest must be generated and
 * verified by the caller. SHA-256 is required for every packed shard.
 * No raw geometry is admitted here; the actual decoder also checks raw SHA.
 * A range failure degrades to bounded individually verified fetches. */
const MAX=64*1024*1024;
const hex=async a=>Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",a)),x=>x.toString(16).padStart(2,"0")).join("");
function validate(entries,total,limit){
 if(!Number.isSafeInteger(total)||total<1||!Number.isSafeInteger(limit)||limit<1||limit>MAX)throw Error("invalid bundle bounds");
 const ordered=[...entries].sort((a,b)=>a.offset-b.offset),names=new Set();let end=0;
 for(const e of ordered){
  if(!Number.isSafeInteger(e.offset)||e.offset<end||!Number.isSafeInteger(e.bytes)||e.bytes<1||e.bytes>limit||e.offset+e.bytes>total||typeof e.url!=="string"||!/^https?:\/\//.test(e.url)||!(/^[a-f0-9]{64}$/).test(e.sha)||names.has(e.url))throw Error("invalid or overlapping bundle entry");
  end=e.offset+e.bytes;names.add(e.url);
 }
 return ordered;
}
function groups(entries,total,limit){
 const o=validate(entries,total,limit),g=[];
 for(const e of o){const q=g.at(-1);if(q&&q.end===e.offset&&e.offset+e.bytes-q.start<=limit){q.end=e.offset+e.bytes;q.entries.push(e)}else g.push({start:e.offset,end:e.offset+e.bytes,entries:[e]})}
 return g;
}
async function exactBody(r,n){
 if(!Number.isSafeInteger(n)||n<1||n>MAX)throw Error("body bounds");
 const announced=r.headers.get("Content-Length");if(announced!==null&&(!/^\d+$/.test(announced)||Number(announced)!==n)){await r.body?.cancel().catch(()=>{});throw Error("unexpected length")}
 const reader=r.body?.getReader();if(!reader)throw Error("missing response body");const out=new Uint8Array(n);let at=0;
 try{while(true){const {done,value}=await reader.read();if(done)break;if(!(value instanceof Uint8Array)||at+value.byteLength>n){await reader.cancel();throw Error("response overflow")}out.set(value,at);at+=value.byteLength}if(at!==n)throw Error("truncated response");return out.buffer}finally{reader.releaseLock()}
}
async function checkedIndividual(e,signal){
 const r=await fetch(e.url,{signal,cache:"no-store"});if(!r.ok||r.status!==200){await r.body?.cancel().catch(()=>{});throw Error("individual unavailable")}
 const b=await exactBody(r,e.bytes);if(await hex(b)!==e.sha)throw Error("individual packed integrity");return b;
}
async function prefetchPacked({bundleURL,total,entries,limit=8*1024*1024,signal,cacheName="lab-research-worker-packed-1300"}){
 const G=groups(entries,total,limit),stats={ranges:0,individual:0,verified:0,stored:0,packedBytes:0,rangeBytes:0,individualBytes:0,fallbackGroups:0,invalidRanges:0,invalidShards:0,cacheFaults:0};
 const out=[];let cache=null;
 const check=()=>{if(signal?.aborted)throw new DOMException("obsolete range","AbortError")};
 function optionalStorage(fn,ms=150){check();let timer,abort;const gate=new Promise((_,reject)=>{abort=()=>reject(new DOMException("obsolete range","AbortError"));signal?.addEventListener("abort",abort,{once:true});timer=setTimeout(()=>reject(Error("storage deadline")),ms)});return Promise.race([Promise.resolve().then(fn),gate]).finally(()=>{clearTimeout(timer);signal?.removeEventListener("abort",abort)})}
 try{cache=await optionalStorage(()=>caches.open(cacheName))}catch{check();stats.cacheFaults++}
 for(const g of G){
  check();let b=null;stats.ranges++;
  try{
   const r=await fetch(bundleURL,{headers:{Range:`bytes=${g.start}-${g.end-1}`},signal,cache:"no-store"});
   const expected=`bytes ${g.start}-${g.end-1}/${total}`;
   if(r.status!==206||r.headers.get("Content-Range")!==expected){await r.body?.cancel().catch(()=>{});throw Error("range response identity")}
   b=await exactBody(r,g.end-g.start);stats.rangeBytes+=b.byteLength;
  }catch(e){check();stats.invalidRanges++;stats.fallbackGroups++}
  for(const e of g.entries){
   check();let q=b?.slice(e.offset-g.start,e.offset-g.start+e.bytes)??null;
   if(q&&await hex(q)!==e.sha){q=null;stats.invalidShards++}
   if(!q){stats.individual++;q=await checkedIndividual(e,signal);stats.individualBytes+=q.byteLength}
   check();stats.verified++;stats.packedBytes+=q.byteLength;
   if(cache){try{const copy=q.slice(0);await optionalStorage(()=>cache.put(e.url,new Response(copy,{headers:{"Content-Type":"application/octet-stream"}})));stats.stored++}catch{check();stats.cacheFaults++}}
   out.push(e.url);
  }
 }
 return {stats,verifiedURLs:out};
}
export {groups,prefetchPacked};
