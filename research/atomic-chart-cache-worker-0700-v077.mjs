/* Research-only exact, bounded, atomically-ready three-muscle chart cache.
   No interpolation or source mesh modification here. A caller must gate
   whole-body admission on returned pair and matching latest pose; there
   is no stock fallback for missing bracket, and no physical-device proof. */
const SHA=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
export function atomicChartCache(manifest,width,read,{maxBlocks=3,decoder=null}={}){
 if(![2,4,8,16].includes(width)||maxBlocks<2)throw Error('invalid cache limits');
 const rows=manifest.shards[String(width)],angles=manifest.angles,N=manifest.rowElements.reduce((a,b)=>a+b),ids=manifest.ids;
 if(!rows||rows.reduce((s,x)=>s+x.count,0)!==angles.length||new Uint8Array(new Uint32Array([1]).buffer)[0]!==1)throw Error('invalid manifest or endian');
 const blocks=new Map(),pending=new Map();let generation=0,closed=false,required=new Set();const stats={cold:0,hits:0,joined:0,failures:0,aborted:0,queueWaits:0,evicted:0,decoded:0,peakResident:0,peakInflight:0,fetches:[]};
 function update(){stats.peakResident=Math.max(stats.peakResident,[...blocks.values()].reduce((s,b)=>s+b.words.byteLength,0));stats.peakInflight=Math.max(stats.peakInflight,pending.size)}
 function admit(k,row){if(closed)return;blocks.delete(k);blocks.set(k,row);while(blocks.size>maxBlocks){blocks.delete(blocks.keys().next().value);stats.evicted++}update()}
 async function load(k,token,optional=false){
  // Never reject the latest pose merely because an obsolete decode filled capacity.
  // Wait for a slot; cancel irrelevant pending transfers when capacity is needed.
  for(;;){
   if(closed||(!optional&&token!==generation))throw Error('superseded');
   if(blocks.has(k)){stats.hits++;const r=blocks.get(k);blocks.delete(k);blocks.set(k,r);return r}
   if(pending.has(k)){stats.joined++;return pending.get(k).promise}
   if(pending.size<3)break;
   if(optional)throw Error('prefetch deferred');
   stats.queueWaits++;
   const obsolete=[...pending].filter(([id])=>!required.has(id));
   for(const [,entry] of obsolete)entry.controller.abort();
   await Promise.race([...pending.values()].map(x=>x.promise.catch(()=>{})));
  }
  const row=rows[k];if(!row)throw Error('invalid block index');stats.cold++;
  const begin=performance.now(),controller=new AbortController(),entry={controller,promise:null};
  const p=(async()=>{
   const b=await read(row,controller.signal);if(controller.signal.aborted)throw Error('cancelled');
   const bytes=b instanceof Uint8Array?b:new Uint8Array(b);
   const at=performance.now();let words;
   if(decoder){
    const r=await decoder(bytes,row,N,controller.signal);if(!r||r.rawSHA!==row.rawSHA||r.buffer.byteLength!==row.rawBytes)throw Error('worker receipt mismatch');
    words=new Uint32Array(r.buffer);if(await SHA(words)!==row.rawSHA)throw Error('worker bytes mismatch');
   }else{
    if(bytes.byteLength!==row.compressedBytes||await SHA(bytes)!==row.compressedSHA)throw Error('compressed bytes failed SHA '+k);
    const raw=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
    if(controller.signal.aborted)throw Error('cancelled');
    const m=row.count*N;if(raw.byteLength!==4*m||raw.byteLength!==row.rawBytes)throw Error('shard length mismatch '+k);
    const u=new Uint8Array(raw);words=new Uint32Array(m);
    for(let j=0;j<m;j++)words[j]=(u[j]|(u[j+m]<<8)|(u[j+2*m]<<16)|(u[j+3*m]<<24))>>>0;
    for(let i=N;i<m;i++)words[i]^=words[i-N];
    if(await SHA(words)!==row.rawSHA)throw Error('decoded SHA '+k);
   }
   if(controller.signal.aborted)throw Error('cancelled');
   const decoded={row,words};stats.decoded++;stats.fetches.push({k,bytes:bytes.byteLength,ms:performance.now()-begin,decodeMs:performance.now()-at});admit(k,decoded);return decoded;
  })().catch(e=>{if(controller.signal.aborted)stats.aborted++;else stats.failures++;throw e}).finally(()=>{if(pending.get(k)===entry)pending.delete(k)});
  entry.promise=p;pending.set(k,entry);update();return p;
 }
 function view(entry,index){
  const row=entry.row,at=(index-row.start)*N;let off=0;const r={};
  if(at<0||at>=entry.words.length)throw Error('wrong shard');
  for(let i=0;i<ids.length;i++){const n=manifest.rowElements[i];r[ids[i]]=new Float32Array(entry.words.buffer,(at+off)*4,n);off+=n}
  return r;
 }
 function bracket(e){
  const hi=angles.findIndex(x=>x>=e);if(hi<0||e<angles[0])throw Error('outside chart');
  const lo=angles[hi]===e?hi:hi-1;return {lo,hi,t:lo===hi?0:(e-angles[lo])/(angles[hi]-angles[lo])};
 }
 async function request(e,{prefetch=true,direction=1}={}){
  const token=++generation,{lo,hi,t}=bracket(e),a=Math.floor(lo/width),b=Math.floor(hi/width);
  let x,y;required=new Set([a,b]);
  try{[x,y]=a===b?await load(a,token).then(x=>[x,x]):await Promise.all([load(a,token),load(b,token)])}catch(error){if(token!==generation)return {status:'superseded',token};return {status:'failed',error:String(error),token}}
  if(token!==generation||closed)return {status:'superseded',token};
  // Both endpoints are present and verified before the consumer sees either.
  const result={status:'ready',token,angle:e,lo,hi,t,left:view(x,lo),right:view(y,hi)};
  if(prefetch){const next=direction>=0?b+1:a-1;if(next>=0&&next<rows.length&&!blocks.has(next)&&!pending.has(next)&&pending.size<3)load(next,token,true).catch(()=>{})}
  return result;
 }
 return {request,stats:()=>({...stats,residentBlocks:blocks.size,residentBytes:[...blocks.values()].reduce((s,b)=>s+b.words.byteLength,0),pending:pending.size}),async idle(){await Promise.allSettled([...pending.values()].map(x=>x.promise))},close(){closed=true;generation++;for(const x of pending.values())x.controller.abort();blocks.clear()},clear(){generation++;for(const x of pending.values())x.controller.abort();blocks.clear()}};
}
