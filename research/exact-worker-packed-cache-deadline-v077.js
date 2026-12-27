/* Isolated exact gzip/DEFLATE decoder for generated single-member chart assets.
 * No asynchronous stream dependency. Bounds output before every write, checks
 * DEFLATE layout, gzip trailer length and CRC32. Packed and raw SHA are checked
 * independently by caller. RFC 1951 canonical Huffman coding. Research only. */
function inflateExact1830(input,expected){
 const a=new Uint8Array(input);if(!Number.isSafeInteger(expected)||expected<1||expected>96*1024*1024||a.length<18||a[0]!==31||a[1]!==139||a[2]!==8||a[3]!==0)throw Error('unsupported gzip header');
 const end=a.length-8,reader=new DataView(a.buffer,a.byteOffset,a.byteLength),wanted=reader.getUint32(end+4,true);
 if(wanted>expected)throw Error('bounded decompression overflow');if(wanted!==expected)throw Error('unpacked layout');
 let pos=10,bits=0,buf=0,at=0,final=0;const out=new Uint8Array(expected);
 function fill(n){while(bits<n&&pos<end){buf|=a[pos++]<<bits;bits+=8}}
 function read(n){if(n===0)return 0;fill(n);if(bits<n)throw Error('truncated deflate');const v=buf&((1<<n)-1);buf>>>=n;bits-=n;return v}
 function table(lengths,allowEmpty=false){
  const count=new Uint16Array(16),next=new Uint16Array(16);let max=0;
  for(const l of lengths){if(l>15||l<0)throw Error('bad huffman length');if(l){count[l]++;max=Math.max(max,l)}}
  if(!max){if(allowEmpty)return null;throw Error('empty huffman tree')}
  let remain=1,code=0;for(let n=1;n<=max;n++){remain=(remain<<1)-count[n];if(remain<0)throw Error('oversubscribed huffman tree');code=(code+count[n-1])<<1;next[n]=code}
  const lookup=new Uint32Array(1<<max);
  for(let i=0;i<lengths.length;i++){const l=lengths[i];if(!l)continue;let c=next[l]++,r=0;for(let k=0;k<l;k++){r=(r<<1)|(c&1);c>>>=1}for(let j=r;j<lookup.length;j+=1<<l)lookup[j]=(i<<5)|l}
  return {max,lookup}
 }
 function sym(t){if(!t)throw Error('missing distance tree');fill(t.max);const x=t.lookup[buf&((1<<t.max)-1)],n=x&31;if(!n||bits<n)throw Error('invalid huffman symbol');buf>>>=n;bits-=n;return x>>>5}
 const fixedLit=new Uint8Array(288);fixedLit.fill(8,0,144);fixedLit.fill(9,144,256);fixedLit.fill(7,256,280);fixedLit.fill(8,280);const fixL=table(fixedLit),fixD=table(new Uint8Array(32).fill(5));
 const lens=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
 const ds=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 while(!final){
  final=read(1);const ty=read(2);
  if(ty===0){read(bits&7);const n=read(16),nn=read(16);if((n^nn)!==65535)throw Error('stored block checksum');if(at+n>out.length)throw Error('bounded decompression overflow');for(let j=0;j<n;j++)out[at++]=read(8);continue}
  if(ty===3)throw Error('reserved deflate block');
  let lt=fixL,dt=fixD;
  if(ty===2){
   const hl=257+read(5),hd=1+read(5),hc=4+read(4);if(hl>286)throw Error('bad literal count');
   const order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=new Uint8Array(19);
   for(let j=0;j<hc;j++)cl[order[j]]=read(3);const ct=table(cl);const all=new Uint8Array(hl+hd);let k=0;
   while(k<all.length){const x=sym(ct);if(x<=15)all[k++]=x;else {let n,v=0;if(x===16){if(!k)throw Error('invalid repeat');n=3+read(2);v=all[k-1]}else if(x===17)n=3+read(3);else if(x===18)n=11+read(7);else throw Error('bad code length symbol');if(k+n>all.length)throw Error('code length overflow');all.fill(v,k,k+n);k+=n}}
   if(!all[256])throw Error('missing end marker');lt=table(all.subarray(0,hl));dt=table(all.subarray(hl),true);
  }
  while(true){const x=sym(lt);if(x<256){if(at===out.length)throw Error('bounded decompression overflow');out[at++]=x;continue}if(x===256)break;const i=x-257;if(i<0||i>=lens.length)throw Error('reserved length');const n=lens[i]+read(le[i]),j=sym(dt);if(j>=ds.length)throw Error('reserved distance');const d=ds[j]+read(de[j]);if(d>at)throw Error('distance before history');if(at+n>out.length)throw Error('bounded decompression overflow');if(n>=24&&d>=n){out.copyWithin(at,at-d,at-d+n);at+=n}
 else if(n>=24&&d===1){out.fill(out[at-1],at,at+n);at+=n}
 else if(n>=40&&d<n){const start=at;out.copyWithin(at,at-d,at);at+=d;let copied=d;while(copied<n){const k=Math.min(copied,n-copied);out.copyWithin(at,start,start+k);at+=k;copied+=k}}
 else for(let h=0;h<n;h++){out[at]=out[at-d];at++}}
 }
 if(at!==expected||pos!==end||bits>=8)throw Error('unpacked layout or trailing deflate data');
 const crcTable=new Uint32Array(256);for(let i=0;i<256;i++){let c=i;for(let j=0;j<8;j++)c=(c>>>1)^((c&1)?0xedb88320:0);crcTable[i]=c>>>0}
 let crc=0xffffffff;for(let j=0;j<out.length;j++)crc=(crc>>>8)^crcTable[(crc^out[j])&255];if(((crc^0xffffffff)>>>0)!==reader.getUint32(end,true))throw Error('gzip CRC mismatch');
 return out.buffer;
}



const H=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),v=>v.toString(16).padStart(2,'0')).join('');
const aborts=new Map();
self.onmessage=async({data})=>{
 const {id,c,url,stride,cacheEnabled}=data;
 if(data.cancel){aborts.get(id)?.abort();return}
 const ctl=new AbortController();aborts.set(id,ctl);
 const check=()=>{if(ctl.signal.aborted)throw new DOMException('obsolete native shard','AbortError')};
 try{
 const t=performance.now();
 const supported=['xor-gzip','xor-shuffle-gzip','delta-spatial-shuffle-gzip','spatial-temporal2-shuffle-gzip'];
 if(!supported.includes(c.encoding)||!Number.isSafeInteger(stride)||stride<=0||!Number.isSafeInteger(c.count)||c.count<1||!Number.isSafeInteger(c.rawBytes)||c.rawBytes!==stride*c.count*4||c.rawBytes>96*1024*1024||!Number.isSafeInteger(c.bytes)||c.bytes<1||c.bytes>96*1024*1024)throw Error('unsupported codec or invalid layout');
 if(c.encoding==='spatial-temporal2-shuffle-gzip'&&(stride%3||c.count<2))throw Error('predictor layout');
 let packed=null,fromCache=false,cacheInvalid=false,cacheAvailable=!!self.caches,store=null,cacheFault=null;
 // Cache is only an optimization. Bound optional storage work and abort
 // promptly on an obsolete request; late storage completion cannot affect
 // the verified bytes selected by this request.
 function boundedCache(fn,ms){
  check();let timer,abort;
  const gate=new Promise((_,reject)=>{
   abort=()=>reject(new DOMException('obsolete native shard','AbortError'));
   ctl.signal.addEventListener('abort',abort,{once:true});
   timer=setTimeout(()=>reject(new Error('cache deadline')),ms);
  });
  return Promise.race([Promise.resolve().then(fn),gate]).finally(()=>{clearTimeout(timer);ctl.signal.removeEventListener('abort',abort)});
 }
 if(cacheEnabled&&cacheAvailable){
  try{
   const hit=await boundedCache(async()=>{
    const cache=await caches.open('lab-research-worker-packed-1300');
    const response=await cache.match(url);
    if(!response)return {cache,buf:null,invalid:false};
    const buf=await response.arrayBuffer();
    const valid=response.ok&&buf.byteLength===c.bytes&&await H(buf)===c.sha;return {cache,buf:valid?buf:null,invalid:!valid};
   },300);check();store=hit.cache;packed=hit.buf;fromCache=packed!==null;cacheInvalid=hit.invalid;
   if(cacheInvalid)await boundedCache(()=>store.delete(url),150);
  }catch(e){check();cacheFault=e.message==='cache deadline'?'read-timeout':'read';store=null;packed=null;fromCache=false}
 }
 if(packed===null){
  const r=await fetch(url,{signal:ctl.signal});packed=await r.arrayBuffer();check();
  if(!r.ok||packed.byteLength!==c.bytes||await H(packed)!==c.sha)throw Error('packed asset integrity '+c.file);
  if(store){try{const copy=packed.slice(0);await boundedCache(()=>store.put(url,new Response(copy,{headers:{'Content-Type':'application/octet-stream'}})),150)}catch(e){check();cacheFault=e.message==='cache deadline'?'write-timeout':'write'}}
 }
 check();
 let raw=inflateExact1830(packed,c.rawBytes);check();if(c.encoding==='xor-shuffle-gzip'||c.encoding==='delta-spatial-shuffle-gzip'||c.encoding==='spatial-temporal2-shuffle-gzip'){const a=new Uint8Array(raw),n=a.length/4,z=new Uint8Array(a.length);if(!Number.isInteger(n))throw Error('shuffle length');for(let i=0;i<n;i++){z[4*i]=a[i];z[4*i+1]=a[n+i];z[4*i+2]=a[2*n+i];z[4*i+3]=a[3*n+i]}raw=z.buffer;}
 if(raw.byteLength!==c.rawBytes||raw.byteLength!==stride*c.count*4)throw Error('unpacked layout');
 const u=new Uint32Array(raw);if(c.encoding==='spatial-temporal2-shuffle-gzip'){
  for(let i=0;i<u.length;i++)u[i]=((u[i]>>>1)^-(u[i]&1))>>>0;
  for(let k=1;k<c.count;k++)for(let j=0;j<stride;j++){const i=k*stride+j;u[i]=(k===1?u[i]+u[i-stride]:u[i]+2*u[i-stride]-u[i-2*stride])>>>0}
  for(let k=0;k<c.count;k++)for(let j=3;j<stride;j++){const i=k*stride+j;u[i]=(u[i]+u[i-3])>>>0}
 }else if(c.encoding==='delta-spatial-shuffle-gzip'){const z=x=>(x>>>1)^(-(x&1));for(let i=3;i<stride;i++)u[i]=(u[i-3]+z(u[i]))>>>0;for(let i=stride;i<u.length;i++)u[i]=(u[i-stride]+z(u[i]))>>>0;}else for(let i=stride;i<u.length;i++)u[i]^=u[i-stride];
 check();if(await H(raw)!==c.rawSHA)throw Error('decoded asset integrity '+c.file);
 check();self.postMessage({id,raw,ms:performance.now()-t,packed:packed.byteLength,fromCache,cacheInvalid,cacheAvailable,cacheFault},[raw]);
 }catch(e){if(ctl.signal.aborted||e.name==='AbortError')self.postMessage({id,cancelled:true});else self.postMessage({id,error:String(e)})}finally{aborts.delete(id)}};
