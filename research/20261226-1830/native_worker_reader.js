
const H=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),v=>v.toString(16).padStart(2,'0')).join('');
const aborts=new Map();
self.onmessage=async({data})=>{
 const {id,c,url,stride}=data;
 if(data.cancel){aborts.get(id)?.abort();return}
 const ctl=new AbortController();aborts.set(id,ctl);
 const check=()=>{if(ctl.signal.aborted)throw new DOMException('obsolete native shard','AbortError')};
 try{
 const t=performance.now();
 const supported=['xor-gzip','xor-shuffle-gzip','delta-spatial-shuffle-gzip','spatial-temporal2-shuffle-gzip'];
 if(!supported.includes(c.encoding)||!Number.isSafeInteger(stride)||stride<=0||!Number.isSafeInteger(c.count)||c.count<1||!Number.isSafeInteger(c.rawBytes)||c.rawBytes!==stride*c.count*4||c.rawBytes>96*1024*1024||!Number.isSafeInteger(c.bytes)||c.bytes<1||c.bytes>96*1024*1024)throw Error('unsupported codec or invalid layout');
 if(c.encoding==='spatial-temporal2-shuffle-gzip'&&(stride%3||c.count<2))throw Error('predictor layout');
 const r=await fetch(url,{signal:ctl.signal}),packed=await r.arrayBuffer();check();if(!r.ok||packed.byteLength!==c.bytes||await H(packed)!==c.sha)throw Error('packed asset integrity '+c.file);check();
 const reader=new Blob([packed]).stream().pipeThrough(new DecompressionStream('gzip')).getReader();
 const dest=new Uint8Array(c.rawBytes);let at=0;
 try{while(true){check();const {done,value}=await reader.read();check();if(done)break;if(at+value.length>dest.length)throw Error('bounded decompression overflow');dest.set(value,at);at+=value.length}}
 catch(e){await reader.cancel().catch(()=>{});throw e}finally{reader.releaseLock()}
 if(at!==dest.length)throw Error('unpacked layout');
 let raw=dest.buffer;check();if(c.encoding==='xor-shuffle-gzip'||c.encoding==='delta-spatial-shuffle-gzip'||c.encoding==='spatial-temporal2-shuffle-gzip'){const a=new Uint8Array(raw),n=a.length/4,z=new Uint8Array(a.length);if(!Number.isInteger(n))throw Error('shuffle length');for(let i=0;i<n;i++){z[4*i]=a[i];z[4*i+1]=a[n+i];z[4*i+2]=a[2*n+i];z[4*i+3]=a[3*n+i]}raw=z.buffer;}
 if(raw.byteLength!==c.rawBytes||raw.byteLength!==stride*c.count*4)throw Error('unpacked layout');
 const u=new Uint32Array(raw);if(c.encoding==='spatial-temporal2-shuffle-gzip'){
  for(let i=0;i<u.length;i++)u[i]=((u[i]>>>1)^-(u[i]&1))>>>0;
  for(let k=1;k<c.count;k++)for(let j=0;j<stride;j++){const i=k*stride+j;u[i]=(k===1?u[i]+u[i-stride]:u[i]+2*u[i-stride]-u[i-2*stride])>>>0}
  for(let k=0;k<c.count;k++)for(let j=3;j<stride;j++){const i=k*stride+j;u[i]=(u[i]+u[i-3])>>>0}
 }else if(c.encoding==='delta-spatial-shuffle-gzip'){const z=x=>(x>>>1)^(-(x&1));for(let i=3;i<stride;i++)u[i]=(u[i-3]+z(u[i]))>>>0;for(let i=stride;i<u.length;i++)u[i]=(u[i-stride]+z(u[i]))>>>0;}else for(let i=stride;i<u.length;i++)u[i]^=u[i-stride];
 check();if(await H(raw)!==c.rawSHA)throw Error('decoded asset integrity '+c.file);
 check();self.postMessage({id,raw,ms:performance.now()-t,packed:packed.byteLength},[raw]);
 }catch(e){if(ctl.signal.aborted||e.name==='AbortError')self.postMessage({id,cancelled:true});else self.postMessage({id,error:String(e)})}finally{aborts.delete(id)}};
