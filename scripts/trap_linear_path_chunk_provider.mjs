// Research-only lossless chunk loader. No automatic activation of a product renderer.
// Callers must independently establish the exact rig and verified geometry path.
const HASH=/^[0-9a-f]{64}$/;
const NAME=/^[a-z0-9.-]+$/;
const bytes=v=>v instanceof Uint8Array?v:new Uint8Array(v);
async function sha(v,cryptoImpl) {
 const d=await cryptoImpl.subtle.digest('SHA-256',bytes(v));
 return Array.from(new Uint8Array(d),x=>x.toString(16).padStart(2,'0')).join('');
}
async function ungzipBounded(v,size) {
 if(!Number.isSafeInteger(size)||size<=0||size>32*1024*1024)throw Error('bad decoded length');
 const stream=new Blob([bytes(v)]).stream().pipeThrough(new DecompressionStream('gzip'));
 const reader=stream.getReader(),out=new Uint8Array(size);let at=0;
 try{
  for(;;){const {value,done}=await reader.read();if(done)break;if(at+value.length>size){await reader.cancel();throw Error('expanded length exceeds manifest');}out.set(value,at);at+=value.length}
 }finally{reader.releaseLock()}
 if(at!==size)throw Error('expanded length differs from manifest');
 return out;
}
function finiteMatch(a,b){
 if(!a||!b)return false;
 return ['q','p','rest'].every(k=>Array.isArray(a[k])&&Array.isArray(b[k])&&a[k].length===({q:4,p:3,rest:3}[k])&&a[k].length===b[k].length&&a[k].every((v,i)=>Number.isFinite(v)&&Number.isFinite(b[k][i])&&Math.abs(v-b[k][i])<=1e-8));
}
export async function createLinearChunkProvider({manifestSHA,sourcePathSHA,independentSHA,load,cryptoImpl=globalThis.crypto,cacheChunks=2}={}){
 if(!HASH.test(manifestSHA)||!HASH.test(sourcePathSHA)||!HASH.test(independentSHA)||typeof load!=='function'||!cryptoImpl?.subtle||!Number.isInteger(cacheChunks)||cacheChunks<2||cacheChunks>4)throw Error('missing package pins or invalid cache');
 const raw=bytes(await load('manifest.json',131072));if(raw.length>131072||await sha(raw,cryptoImpl)!==manifestSHA)throw Error('manifest hash mismatch');
 const m=JSON.parse(new TextDecoder().decode(raw));
 if(m.schema!==1||m.validationStatus!=='research-only'||m.releaseEligible!==false||m.sourcePathSHA!==sourcePathSHA||m.independentSHA!==independentSHA||!HASH.test(m.rigSHA)||m.encoding!=='gzip-xor-shuffle-u64le'||m.side!=='right'||m.plane!==0||m.axial!==0||m.neck!==0||m.sync!==true||m.fieldSignature!=='fnv1a32-6fa804f7'||m.worldUnitsPerMm!==.00555)throw Error('unsupported material package');
 const a=m.angles,n=m.coordinateCount;if(!Array.isArray(a)||a.length<2||a.length>2048||!a.every((v,i)=>Number.isFinite(v)&&(i===0||v>a[i-1]))||!Number.isSafeInteger(n)||n<=0||n%3!==0||n>250000)throw Error('invalid coordinate dimensions');
 if(!Array.isArray(m.chunks)||!m.chunks.length||m.chunks.length>a.length)throw Error('invalid chunks');
 let seen=0;const names=new Set(),indexToChunk=[];
 function record(r){
  if(!r||typeof r.name!=='string'||!NAME.test(r.name)||r.name.includes('..')||names.has(r.name)||!Number.isSafeInteger(r.compressedBytes)||r.compressedBytes<=0||r.compressedBytes>32*1024*1024||!HASH.test(r.compressedSHA)||!HASH.test(r.decodedSHA))throw Error('invalid asset record');
  names.add(r.name);
 }
 for(const [i,r] of m.chunks.entries()){
  record(r);if(r.first!==seen||!Number.isInteger(r.count)||r.count<1||r.count>32||r.first+r.count>a.length||r.uncompressedBytes!==r.count*n*8||!HASH.test(r.encodedSHA))throw Error('invalid chunk layout');
  for(let k=0;k<r.count;k++)indexToChunk.push(i);seen+=r.count;
 }
 if(seen!==a.length)throw Error('incomplete path');
 record(m.faces);if(!Number.isSafeInteger(m.faces.indexCount)||m.faces.indexCount<=0||m.faces.indexCount%3||m.faces.uncompressedBytes!==4*m.faces.indexCount)throw Error('invalid faces');
 async function get(r){
  const c=bytes(await load(r.name,r.compressedBytes));
  if(c.length!==r.compressedBytes||await sha(c,cryptoImpl)!==r.compressedSHA)throw Error('compressed asset hash mismatch');
  return ungzipBounded(c,r.uncompressedBytes);
 }
 const fb=await get(m.faces);if(await sha(fb,cryptoImpl)!==m.faces.decodedSHA)throw Error('faces hash mismatch');
 const f=new Uint32Array(m.faces.indexCount),fd=new DataView(fb.buffer,fb.byteOffset,fb.byteLength);for(let i=0;i<f.length;i++){f[i]=fd.getUint32(i*4,true);if(f[i]>=n/3)throw Error('face index out of bounds')}
 const cache=new Map(),pending=new Map();
 const touch=(i,v)=>{cache.delete(i);cache.set(i,v);while(cache.size>cacheChunks)cache.delete(cache.keys().next().value);return v};
 async function chunk(i){
  if(cache.has(i))return touch(i,cache.get(i));
  if(pending.has(i))return pending.get(i);
  const task=(async()=>{
   const r=m.chunks[i],enc=await get(r);if(await sha(enc,cryptoImpl)!==r.encodedSHA)throw Error('encoded hash mismatch');
   const len=r.count*n,out=new Uint8Array(len*8),view=new DataView(out.buffer);
   for(let k=0;k<len;k++){
    let lo=(enc[k]|enc[len+k]<<8|enc[2*len+k]<<16|enc[3*len+k]<<24)>>>0;
    let hi=(enc[4*len+k]|enc[5*len+k]<<8|enc[6*len+k]<<16|enc[7*len+k]<<24)>>>0;
    if(k>=n){lo=(lo^view.getUint32((k-n)*8,true))>>>0;hi=(hi^view.getUint32((k-n)*8+4,true))>>>0}
    view.setUint32(k*8,lo,true);view.setUint32(k*8+4,hi,true);
   }
   if(await sha(out,cryptoImpl)!==r.decodedSHA)throw Error('decoded material hash mismatch');
   const values=new Float64Array(len);for(let k=0;k<len;k++){values[k]=view.getFloat64(k*8,true);if(!Number.isFinite(values[k]))throw Error('nonfinite material coordinate')}
   return touch(i,values);
  })();
  pending.set(i,task);try{return await task}finally{pending.delete(i)}
 }
 function bracket(q){
  if(!q||q.side!=='right'||q.fieldSignature!==m.fieldSignature||q.scale!==m.worldUnitsPerMm||q.backend!=='validated-field'||q.regularRenderer!==true||q.sync!==true||q.plane!==0||q.axial!==0||q.neck!==0||!finiteMatch(q.actualClavicle,q.calibratedClavicle)||!finiteMatch(q.actualScapula,q.calibratedScapula))return null;
  const e=q.elevation;if(!Number.isFinite(e)||e<a[0]||e>a.at(-1))return null;
  let l=0,r=a.length-1;while(l<=r){const i=(l+r)>>>1;if(e===a[i])return {lo:i,hi:i,t:0};if(e<a[i])r=i-1;else l=i+1}
  return {lo:r,hi:l,t:(e-a[r])/(a[l]-a[r])};
 }
 function pose(k,x,y){
  let ci=indexToChunk[k.lo],cj=indexToChunk[k.hi],i=(k.lo-m.chunks[ci].first)*n,j=(k.hi-m.chunks[cj].first)*n,vertices=new Float64Array(n);
  if(k.lo===k.hi)vertices.set(x.subarray(i,i+n));
  else for(let h=0;h<n;h++)vertices[h]=(1-k.t)*x[i+h]+k.t*y[j+h];
  return {vertices,faces:f.slice(),exactKnot:k.lo===k.hi,lo:a[k.lo],hi:a[k.hi],fraction:k.t,researchOnly:true,sourcePathSHA};
 }
 async function loadPose(q){
  const k=bracket(q);if(!k)return null;const i=indexToChunk[k.lo],j=indexToChunk[k.hi];
  const [x,y]=await Promise.all([chunk(i),chunk(j)]);
  return pose(k,x,y);
 }
 function peekPose(q){
  const k=bracket(q);if(!k)return null;const i=indexToChunk[k.lo],j=indexToChunk[k.hi];if(!cache.has(i)||!cache.has(j))return null;
  const x=touch(i,cache.get(i)),y=touch(j,cache.get(j));return pose(k,x,y);
 }
 return Object.freeze({loadPose,peekPose,supportsPose:q=>bracket(q)!==null,stats:()=>({cachedChunks:cache.size,pendingChunks:pending.size,supportedRange:[a[0],a.at(-1)],coordinateCount:n,faces:f.length,researchOnly:true})});
}
