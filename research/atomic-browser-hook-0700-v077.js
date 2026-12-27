// Research-only real-browser stock-reference decode and whole-bracket admission.
// Does not publish, does not use raw corrected charts, does not change source anatomy.
let qa70Cache=null,qa70Cached=null,qa70Active=false,qa70Requested=null,qa70Admitted=null,qa70Pending=false,qa70Token=0,qa70Log=[],qa70Worker=null,qa70Delays=false,qa70Intercept=false;
const qa70OriginalPose=qa63Pose;
const qa70Hash=qa63Hash;
qa63Pose=function(d,e){
 if(!qa70Active)return qa70OriginalPose(d,e);
 if(!qa70Cached||qa70Cached.angle!==e)throw Error('precise offer not atomically admitted');
 const a=qa70Cached.left[d.id],b=qa70Cached.right[d.id],t=qa70Cached.t;if(!a||a.length!==d.xyz.length||b.length!==a.length)throw Error('bracket source mismatch');
 if(qa70Cached.lo===qa70Cached.hi)d.xyz.set(a);else for(let i=0;i<a.length;i++)d.xyz[i]=a[i]+(b[i]-a[i])*t;
 return {lo:qa70Cached.lo,hi:qa70Cached.hi,t};
};
function qa70Verify(r){
 for(const [id,d]of qa63Data){
  for(const [idx,buf]of [[r.lo,r.left[id]],[r.hi,r.right[id]]]){
   const n=d.vertices*3,a=new Uint32Array(buf.buffer,buf.byteOffset,buf.length),b=new Uint32Array(d.positions.buffer,d.positions.byteOffset+idx*n*4,n);
   for(let j=0;j<n;j++)if(a[j]!==b[j])throw Error('source bits mismatch '+id+' '+idx+' '+j);
  }
 }
 return true;
}
async function qa70Setup(){
 const t=performance.now(),ids=[...qa63Data.keys()],rowElements=ids.map(id=>qa63Data.get(id).vertices*3),N=rowElements.reduce((a,b)=>a+b),angles=qa63Data.get(ids[0]).angles,rows=[],files=new Map();
 const bytes=angles.length*N*4,width=2;
 for(let start=0;start<angles.length;start+=width){
  const count=Math.min(width,angles.length-start),w=new Uint32Array(count*N);
  for(let k=0;k<count;k++){let off=k*N;for(const id of ids){const d=qa63Data.get(id),n=d.vertices*3;w.set(new Uint32Array(d.positions.buffer,d.positions.byteOffset+(start+k)*n*4,n),off);off+=n}}
  const rawSHA=await qa70Hash(w),delta=w.slice();for(let k=delta.length-1;k>=N;k--)delta[k]^=delta[k-N];const u=new Uint8Array(delta.buffer),shuffle=new Uint8Array(u.length),M=delta.length;
  for(let j=0;j<M;j++)for(let k=0;k<4;k++)shuffle[k*M+j]=u[4*j+k];
  const data=new Uint8Array(await new Response(new Blob([shuffle]).stream().pipeThrough(new CompressionStream('deflate'))).arrayBuffer());
  const row={start,count,compressedBytes:data.length,compressedSHA:await qa70Hash(data),rawBytes:w.byteLength,rawSHA};rows.push(row);files.set(start,data)
 }
 const {atomicChartCache}=await import('/research/atomic-chart-cache-worker-0700-v077.mjs');
 qa70Worker=new Worker('/research/atomic-decode-worker-0700-v077.mjs',{type:'module'});let next=0;const jobs=new Map();
 qa70Worker.onmessage=ev=>{const x=ev.data,p=jobs.get(x.id);jobs.delete(x.id);if(!p)return;p.signal?.removeEventListener('abort',p.cancel);if(x.ok)p.resolve(x);else p.reject(Error(x.error))};
 qa70Worker.onerror=e=>{for(const p of jobs.values())p.reject(Error(e.message||'worker failed'));jobs.clear()};
 const decoder=(b,row,N,signal)=>new Promise((resolve,reject)=>{if(signal?.aborted){reject(Error('cancelled'));return}const id=++next,bytes=b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),cancel=()=>{jobs.delete(id);reject(Error('cancelled'))};jobs.set(id,{resolve,reject,signal,cancel});signal?.addEventListener('abort',cancel,{once:true});qa70Worker.postMessage({id,bytes,row,N},[bytes])});
 const read=async(row,signal)=>{if(qa70Delays)await new Promise((resolve,reject)=>{const at=setTimeout(resolve,row.start===0?120:30);if(signal.aborted){clearTimeout(at);reject(Error('cancelled'));return}signal.addEventListener('abort',()=>{clearTimeout(at);reject(Error('cancelled'))},{once:true})});return files.get(row.start).slice()};
 qa70Cache=atomicChartCache({ids,rowElements,angles,shards:{'2':rows}},width,read,{maxBlocks:3,decoder});
 return {setupMs:performance.now()-t,rawBytes:bytes,compressedBytes:rows.reduce((a,b)=>a+b.compressedBytes,0),rows,ids,angles,worker:true};
}
async function qa70Request(e,{prefetch=true}={}){
 const token=++qa70Token,begin=performance.now();qa70Requested=e;qa70Pending=true;
 const direction=qa70Admitted===null||e>=qa70Admitted?1:-1;
 const r=await qa70Cache.request(e,{prefetch,direction});let info={token,angle:e,status:r.status,ms:performance.now()-begin};
 if(token!==qa70Token){info.status='superseded';qa70Log.push(info);return info}
 qa70Pending=false;if(r.status!=='ready'){qa70Log.push(info);return info}
 info.bitsExact=qa70Verify(r);qa70Cached=r;qa70Active=true;qa70Admitted=e;qa63SetPose(e);if(Number.isInteger(e))$('elev').step='1';qa70Log.push(info);return info;
}
function qa70Input(ev){
 if(!qa70Intercept||ev.target!==$('elev'))return;
 if(ev.type==='change'){ev.stopImmediatePropagation();return}
 const e=Number(ev.target.value);
 ev.stopImmediatePropagation();
 if(qa70Admitted!==null)ev.target.value=String(qa70Admitted);
 qa70Request(e).catch(error=>qa70Log.push({status:'failed',error:String(error)}))
}
$('elev').addEventListener('input',qa70Input,true);$('elev').addEventListener('change',qa70Input,true);
window.__qa70={setup:qa70Setup,request:qa70Request,status(){return {active:qa70Active,requested:qa70Requested,admitted:qa70Admitted,pending:qa70Pending,source:qa63Data.size,stats:qa70Cache?.stats(),log:qa70Log.slice(),app:__qa63.state()}},plain(){qa70Active=false;qa70Intercept=false;qa63Mode='fast';for(const d of qa63Data.values())d.lastA=null},intercept(x){qa70Intercept=x},delay(x){qa70Delays=x},clear(){qa70Cache.clear();qa70Log=[];qa70Admitted=null},async idle(){await qa70Cache.idle()},close(){qa70Cache.close();qa70Worker.terminate();qa70Intercept=false;qa70Active=false}};
