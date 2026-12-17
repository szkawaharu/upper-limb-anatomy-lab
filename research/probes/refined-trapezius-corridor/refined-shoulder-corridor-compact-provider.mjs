/* Test-only lazy provider for a pinned same-model shoulder corridor.
 * A null result ALWAYS means retain the ordinary visible trapezius path.
 * This module is not imported by the public renderer. */
const HEX=/^[0-9a-f]{64}$/;
const goodArray=(a,n)=>Array.isArray(a)&&a.length===n&&a.every(Number.isFinite);
const near=(a,b,n)=>goodArray(a,n)&&goodArray(b,n)&&a.every((x,i)=>Math.abs(x-b[i])<=1e-8);
function boneMatch(a,b){
 return Boolean(a&&b&&near(a.p,b.p,3)&&near(a.rest,b.rest,3)&&
   (near(a.q,b.q,4)||goodArray(b.q,4)&&near(a.q,b.q.map(x=>-x),4)));
}
const increasing=a=>a.every((v,i)=>Number.isFinite(v)&&(i===0||v>a[i-1]));
const fail=(c,m)=>{if(!c)throw new Error(m);};
async function digest(bytes,cryptoImpl){
 const r=new Uint8Array(await cryptoImpl.subtle.digest("SHA-256",bytes));
 return Array.from(r,x=>x.toString(16).padStart(2,"0")).join("");
}
async function boundedStream(stream,max){
 fail(stream&&max>0,"no readable response");
 const reader=stream.getReader(),parts=[];let n=0;
 try{
  for(;;){const x=await reader.read();if(x.done)break;
   fail(x.value instanceof Uint8Array,"invalid bytes");
   n+=x.value.length;
   if(n>max){await reader.cancel();throw new Error("payload too large");}
   parts.push(x.value);
  }
  const out=new Uint8Array(n);let k=0;
  for(const z of parts){out.set(z,k);k+=z.length;}
  return out;
 }finally{reader.releaseLock();}
}
export async function fetchBoundedBytes(url,max,opts={}){
 const a=await (opts.fetcher||fetch)(url,{signal:opts.signal,credentials:"same-origin",redirect:"error"});
 fail(a.ok,"asset fetch failed");
 const len=Number(a.headers.get("content-length"));
 fail(!Number.isFinite(len)||len<=max,"asset exceeds size limit");
 return boundedStream(a.body,max);
}
async function nativeGunzip(payload,max){
 fail(typeof DecompressionStream==="function","gzip stream unsupported");
 const s=new Blob([payload]).stream().pipeThrough(new DecompressionStream("gzip"));
 return boundedStream(s,max);
}
function validate(m){
 const compact=m.schema==="shoulder-corridor-probe-v2";
 fail((compact||m.schema==="shoulder-corridor-probe-v1")&&m.releaseEligible===false,"unexpected manifest schema");
 fail(m.fieldSignature==="fnv1a32-6fa804f7"&&m.scale===.00555&&goodArray(m.center,3),"unexpected model coordinate frame");
 fail(Number.isInteger(m.vertices)&&m.vertices>=3&&m.vertices<=100000&&Number.isInteger(m.triangles)&&m.triangles>=1&&m.triangles<=220000,"invalid topology size");
 const ft=m.topology,faceBytes=m.triangles*12;
 fail(ft?.file===(compact?"faces.u32le.gz":"faces.u32le")&&HEX.test(ft.sha256),"invalid face pin");
 if(compact)fail(HEX.test(ft.gzipSha256)&&Number.isInteger(ft.gzipBytes)&&ft.gzipBytes>0&&ft.gzipBytes<=faceBytes+65536,"invalid compressed face pin");
 fail(Array.isArray(m.elevations)&&increasing(m.elevations)&&m.elevations.length>=2&&m.elevations.length<=30,"bad elevation grid");
 fail(Array.isArray(m.rows)&&m.rows.length===m.elevations.length,"bad rows");
 const width=m.rows[0]?.length;
 fail(Number.isInteger(width)&&width>=2&&width<=30,"bad width");
 for(let i=0;i<m.rows.length;i++){
  const row=m.rows[i];
  fail(Array.isArray(row)&&row.length===width&&increasing(row.map(v=>v.plane)),"nonmonotone plane grid");
  for(let j=0;j<width;j++){
   const p=row[j];
   if(compact)fail(p.codec===(i===0&&j===0?"plain":"base-xor-byte-transpose"),"unrecognized pose encoding");
   fail(p.file===`pose-${i}-${j}.f64le.gz`&&HEX.test(p.gzipSha256)&&HEX.test(p.rawSha256)&&Number.isInteger(p.gzipBytes)&&p.gzipBytes>0&&p.gzipBytes<=24*m.vertices+65536,"bad pose pin");
  }
 }
}
function locate(m,e,p){
 if(!Number.isFinite(e)||!Number.isFinite(p)||e<m.elevations[0]||e>m.elevations.at(-1))return null;
 let i=m.elevations.findIndex((v,k)=>k<m.elevations.length-1&&v<=e&&e<=m.elevations[k+1]);
 if(i<0)return null;
 const u=(e-m.elevations[i])/(m.elevations[i+1]-m.elevations[i]);
 const L=m.rows[i],R=m.rows[i+1],ps=L.map((x,j)=>(1-u)*x.plane+u*R[j].plane);
 const j=ps.findIndex((x,k)=>k<ps.length-1&&x<=p&&p<=ps[k+1]);
 if(j<0)return null;
 const v=(p-ps[j])/(ps[j+1]-ps[j]);
 return {nodes:[L[j],L[j+1],R[j],R[j+1]],weight:[(1-u)*(1-v),(1-u)*v,u*(1-v),u*v],tile:[i,j]};
}
export async function createRefinedCorridorProvider({baseUrl,manifestSha256,load=fetchBoundedBytes,gunzip=nativeGunzip,cryptoImpl=globalThis.crypto,cacheFrames=6}){
 fail(typeof baseUrl==="string"&&HEX.test(manifestSha256)&&cryptoImpl?.subtle,"invalid configuration pin");
 fail(Number.isInteger(cacheFrames)&&cacheFrames>=4&&cacheFrames<=12,"invalid cache cap");
 const base=new URL(baseUrl);fail(["https:","http:"].includes(base.protocol),"invalid base scheme");
 fail(base.pathname.endsWith("/")&&!base.search&&!base.hash&&!base.username&&!base.password,"expected a clean directory URL");
 const read=(name,max)=>load(new URL(name,base),max);
 const raw=await read("manifest.json",131072);
 fail(raw instanceof Uint8Array&&raw.length<=131072&&await digest(raw,cryptoImpl)===manifestSha256,"manifest digest mismatch");
 const m=JSON.parse(new TextDecoder("utf-8",{fatal:true}).decode(raw));validate(m);
 const cache=new Map(),inflight=new Map(),bytes=m.vertices*24;
 const compact=m.schema==="shoulder-corridor-probe-v2",baseNode=m.rows[0][0];
 let topologyPromise=null,validatedFaces=null,anchorRawPromise=null;
 async function decompressPinned(p,max){
  const b=await read(p.file,p.gzipBytes);
  fail(b instanceof Uint8Array&&b.length===p.gzipBytes&&await digest(b,cryptoImpl)===p.gzipSha256,"compressed asset digest mismatch");
  const f=await gunzip(b,max);
  fail(f instanceof Uint8Array&&f.length===max,"expanded size mismatch");
  return f;
 }
 function anchorRaw(){
  return anchorRawPromise ||= (async()=>{
   const f=await decompressPinned(baseNode,bytes);
   fail(await digest(f,cryptoImpl)===baseNode.rawSha256,"base pose digest mismatch");
   return f;
  })().catch(e=>{anchorRawPromise=null;throw e;});
 }
 async function rawNode(p){
  if(compact&&p===baseNode)return anchorRaw();
  if(!compact)return decompressPinned(p,bytes);
  const [shuffled,anchor]=await Promise.all([decompressPinned(p,bytes),anchorRaw()]);
  const n=m.vertices*3,raw=new Uint8Array(bytes);
  for(let i=0;i<n;i++)for(let k=0;k<8;k++)raw[i*8+k]=shuffled[k*n+i]^anchor[i*8+k];
  return raw;
 }
 function topo(){
  return topologyPromise ||= (async()=>{
   const b=compact?await decompressPinned(m.topology,m.triangles*12):await read(m.topology.file,m.triangles*12);
   fail(b instanceof Uint8Array&&b.length===m.triangles*12&&await digest(b,cryptoImpl)===m.topology.sha256,"face asset digest mismatch");
   const dv=new DataView(b.buffer,b.byteOffset,b.byteLength),idx=new Uint32Array(m.triangles*3);
   for(let i=0;i<idx.length;i++){const v=dv.getUint32(i*4,true);fail(v<m.vertices,"face index out of range");idx[i]=v;}
   validatedFaces=idx;
   return idx;
  })().catch(e=>{topologyPromise=null;throw e;});
 }
 function remember(k,v){cache.delete(k);cache.set(k,v);while(cache.size>cacheFrames)cache.delete(cache.keys().next().value);}
 function node(p){
  if(cache.has(p.file)){const y=cache.get(p.file);remember(p.file,y);return Promise.resolve(y);}
  if(inflight.has(p.file))return inflight.get(p.file);
  const q=(async()=>{
   const f=await rawNode(p);
   fail(f instanceof Uint8Array&&f.length===bytes&&await digest(f,cryptoImpl)===p.rawSha256,"pose raw digest mismatch");
   const dv=new DataView(f.buffer,f.byteOffset,f.byteLength),a=new Float64Array(m.vertices*3);
   for(let i=0;i<a.length;i++){const v=dv.getFloat64(8*i,true);fail(Number.isFinite(v),"nonfinite pose coordinate");a[i]=v;}
   remember(p.file,a);
   return a;
  })().finally(()=>inflight.delete(p.file));
  inflight.set(p.file,q);
  return q;
 }
 const eligible=p=>p&&p.side==="right"&&p.fieldSignature===m.fieldSignature&&p.scale===m.scale&&
  p.backend==="validated-field"&&p.sync===true&&p.regularRenderer===true&&p.axial===0&&p.neck===0&&
  boneMatch(p.actualClavicle,p.calibratedClavicle)&&boneMatch(p.actualScapula,p.calibratedScapula);
 const requestShape=p=>eligible(p)?locate(m,p.elevation,p.plane):null;
 const activeNodes=shape=>shape.weight.flatMap((w,i)=>w===0?[]:[{w,p:shape.nodes[i]}]);
 function assemble(p,shape,active,buf,faces){
  const positions=new Float64Array(m.vertices*3);
  for(let i=0;i<positions.length;i++){
   let v=0;for(let k=0;k<active.length;k++)v+=active[k].w*buf[k][i];
   positions[i]=v*m.scale+m.center[i%3];
  }
  return Object.freeze({poseKey:`${p.elevation},${p.plane}`,tile:shape.tile,positions,faces,diagnosticOnly:true});
 }
 return Object.freeze({
  // Optional bounded data-only warmup for known integer support stations.
  // This neither receives a rig nor exposes geometry; render still requires
  // the unchanged actual/calibrated bone guard in loadPose and peekPose.
  async prepareExactStations(keys){
   if(!Array.isArray(keys)||!keys.length||keys.length>cacheFrames)return false;
   const unique=new Map();
   for(const key of keys){
    if(!Array.isArray(key)||key.length!==2||!key.every(Number.isSafeInteger))return false;
    const shape=locate(m,key[0],key[1]);if(!shape)return false;
    const active=activeNodes(shape);if(active.length!==1||active[0].w!==1)return false;
    unique.set(active[0].p.file,active[0].p);
   }
   try{
    await Promise.all([topo(),Promise.all([...unique.values()].map(node))]);
    return validatedFaces!==null&&[...unique.keys()].every(k=>cache.has(k));
   }catch(_){return false;}
  },
  // Read-only topology; caller must not mutate the shared faces array.
  // A cached frame avoids an asynchronous redraw gap. For a cold tile the
  // caller keeps ordinary visible anatomy and drops stale async results.
  peekPose(p){
   const shape=requestShape(p);if(!shape||!validatedFaces)return null;
   const active=activeNodes(shape),buf=active.map(x=>cache.get(x.p.file));
   if(buf.some(x=>!x))return null;
   active.forEach((x,k)=>remember(x.p.file,buf[k]));
   return assemble(p,shape,active,buf,validatedFaces);
  },
  async loadPose(p){
   const shape=requestShape(p);if(!shape)return null;
   try{
    const active=activeNodes(shape);
    const [faces,buf]=await Promise.all([topo(),Promise.all(active.map(x=>node(x.p)))]);
    return assemble(p,shape,active,buf,faces);
   }catch(_){return null;}
  }
 });
}
