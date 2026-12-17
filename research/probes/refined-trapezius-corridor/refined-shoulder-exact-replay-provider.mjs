/*
 * Guarded, exact station supplement for one recorded replay only.
 * Does not interpolate this sparse set or enable any normal app feature.
 */
import {fetchBoundedBytes} from './refined-shoulder-corridor-compact-provider.mjs';
const gzipSha="b3727b0f8f38a034893d8cbf44e138f9ee152315f686138160b95ffed145c312";
const center=[0.11323282780402956,2.1217030755785755,0.24135899973404323];
const scale=.00555, n=23187, bytes=n*24;
const stations=[
 [
  "13,59",
  "aa7e4b13c64583f6a47fd8933e2beda0b2003b3755c21ebf95f8ced21098c005"
 ],
 [
  "15,60",
  "980abe478e2fff3219ad7d3f579df7d5d19840a8b03bfdc48f17fe84e3728f42"
 ],
 [
  "16,60",
  "3f149d61e31ba4cf48d824958ab024bfb30d57a53bde2a1790f9bb6d8eae4c7d"
 ],
 [
  "17,61",
  "66a83e30af1cbb36731186d4f1cec244dda968d5f3673a235bc15b52c513df87"
 ],
 [
  "22,63",
  "dcb2e94d81bebb7c63b14163579fe34ce3030909a3ea54e83445e5931bee6b17"
 ],
 [
  "20,62",
  "078e9bbe269b257f0f6d206cc98febc30d434391ec2a129acbf20ac2433fc8ae"
 ],
 [
  "14,59",
  "ccc2e991fdfb075945ba0c21e51338a11b81a32394ef171c072d8cfabe331578"
 ]
];
const same=(a,b,n)=>Array.isArray(a)&&Array.isArray(b)&&a.length===n&&b.length===n&&a.every((v,i)=>Number.isFinite(v)&&Number.isFinite(b[i])&&Math.abs(v-b[i])<=1e-8);
const bone=(a,b)=>a&&b&&same(a.p,b.p,3)&&same(a.rest,b.rest,3)&&(same(a.q,b.q,4)||Array.isArray(b.q)&&same(a.q,b.q.map(x=>-x),4));
const gate=x=>x&&x.side==='right'&&x.backend==='validated-field'&&x.fieldSignature==='fnv1a32-6fa804f7'&&x.scale===scale
 &&x.sync===true&&x.regularRenderer===true&&x.neck===0&&x.axial===0&&bone(x.actualClavicle,x.calibratedClavicle)&&bone(x.actualScapula,x.calibratedScapula);
const sha=async(v,crypto)=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',v)),x=>x.toString(16).padStart(2,'0')).join('');
async function unzipExact(gzip,expected){
 const stream=new Blob([gzip]).stream().pipeThrough(new DecompressionStream('gzip'));const reader=stream.getReader(),wanted=new Uint8Array(expected);
 let p=0;
 try{for(;;){const x=await reader.read();if(x.done)break;if(p+x.value.length>expected){await reader.cancel();throw Error('station bundle oversized');}wanted.set(x.value,p);p+=x.value.length;}}
 finally{reader.releaseLock();}
 if(p!==expected)throw Error('station bundle truncated');
 return wanted;
}
export async function loadExactReplayStations({url,faces,load=fetchBoundedBytes,cryptoImpl=globalThis.crypto,gunzip=unzipExact}){
 if(!(faces instanceof Uint32Array)||faces.length!==139206||!cryptoImpl?.subtle)throw Error('topology must originate from the pinned corridor');
 const faceBytes=new Uint8Array(faces.length*4), fv=new DataView(faceBytes.buffer);
 for(let i=0;i<faces.length;i++)fv.setUint32(4*i,faces[i],true);
 if(await sha(faceBytes,cryptoImpl)!=='0cae72ca0aee75e4d6a596f043f64eb9d7280e788361014e9de33ef906413f61')throw Error('topology checksum mismatch');
 const b=await load(url,3*1024*1024);
 if(!(b instanceof Uint8Array)||b.length>3*1024*1024||await sha(b,cryptoImpl)!==gzipSha)throw Error('trusted replay bundle checksum mismatch');
 const d=await gunzip(b,stations.length*bytes);if(d.length!==stations.length*bytes)throw Error('invalid decoded station length');
 const map=new Map();let previous=null;
 for(let j=0;j<stations.length;j++){
  const [key,want]=stations[j],revision=d.slice(j*bytes,(j+1)*bytes);
  if(previous)for(let i=0;i<bytes;i++)revision[i]^=previous[i];
  if(await sha(revision,cryptoImpl)!==want)throw Error('decoded checksum mismatch for '+key);
  previous=revision;
  const r=new DataView(revision.buffer,revision.byteOffset,revision.byteLength),positions=new Float64Array(n*3);
  for(let k=0;k<positions.length;k++){
   const v=r.getFloat64(k*8,true);
   if(!Number.isFinite(v))throw Error('invalid station coordinate');
   positions[k]=v*scale+center[k%3];
  }
  map.set(key,Object.freeze({poseKey:key,positions,faces,diagnosticOnly:true,source:'exact-recorded-station'}));
 }
 return Object.freeze({peekPose(q){return gate(q)?map.get([q.elevation,q.plane].join(','))??null:null;}});
}
