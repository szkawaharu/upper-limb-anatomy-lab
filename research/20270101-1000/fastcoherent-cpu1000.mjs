// Isolated Node numerical/CPU check, not native browser or device timing.
// Only sparse position+index arrays and 20 saved boundary interpolation rows.
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const P='../grid1000/sparse-payload/',H=a=>crypto.createHash('sha256').update(Buffer.from(a.buffer,a.byteOffset,a.byteLength)).digest('hex'),m=JSON.parse(fs.readFileSync(P+'manifest.json'));
const buf=(name,T)=>{const a=fs.readFileSync(P+name);return new T(Uint8Array.from(a).buffer)};
let qa1430Raw,qa1430Normals;
const s=fs.readFileSync('research/20261230-1430/typed-upload-hook1430.js','utf8'),fn=new Function('raw','normal','P','F',s.slice(s.indexOf('function qa1430TypedNormal('),s.indexOf('function qa1430Box(')).replaceAll('qa1430Raw','raw').replaceAll('qa1430Normals','normal')+';return qa1430TypedNormal(P,F);');
const ids=buf('fast-boundary-ids.u32',Uint32Array),corners=buf('fast-boundary-corners.u32',Uint32Array),weights=buf('fast-boundary-weights.f64',Float64Array);assert.equal(ids.length,20);assert(corners.every(x=>x<159926));
const rows=m.rows.slice(0,2).map(r=>{const hi=buf(r.hi,Float32Array),lo=buf(r.lo,Float32Array),F=buf(r.f,Uint32Array);assert.equal(H(hi),r.highSHA);assert.equal(H(lo),r.lowSHA);assert.equal(H(F),r.facesSHA);const Z=new Float64Array(hi.length);for(let i=0;i<hi.length;i++)Z[i]=hi[i]+lo[i];assert.equal(H(Z),r.decodedSHA);return {r,Z,F,raw:new Float64Array(Z.length),n:new Float32Array(Z.length)}});
const calc=(r,fast)=>{const N=fn(r.raw,r.n,r.Z,r.F);if(fast)for(let i=0;i<ids.length;i++){const a=corners[i*3]*3,b=corners[i*3+1]*3,c=corners[i*3+2]*3,q=ids[i]*3;for(let k=0;k<3;k++)N[q+k]=weights[i*3]*N[a+k]+weights[i*3+1]*N[b+k]+weights[i*3+2]*N[c+k]}return N};
const check=calc(rows[1],true).slice(),expected=buf('sparse135-fastcoherent-normal.bin',Float32Array);let max=0;for(let i=0;i<check.length;i++)max=Math.max(max,Math.abs(check[i]-expected[i]));assert(max<=1e-6);
const timers=[],modes=[['full-area',rows[0],false],['sparse-area',rows[1],false],['sparse-fastcoherent',rows[1],true]];
for(let i=0;i<42;i++){for(const [mode,r,fast] of i%2?modes.slice().reverse():modes){let t=performance.now();const n=calc(r,fast),ms=performance.now()-t;if(i>=6)timers.push({mode,ms});if(fast)assert.equal(H(n),H(check))}}
const med=a=>a.sort((x,y)=>x-y)[Math.floor(a.length/2)],timing=modes.map(([mode])=>({mode,medianMs:med(timers.filter(x=>x.mode===mode).map(x=>x.ms)),samples:36}));
const result={scope:'Isolated Node CPU computation, not browser or physical device timing.',maxComponentError:max,fastNormalSHA:H(check),independentExpectedSHA:H(expected),boundaryOverrideCount:ids.length,boundaryBytes:ids.byteLength+corners.byteLength+weights.byteLength,boundarySHA:{ids:H(ids),corners:H(corners),weights:H(weights)},timing,releaseReady:false};fs.writeFileSync('research/20270101-1000/fastcoherent-cpu1000.json',JSON.stringify(result,null,2));console.log(result)
