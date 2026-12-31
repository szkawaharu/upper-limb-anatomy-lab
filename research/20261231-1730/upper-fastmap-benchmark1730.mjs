import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {performance} from 'node:perf_hooks';
const P='../grid1730/upper-fastmap1730',H=x=>crypto.createHash('sha256').update(Buffer.from(x.buffer,x.byteOffset,x.byteLength)).digest('hex'),T=(f,C)=>{const b=fs.readFileSync(P+'/'+f);return new C(b.buffer,b.byteOffset,b.length/C.BYTES_PER_ELEMENT)},m=JSON.parse(fs.readFileSync(P+'/manifest.json')),o=T('owner.u8',Uint8Array),rows=[];
function map(J,W,D,hi,lo,V){
 for(let i=0,j=0,k=0;i<J.length;i+=4,j+=3){let a=3*J[i],b=3*J[i+1],c=3*J[i+2],d=3*J[i+3],w0=W[i],w1=W[i+1],w2=W[i+2],w3=W[i+3];
 for(let t=0;t<3;t++){const z=.00555*(w0*D[a+t]+w1*D[b+t]+w2*D[c+t]+w3*D[d+t]);hi[j+t]=z;lo[j+t]=z-hi[j+t];V[j+t]=hi[j+t]+lo[j+t]}}
}
function normals(V,F,A,N){
 A.fill(0);for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3,ux=V[b]-V[a],uy=V[b+1]-V[a+1],uz=V[b+2]-V[a+2],vx=V[c]-V[a],vy=V[c+1]-V[a+1],vz=V[c+2]-V[a+2],x=uy*vz-uz*vy,y=uz*vx-ux*vz,z=ux*vy-uy*vx;for(const j of [a,b,c]){A[j]+=x;A[j+1]+=y;A[j+2]+=z}}
 for(let j=0;j<A.length;j+=3){const s=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);N[j]=A[j]*s;N[j+1]=A[j+1]*s;N[j+2]=A[j+2]*s}
}
let checksum=0;
for(const a of m.rows){
 const {angle,mode,vertices,faces}=a,J=T(mode+'-j.u32',Uint32Array),W=T(mode+'-w.f64',Float64Array),F=T(angle+'-'+mode+'-faces.bin',Uint32Array),D=T(angle+'-field.f64',Float64Array),refH=T(angle+'-'+mode+'-hi.bin',Float32Array),refL=T(angle+'-'+mode+'-lo.bin',Float32Array),refV=T(angle+'-'+mode+'-decoded.bin',Float64Array);
 assert.equal(J.length,4*vertices);assert.equal(F.length,3*faces);assert.equal(H(refH),a.sha.hi);assert.equal(H(refL),a.sha.lo);assert.equal(H(refV),a.sha.decoded);
 const hi=new Float32Array(vertices*3),lo=new Float32Array(vertices*3),V=new Float64Array(vertices*3),A=new Float64Array(vertices*3),N=new Float32Array(vertices*3),ms=[],mapMs=[],normalMs=[];
 for(let j=0;j<5;j++){map(J,W,D,hi,lo,V);normals(V,F,A,N)}
 for(let j=0;j<12;j++){const t=performance.now();map(J,W,D,hi,lo,V);const b=performance.now();normals(V,F,A,N);const c=performance.now();mapMs.push(b-t);normalMs.push(c-b);ms.push(c-t);checksum+=N[j]}
 let hiDiff=0,loDiff=0,pinHiDiff=0,pinLoDiff=0,maxErr=0,exact=0;
 for(let i=0;i<V.length;i++){if(hi[i]!==refH[i])hiDiff++;if(lo[i]!==refL[i])loDiff++;if(i<3*o.length&&o[Math.floor(i/3)]!==0){if(hi[i]!==refH[i])pinHiDiff++;if(lo[i]!==refL[i])pinLoDiff++}const e=Math.abs(V[i]-refV[i]);if(e===0)exact++;maxErr=Math.max(maxErr,e)}
 const stat=x=>{x=x.slice().sort((a,b)=>a-b);return {median:x[Math.floor(x.length/2)],p95:x[Math.ceil(.95*x.length)-1]}};
 rows.push({angle,mode,vertices,faces,hiDiff,loDiff,pinHiDiff,pinLoDiff,exactComponents:exact,maxErrorMm:maxErr/.00555,mapMs:stat(mapMs),normalsMs:stat(normalMs),totalMs:stat(ms),matchesExactBytes:hiDiff===0&&loDiff===0});
}
console.log(JSON.stringify({scope:'Local Node typed array arithmetic + normals only, no browser / GPU / physical device; byte mismatch prevents adopting exact candidate. Measured 12 warm iterations per snapshot.',rows,checksum,releaseReady:false},null,2));
