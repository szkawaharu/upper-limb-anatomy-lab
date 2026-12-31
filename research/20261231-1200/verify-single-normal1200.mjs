import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const [D,P,mode]=process.argv.slice(2);assert(['fixed','slide'].includes(mode));
const r=JSON.parse(fs.readFileSync(D+'/receipt.json')),q=JSON.parse(fs.readFileSync(P+'/receipt.json'));
const T=(p,C)=>{const b=fs.readFileSync(p);return new C(b.buffer,b.byteOffset,b.length/C.BYTES_PER_ELEMENT)};
const F=T(P+'/'+mode+'-faces.bin',Uint32Array),X=T(P+'/'+mode+'-decoded.bin',Float64Array),A=new Float64Array(X.length);
assert.equal(F.length,q.childFaces*3);assert.equal(X.length,q.vertices*3);
for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;const u=[X[b]-X[a],X[b+1]-X[a+1],X[b+2]-X[a+2]],v=[X[c]-X[a],X[c+1]-X[a+1],X[c+2]-X[a+2]],n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k]}
const N=new Float32Array(X.length);for(let j=0;j<A.length;j+=3){const s=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let k=0;k<3;k++)N[j+k]=A[j+k]*s}
const sha=crypto.createHash('sha256').update(Buffer.from(N.buffer)).digest('hex');let draws=r.frames.filter(x=>x.mode===mode).concat((r.altFrames||[]).filter(x=>x.mode===mode),(r.returns||[]).filter(x=>x.mode===mode));assert(draws.length>0);for(const x of draws)assert.equal(x.normalSHA,sha);fs.writeFileSync(D+'/single-normal-proof.json',JSON.stringify({mode,sha,frames:draws.length,releaseReady:false},null,2));console.log(mode,sha,draws.length)
