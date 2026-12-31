import fs from 'node:fs';import assert from 'node:assert/strict';
const P=process.argv[2],T=(f,C)=>{const b=fs.readFileSync(P+'/'+f);return new C(b.buffer,b.byteOffset,b.length/C.BYTES_PER_ELEMENT)};
const hi=T('full-v59TrapMiddle-hi.bin',Float32Array),lo=T('full-v59TrapMiddle-lo.bin',Float32Array),F=T('full-v59TrapMiddle-f.u32',Uint32Array),keep=T('fan-kept-original.u32',Uint32Array),fh=T('fan-v59TrapMiddle-hi.bin',Float32Array),fl=T('fan-v59TrapMiddle-lo.bin',Float32Array),Z=new Float64Array(hi.length);for(let i=0;i<hi.length;i++)Z[i]=hi[i]+lo[i];
const A=new Float64Array(Z.length);for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3,u=[Z[b]-Z[a],Z[b+1]-Z[a+1],Z[b+2]-Z[a+2]],v=[Z[c]-Z[a],Z[c+1]-Z[a+1],Z[c+2]-Z[a+2]],n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k]}
const N=new Float32Array(keep.length*3);for(let i=0;i<keep.length;i++){let j=3*keep[i];const s=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let k=0;k<3;k++){assert.equal(hi[j+k],fh[3*i+k]);assert.equal(lo[j+k],fl[3*i+k]);N[3*i+k]=A[j+k]*s}}
fs.writeFileSync(P+'/preserved-normal.f32',Buffer.from(N.buffer))
