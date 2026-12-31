// Independent high+low/triangles/normal replay and actual draw counts.
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const [D,P,phase]=process.argv.slice(2),r=JSON.parse(fs.readFileSync(D+'/receipt.json')),m=JSON.parse(fs.readFileSync(P+'/manifest.json')),H=b=>crypto.createHash('sha256').update(b).digest('hex'),T=(p,C)=>{const b=fs.readFileSync(p);return new C(b.buffer,b.byteOffset,b.length/C.BYTES_PER_ELEMENT)};
assert(r.complete&&!r.errors.length&&r.frames.length===({three:26,residual:40,freeze:18,humerus:18}[phase])&&r.uploads.length===m.rows.length&&!r.releaseReady);
const rows=[];
for(const a of m.rows){
 const hi=T(P+'/'+a.hi,Float32Array),lo=T(P+'/'+a.lo,Float32Array),F=T(P+'/'+a.f,Uint32Array),b=r.uploads.find(x=>x.mode===a.mode&&x.kind===a.kind);assert(b&&hi.length===a.vertices*3&&lo.length===hi.length&&F.length===a.faces*3);
 const Z=new Float64Array(hi.length);for(let i=0;i<Z.length;i++){Z[i]=hi[i]+lo[i];assert.equal(Z[i]-hi[i],lo[i])}
 for(const [v,key]of [[hi,'highSHA'],[lo,'lowSHA'],[F,'facesSHA'],[Z,'decodedSHA']])assert.equal(H(Buffer.from(v.buffer,v.byteOffset,v.byteLength)),a[key]);
 const A=new Float64Array(Z.length);for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3,u=[Z[b]-Z[a],Z[b+1]-Z[a+1],Z[b+2]-Z[a+2]],v=[Z[c]-Z[a],Z[c+1]-Z[a+1],Z[c+2]-Z[a+2]],n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k]}
 const N=new Float32Array(Z.length);for(let j=0;j<A.length;j+=3){const s=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let k=0;k<3;k++)N[j+k]=A[j+k]*s}
 const nh=H(Buffer.from(N.buffer));assert.equal(b.actualNormalSHA,nh);assert.equal(b.actualHighSHA,a.highSHA);assert.equal(b.actualLowSHA,a.lowSHA);assert.equal(b.actualFacesSHA,a.facesSHA);assert.equal(b.decodedSHA,a.decodedSHA);
 for(const row of r.frames.filter(x=>x.guard)){
   const needed=phase==='three'?(a.mode==='pose-135'||a.mode===row.mode):phase==='residual'?a.mode===row.mode:phase==='freeze'?(a.mode==='raw135'||a.mode==='pose-135'&&row.mode==='base135'||a.mode==='delt-freeze135'&&row.mode==='freeze135'):phase==='humerus'?(a.mode==='raw135'||a.mode==='pose-135'&&row.mode==='base135'||a.mode==='delt-gap135'&&row.mode==='gap135'||a.mode==='delt-clear135'&&row.mode==='clear135'):false;
   if(needed){let d=row.draws.find(x=>x.kind===a.kind);assert(d&&d.indexCount===F.length&&d.mode===row.mode)}
 }
 rows.push({mode:a.mode,kind:a.kind,normalSHA:nh,highSHA:a.highSHA,lowSHA:a.lowSHA,facesSHA:a.facesSHA,decodedSHA:a.decodedSHA})
}
fs.writeFileSync(D+'/normal-proof-actual-h30530.json',JSON.stringify({rows,releaseReady:false},null,2));
