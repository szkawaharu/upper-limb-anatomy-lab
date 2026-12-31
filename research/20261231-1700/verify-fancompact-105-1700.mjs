// Independent actual decoded position/index/normal and uploaded geometry
// identities for each of three 135 upper trap payloads. No device claim.
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const [D,P]=process.argv.slice(2),r=JSON.parse(fs.readFileSync(D+'/receipt.json')),m=JSON.parse(fs.readFileSync(P+'/manifest.json')),H=b=>crypto.createHash('sha256').update(b).digest('hex'),T=(p,C)=>{const b=fs.readFileSync(p);return new C(b.buffer,b.byteOffset,b.length/C.BYTES_PER_ELEMENT)};
assert(r.complete&&!r.errors.length&&r.frames.length===11&&r.uploads.length===4&&!r.releaseReady);
const rows=[];let fullNormal;const keep=T(P+'/fan-kept-original.u32',Uint32Array);
for(const a of m.rows){
 const hi=T(P+'/'+a.hi,Float32Array),lo=T(P+'/'+a.lo,Float32Array),F=T(P+'/'+a.f,Uint32Array),b=r.uploads.find(x=>x.mode===a.mode&&x.kind===a.kind);assert(b&&hi.length===a.vertices*3&&lo.length===hi.length&&F.length===a.faces*3);
 const Z=new Float64Array(hi.length);for(let i=0;i<Z.length;i++){Z[i]=hi[i]+lo[i];assert.equal(Z[i]-hi[i],lo[i])}
 for(const [v,key]of [[hi,'highSHA'],[lo,'lowSHA'],[F,'facesSHA'],[Z,'decodedSHA']])assert.equal(H(Buffer.from(v.buffer,v.byteOffset,v.byteLength)),a[key]);
 const A=new Float64Array(Z.length);for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3,u=[Z[b]-Z[a],Z[b+1]-Z[a+1],Z[b+2]-Z[a+2]],v=[Z[c]-Z[a],Z[c+1]-Z[a+1],Z[c+2]-Z[a+2]],n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k]}
 const N=new Float32Array(Z.length);for(let j=0;j<A.length;j+=3){const s=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let k=0;k<3;k++)N[j+k]=A[j+k]*s}
 if(a.mode==='full')fullNormal=N.slice();let used=N;if(a.mode==='preserved'){assert(fullNormal&&keep.length*3===N.length);used=new Float32Array(N.length);for(let i=0;i<keep.length;i++)for(let k=0;k<3;k++)used[3*i+k]=fullNormal[3*keep[i]+k];assert.equal(H(Buffer.from(used.buffer)),a.normalSHA);const given=T(P+'/'+a.normal,Float32Array);assert.deepEqual(used,given)}const nh=H(Buffer.from(used.buffer));assert.equal(b.actualNormalSHA,nh);assert.equal(b.actualHighSHA,a.highSHA);assert.equal(b.actualLowSHA,a.lowSHA);assert.equal(b.actualFacesSHA,a.facesSHA);assert.equal(b.decodedSHA,a.decodedSHA);
 for(const row of r.frames.filter(x=>x.angle===105&&(x.mode===a.mode||(['full','fan','preserved'].includes(x.mode)&&a.mode==='upperfit')))){const d=row.draws.find(x=>x.kind===a.kind);assert(d&&d.indexCount===F.length&&(d.mode===a.mode||a.mode==='upperfit'&&['full','fan','preserved'].includes(d.mode)))}
 rows.push({mode:a.mode,kind:a.kind,normalSHA:nh,highSHA:a.highSHA,lowSHA:a.lowSHA,facesSHA:a.facesSHA,decodedSHA:a.decodedSHA})
}
fs.writeFileSync(D+'/normal-fancompact-105-1700.json',JSON.stringify({scope:'Independent decoded geometry and uploaded normal/index hashes',rows,releaseReady:false},null,2));
