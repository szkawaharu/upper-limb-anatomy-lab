/** Independent normal and byte identity for two separate raw meshes
 * rendered simultaneously in the measured same body. No device claim. */
import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const [D,LP,SP,mode]=process.argv.slice(2);const report=JSON.parse(fs.readFileSync(D+'/receipt.json'));assert.equal(report.mode,mode);
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),T=(p,C)=>{const b=fs.readFileSync(p);return new C(b.buffer,b.byteOffset,b.length/C.BYTES_PER_ELEMENT)};
function normal(P,k){
 const q=JSON.parse(fs.readFileSync(P+'/receipt.json')),F=T(P+'/'+k+'-faces.bin',Uint32Array),X=T(P+'/'+k+'-decoded.bin',Float64Array),A=new Float64Array(X.length);
 assert.equal(F.length,q.childFaces*3);assert.equal(X.length,q.vertices*3);assert.equal(H(Buffer.from(X.buffer,X.byteOffset,X.byteLength)),q.decodedSHA);
 for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3,u=[X[b]-X[a],X[b+1]-X[a+1],X[b+2]-X[a+2]],v=[X[c]-X[a],X[c+1]-X[a+1],X[c+2]-X[a+2]],n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k]}
 const N=new Float32Array(X.length);for(let j=0;j<A.length;j+=3){const s=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let k=0;k<3;k++)N[j+k]=A[j+k]*s}
 return {q,sha:H(Buffer.from(N.buffer))};
}
const l=normal(LP,mode),s=normal(SP,'serratus');assert.equal(report.load.serratus.actualNormalSHA,s.sha);
for(const a of [...report.frames,report.returns]){
 assert.equal(a.normalSHA,l.sha);assert.equal(a.highSHA,l.q.highSHA);assert.equal(a.lowSHA,l.q.lowSHA);assert.equal(a.indexSHA,l.q.facesSHA);assert.equal(a.decodedSHA,l.q.decodedSHA);
 if(a.serratusActive){assert.equal(a.serratus.actualNormalSHA,s.sha);assert.equal(a.serratus.actualHighSHA,s.q.highSHA);assert.equal(a.serratus.actualLowSHA,s.q.lowSHA);assert.equal(a.serratus.actualIndexSHA,s.q.facesSHA);assert.equal(a.serratus.decodedSHA,s.q.decodedSHA);}else assert.equal(a.serratus,null);
}
fs.writeFileSync(D+'/normal-proof1300.json',JSON.stringify({mode,latNormalSHA:l.sha,serratusNormalSHA:s.sha,frames:report.frames.length+1,releaseReady:false},null,2));
