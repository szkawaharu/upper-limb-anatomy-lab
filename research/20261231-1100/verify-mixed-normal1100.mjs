import fs from 'node:fs';import crypto from 'node:crypto';import assert from 'node:assert/strict';
const D=process.argv[2],source=process.argv[3],fixed=process.argv[4]||'part90-fixed',r=JSON.parse(fs.readFileSync(D+'/receipt.json'));
function typed(path,T){const b=fs.readFileSync(path);return new T(b.buffer,b.byteOffset,b.length/T.BYTES_PER_ELEMENT)}
const F=typed(fixed+'/fixed-faces.bin',Uint32Array),rows=[];
const fixedRec=JSON.parse(fs.readFileSync(fixed+'/receipt.json'));assert.equal(F.length,fixedRec.childFaces*3);
for(const mode of ['fixed','slide']){
 const ref=r.frames.find(x=>x.mode===mode&&x.angle===90),base=mode==='fixed'?fixed:source,
 P=typed(base+'/'+mode+'-decoded.bin',Float64Array),A=new Float64Array(P.length);
 const rec=JSON.parse(fs.readFileSync(base+'/receipt.json'));assert.equal(P.length,rec.vertices*3);assert.equal(rec.facesSHA,fixedRec.facesSHA);
 for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;const u=[P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]],v=[P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]];const n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k];}
 const N=new Float32Array(P.length);for(let j=0;j<A.length;j+=3){const k=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let i=0;i<3;i++)N[j+i]=A[j+i]*k;}
 const sha=crypto.createHash('sha256').update(Buffer.from(N.buffer)).digest('hex');assert.equal(sha,ref.normalSHA);rows.push({mode,angle:90,sha});
}
fs.writeFileSync(D+'/normal-proof.json',JSON.stringify({rows,releaseReady:false},null,2));console.log(rows)
