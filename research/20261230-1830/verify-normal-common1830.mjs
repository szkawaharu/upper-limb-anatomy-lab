import fs from 'node:fs';import crypto from 'node:crypto';
const D='work1830',r=JSON.parse(fs.readFileSync(D+'/visual-common/receipt.json'));function typed(path,T){const b=fs.readFileSync(path);return new T(b.buffer,b.byteOffset,b.length/T.BYTES_PER_ELEMENT)}
const F=typed('work1730adaptexact/faces.u32',Uint32Array),rows=[];
for(const m of ['fixed','slide'])for(const a of [.5625,.625,.6875,.75]){
 const ref=r.frames.find(x=>x.mode===m&&x.angle===a),P=typed((a===.5625?'work1800lower/disjunctive-pose-0.5625':a===.625?'work1800bridge/disjunctive-pose-0.625':a===.6875?'work1800mid/disjunctive-pose-0.6875':(m==='fixed'?'work1730adaptexact/joint-pose-0.75':'work1730adaptexact/finalslide-pose-0.75'))+'/'+m+'-decoded.bin',Float64Array),A=new Float64Array(P.length);
 for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;const u=[P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]],v=[P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]];const n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k];}
 const N=new Float32Array(P.length);for(let j=0;j<A.length;j+=3){const k=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let i=0;i<3;i++)N[j+i]=A[j+i]*k;}
 const sha=crypto.createHash('sha256').update(Buffer.from(N.buffer)).digest('hex');if(sha!==ref.normalSHA)throw Error('normal mismatch');rows.push({mode:m,angle:a,sha});
}
fs.writeFileSync(D+'/normal-proof-common1830.json',JSON.stringify({rows,releaseReady:false},null,2));console.log(rows)
