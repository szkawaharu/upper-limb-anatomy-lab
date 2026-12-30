import fs from 'node:fs';import crypto from 'node:crypto';
const D='work2200render',r=JSON.parse(fs.readFileSync(D+'/visual-pair/receipt.json'));function typed(path,T){const b=fs.readFileSync(path);return new T(b.buffer,b.byteOffset,b.length/T.BYTES_PER_ELEMENT)}
const F=typed('work1730adaptexact/faces.u32',Uint32Array),rows=[];
for(const m of ['fixed','slide'])for(const a of [1.125,1.1875]){
 const ref=r.frames.find(x=>x.mode===m&&x.angle===a),P=typed(({0.8125:'work1830vertex/tent-pose-0.8125',0.828125:'work1930mid/prism-pose-0.828125',0.84375:'work1900higher/tent-pose-0.84375',0.875:'work1930bonefix875/prism-pose-0.875',0.9375:'work1930bonefix9375/prism-pose-0.9375',1.0546875:'work2100a1_0546875/prism-pose-1.0546875',1.1875:(m==='fixed'?'work2130higher/prism-pose-1.1875':'work2130bonefix/prism-pose-1.1875'),1.125:(m==='fixed'?'work2100forward/prism-pose-1.125':'work2100forwardfix/prism-pose-1.125'),1.0625:'work2000bonefix106/prism-pose-1.0625',0.75:(m==='fixed'?'work1730adaptexact/joint-pose-0.75':'work1730adaptexact/finalslide-pose-0.75')}[a])+'/'+m+'-decoded.bin',Float64Array),A=new Float64Array(P.length);
 for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;const u=[P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]],v=[P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]];const n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k];}
 const N=new Float32Array(P.length);for(let j=0;j<A.length;j+=3){const k=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let i=0;i<3;i++)N[j+i]=A[j+i]*k;}
 const sha=crypto.createHash('sha256').update(Buffer.from(N.buffer)).digest('hex');if(sha!==ref.normalSHA)throw Error('normal mismatch');rows.push({mode:m,angle:a,sha});
}
fs.writeFileSync(D+'/normal-proof-pair2200.json',JSON.stringify({rows,releaseReady:false},null,2));console.log(rows)
