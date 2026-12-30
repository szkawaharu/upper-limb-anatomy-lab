import fs from 'node:fs';import crypto from 'node:crypto';
const D='work0330',r=JSON.parse(fs.readFileSync(D+'/actual-flow/receipt.json'));function typed(path,T){const b=fs.readFileSync(path);return new T(b.buffer,b.byteOffset,b.length/T.BYTES_PER_ELEMENT)}
const F=typed(D+'/payload/trap-faces.u32',Uint32Array),rows=[];
for(const ref of r.uploads){
 const P=typed((ref.mode==='candidate'?D+'/payload/trap-':D+'/flow-payload/'+ref.mode+'-')+ref.angle+'.f32',Float32Array),A=new Float64Array(P.length);
 for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;const u=[P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]],v=[P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]];const n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k];}
 const N=new Float32Array(P.length);for(let j=0;j<A.length;j+=3){const k=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let i=0;i<3;i++)N[j+i]=A[j+i]*k;}
 const sha=crypto.createHash('sha256').update(Buffer.from(N.buffer)).digest('hex');if(sha!==ref.normalSHA)throw Error('normal mismatch');rows.push({mode:ref.mode,angle:ref.angle,sha});
}
fs.writeFileSync(D+'/results/flow-actual0330-normal.json',JSON.stringify({rows,releaseReady:false},null,2));console.log(rows)
