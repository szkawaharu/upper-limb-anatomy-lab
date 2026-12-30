import fs from 'node:fs';import crypto from 'node:crypto';
const D='work0600',kind=process.argv[2],base=kind==='coupled'?'coupled-render-payload':'render-payload',r=JSON.parse(fs.readFileSync(D+'/actual-'+kind+'/receipt.json')),m=JSON.parse(fs.readFileSync(D+'/'+base+'/'+kind+'-manifest0600.json'));
function typed(path,T){const b=fs.readFileSync(path);return new T(b.buffer,b.byteOffset,b.length/T.BYTES_PER_ELEMENT)}
const rows=[];
for(const u of r.uploads){
 const q=m.rows.find(x=>x.angle===u.angle&&x.kind===u.kind&&JSON.stringify(x.modes)===JSON.stringify(u.modes));if(!q)throw Error('missing manifest');const F=typed(D+'/'+base+'/'+q.facesFile,Uint32Array),P=typed(D+'/'+base+'/'+q.file,Float32Array),A=new Float64Array(P.length);
 for(let i=0;i<F.length;i+=3){const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;const u=[P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]],v=[P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]];const n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(const j of [a,b,c])for(let k=0;k<3;k++)A[j+k]+=n[k];}
 const N=new Float32Array(P.length);for(let j=0;j<A.length;j+=3){const k=1/(Math.hypot(A[j],A[j+1],A[j+2])||1);for(let i=0;i<3;i++)N[j+i]=A[j+i]*k;}
 const sha=crypto.createHash('sha256').update(Buffer.from(N.buffer)).digest('hex');if(sha!==u.normalSHA)throw Error('normal mismatch');rows.push({kind:u.kind,angle:u.angle,modes:u.modes,sha});
}
fs.writeFileSync(D+'/results/actual-'+kind+'0600-normal.json',JSON.stringify({rows,releaseReady:false},null,2));console.log(rows.length)
