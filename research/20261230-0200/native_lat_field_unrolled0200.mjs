// Research-only evaluator of the exact verified reserve8 p90 field, 87–90°.
// No invented attachments, no clamping outside the chart, no production hook.
// d.{Y,W,X,pins,owners,sourceIndex,sourceFloat32,...} typed arrays,
// each sparse delta {index,velocity} or {index,static/velocity}.
const S=.00555;
function mat(q){
 const n=Math.hypot(...q),x=q[0]/n,y=q[1]/n,z=q[2]/n,w=q[3]/n;
 return [1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)];
}
const mul=(m,x,y,z)=>[m[0]*x+m[1]*y+m[2]*z,m[3]*x+m[4]*y+m[5]*z,m[6]*x+m[7]*y+m[8]*z];
function addSparse(out,index,vel,scale){
 if(scale===0)return;
 for(let n=0;n<index.length;n++){const i=3*index[n],j=3*n;out[i]+=scale*vel[j];out[i+1]+=scale*vel[j+1];out[i+2]+=scale*vel[j+2]}
}
export function evaluateNativeLat(d,bones,angle,scratch=null){
 if(!(angle>=87&&angle<=90&&Number.isFinite(angle)))throw Error('native p90 field only validated numerically inside 87–90');
 const n=d.Y.length/3,C=new Float64Array(24),R=[],baseR=[];
 for(const [j,k] of ['scapula','humerus'].entries()){
  const b=bones[k],b0=d.bones90[k];if(!b||!b0)throw Error('missing calibrated bone '+k);
  const q=mat(b.q),q0=mat(b0.q),c=b0.rest.map(v=>v/S),rest=b.rest.map(v=>v/S),p=b.p.map(v=>v/S),p0=b0.p.map(v=>v/S);
  const o=mul(q,c[0]-rest[0],c[1]-rest[1],c[2]-rest[2]),base=12*j;for(let i=0;i<3;i++)C[base+i]=o[i]+p[i]-p0[i];
  for(let u=0;u<3;u++)for(let v=0;v<3;v++)C[base+3+u*3+v]=q[v*3+u]-q0[v*3+u];
  R.push({q,rest,p});baseR.push(q0)
 }
 const out=scratch?.f64?.length===d.Y.length?scratch.f64:new Float64Array(d.Y.length),t=90-angle;
 const W=d.W,Y=d.Y;
 const [c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11,c12,c13,c14,c15,c16,c17,c18,c19,c20,c21,c22,c23]=C;
 // Fixed eight-term order, same double arithmetic as previous loop.
 for(let i=0,j=0,k=0;i<n;i++,j+=3,k+=8){
  const w0=W[k],w1=W[k+1],w2=W[k+2],w3=W[k+3],w4=W[k+4],w5=W[k+5],w6=W[k+6],w7=W[k+7];
  const x=w0*c0+w1*c3+w2*c6+w3*c9+w4*c12+w5*c15+w6*c18+w7*c21;
  const y=w0*c1+w1*c4+w2*c7+w3*c10+w4*c13+w5*c16+w6*c19+w7*c22;
  const z=w0*c2+w1*c5+w2*c8+w3*c11+w4*c14+w5*c17+w6*c20+w7*c23;
  out[j]=Y[j]+x;out[j+1]=Y[j+1]+y;out[j+2]=Y[j+2]+z
 }
 addSparse(out,d.D.index,d.D.velocity,t);
 for(let i=0;i<d.pins.length;i++){
  const v=d.pins[i],j=3*v,owner=d.owners[i];
  if(owner===0){out[j]=d.X[j];out[j+1]=d.X[j+1];out[j+2]=d.X[j+2];continue}
  const {q,rest,p}=R[owner-1];const v0=mul(q,d.X[j]-rest[0],d.X[j+1]-rest[1],d.X[j+2]-rest[2]);
  out[j]=v0[0]+p[0];out[j+1]=v0[1]+p[1];out[j+2]=v0[2]+p[2]
 }
 addSparse(out,d.r3.index,d.r3.static,1);addSparse(out,d.r3.index,d.r3.velocity,t);
 const s=Math.max(0,89-angle)**2;addSparse(out,d.e2.index,d.e2.velocity,s);addSparse(out,d.e3.index,d.e3.velocity,s);addSparse(out,d.r4.index,d.r4.velocity,t);
 const a=Math.max(0,88-angle),tau=.0625,ramp=a<=tau?a*a/(2*tau):a-tau/2,local=4*Math.max(0,87.5-angle)**2;
 if(ramp){let k=d.bulkOffset*3;for(let j=0;j<d.bulk.length;j++)out[k+j]+=ramp*d.bulk[j]}
 addSparse(out,d.e87.index,d.e87.velocity,ramp);addSparse(out,d.r5.index,d.r5.velocity,ramp);addSparse(out,d.r6.index,d.r6.velocity,local);addSparse(out,d.r8.index,d.r8.velocity,ramp);
 const full=scratch?.f32?.length===d.sourceFloat32.length?scratch.f32:new Float32Array(d.sourceFloat32.length);full.set(d.sourceFloat32);
 for(let i=0;i<n;i++){const j=3*i,k=3*d.sourceIndex[i];full[k]=out[j]*S;full[k+1]=out[j+1]*S;full[k+2]=out[j+2]*S}
 return {f64:out,f32:full};
}
// Exact same face order, area-weighted accumulation, Math.hypot normalization
// as ordinary mesh(), but typed buffers reused rather than allocating arrays.
export function nativeLatNormals(positions,faces,scratch=null){
 const a=scratch?.acc?.length===positions.length?scratch.acc:new Float64Array(positions.length),n=scratch?.normals?.length===positions.length?scratch.normals:new Float32Array(positions.length);a.fill(0);
 for(let k=0;k<faces.length;k+=3){
  const i=faces[k]*3,j=faces[k+1]*3,l=faces[k+2]*3;
  const ax=positions[j]-positions[i],ay=positions[j+1]-positions[i+1],az=positions[j+2]-positions[i+2],bx=positions[l]-positions[i],by=positions[l+1]-positions[i+1],bz=positions[l+2]-positions[i+2];
  const x=ay*bz-az*by,y=az*bx-ax*bz,z=ax*by-ay*bx;
  a[i]+=x;a[i+1]+=y;a[i+2]+=z;a[j]+=x;a[j+1]+=y;a[j+2]+=z;a[l]+=x;a[l+1]+=y;a[l+2]+=z;
 }
 for(let i=0;i<a.length;i+=3){const v=1/(Math.hypot(a[i],a[i+1],a[i+2])||1);n[i]=a[i]*v;n[i+1]=a[i+1]*v;n[i+2]=a[i+2]*v}
 return {acc:a,normals:n};
}
