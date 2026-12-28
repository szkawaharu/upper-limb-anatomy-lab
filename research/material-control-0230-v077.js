
/* Research only: actual stock runtime, alternative transport of source
   curve control points by dual-quaternion rigid transform interpolation.
   No rest binding, ownership, source shape, contact or normal path edits. */
function qa0230QM(a,b){return [a[3]*b[0]+a[0]*b[3]+a[1]*b[2]-a[2]*b[1],a[3]*b[1]-a[0]*b[2]+a[1]*b[3]+a[2]*b[0],a[3]*b[2]+a[0]*b[1]-a[1]*b[0]+a[2]*b[3],a[3]*b[3]-a[0]*b[0]-a[1]*b[1]-a[2]*b[2]]}
function qa0230DQ(a,b,p,t){
 const M=AnatomyMath;if(t<=0)return M.apply(a,p);if(t>=1)return M.apply(b,p);
 let q=a.q.slice(),r=b.q.slice(),ta=M.sub(a.p,M.qrot(q,a.rest)),tb=M.sub(b.p,M.qrot(r,b.rest)),d=qa0230QM([...ta,0],q).map(x=>.5*x),e=qa0230QM([...tb,0],r).map(x=>.5*x);
 if(q.reduce((z,x,i)=>z+x*r[i],0)<0){r=r.map(x=>-x);e=e.map(x=>-x)}
 let u=q.map((x,i)=>(1-t)*x+t*r[i]),v=d.map((x,i)=>(1-t)*x+t*e[i]),n=Math.hypot(...u);if(n<1e-8)throw Error('ambiguous quaternion');
 u=u.map(x=>x/n);v=v.map(x=>x/n);const uv=u.reduce((z,x,i)=>z+x*v[i],0);v=v.map((x,i)=>x-uv*u[i]);const trans=qa0230QM(v,[-u[0],-u[1],-u[2],u[3]]).slice(0,3).map(x=>2*x);
 return M.add(M.qrot(u,p),trans)
}
window.__qa0230Stage=function(ids){
 const M=AnatomyMath,out=[];
 for(const id of ids){
  const sp=V60_ALL.find(x=>x.id===id),m=v58Meshes.get(id),f=v73MuscleState(sp,m,'right');if(!f)throw Error('missing '+id);
  const B=f.binding,base=new Float32Array(B.rest.length),baseContact=new Float32Array(B.rest.length);
  for(let i=0;i<B.weights.length;i++){const p=B.rest.subarray(3*i,3*i+3),a=f.originAt?f.originAt(p):f.a,t=B.weights[i],q=M.mix(M.apply(a,p),M.apply(f.b,p),t);base.set(q,3*i);baseContact.set(t<=0||t>=1?q:ContactConstraint.project(p,q,t,f.contact),3*i)}
  const positioned=B.field.controls.map(c=>c.map((p,j)=>qa0230DQ(f.originAt?f.originAt(p):f.a,f.b,p,M.smooth(B.blendRange[0]+(B.blendRange[1]-B.blendRange[0])*j/3))));
  const variants={stock:MuscleDeformation.deform(f),linear:base,linearContact:baseContact,fanNoContact:MuscleDeformation.deform({...f,contact:null}),dqControls:MuscleDeformation.deform({...f,posed:positioned,nowFlat:Float32Array.from(positioned.flat(2))}),dqControlsNoContact:MuscleDeformation.deform({...f,posed:positioned,nowFlat:Float32Array.from(positioned.flat(2)),contact:null})};
  // A source-coherent partial curve blend, preserving original owner branches.
  for(const t of [.25,.5,.75]){const p=f.posed.map((c,i)=>c.map((q,j)=>M.mix(q,positioned[i][j],t)));variants['dqBlend'+t]=MuscleDeformation.deform({...f,posed:p,nowFlat:Float32Array.from(p.flat(2))})}
  out.push({id,rest:qa2330B64(B.rest),faces:qa2330B64(B.faces),weights:qa2330B64(B.weights),lane:qa2330B64(B.lane),material:qa2330B64(B.material),variants:Object.fromEntries(Object.entries(variants).map(([k,v])=>[k,qa2330B64(v)])),controls:B.field.controls.length,hasContact:!!f.contact,fieldMethod:B.fieldMethod,blendRange:B.blendRange});
 }
 return {fullPose:v56ReadPose(),bones:qa2230Bones(),rows:out}
};
