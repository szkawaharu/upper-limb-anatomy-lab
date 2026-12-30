// Research-only same-index WebGL1 position/normal update. No production
// path modification and no interpolation beyond validated endpoints.
const qa1430Payload=new Map();let qa1430Dyn=null,qa1430Indices=null,qa1430Raw=null,qa1430Normals=null;
function qa1430TypedNormal(P,F){
 qa1430Raw.fill(0);
 for(let i=0;i<F.length;i+=3){
  const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;
  const ux=P[b]-P[a],uy=P[b+1]-P[a+1],uz=P[b+2]-P[a+2],vx=P[c]-P[a],vy=P[c+1]-P[a+1],vz=P[c+2]-P[a+2];
  const x=uy*vz-uz*vy,y=uz*vx-ux*vz,z=ux*vy-uy*vx;
  qa1430Raw[a]+=x;qa1430Raw[a+1]+=y;qa1430Raw[a+2]+=z;qa1430Raw[b]+=x;qa1430Raw[b+1]+=y;qa1430Raw[b+2]+=z;qa1430Raw[c]+=x;qa1430Raw[c+1]+=y;qa1430Raw[c+2]+=z;
 }
 for(let j=0;j<qa1430Raw.length;j+=3){
  const x=qa1430Raw[j],y=qa1430Raw[j+1],z=qa1430Raw[j+2],k=1/(Math.hypot(x,y,z)||1);
  qa1430Normals[j]=x*k;qa1430Normals[j+1]=y*k;qa1430Normals[j+2]=z*k;
 }
 return qa1430Normals;
}
function qa1430Box(v){const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(let i=0;i<v.length;i+=3)for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],v[i+k]);hi[k]=Math.max(hi[k],v[i+k])}return [lo,hi]}
function qa1430Upload(v,n){
 const t=performance.now();
 gl.bindBuffer(gl.ARRAY_BUFFER,qa1430Dyn.vbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,v);
 gl.bindBuffer(gl.ARRAY_BUFFER,qa1430Dyn.nbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,n);
 const submit=performance.now()-t;gl.finish();const finish=performance.now()-t;
 if(gl.getError()!==0)throw Error('dynamic upload error');
 return {submitMs:submit,finishMs:finish};
}
window.__qa1430={
 async load(){
  if(SOFTWARE||!gl.getExtension('OES_element_index_uint'))throw Error('native WebGL1 required');
  const m=qa0730Manifest;
  const result=[];
  for(const r of m.rows){
   const P=new Float32Array(await(await fetch('/payload/'+r.v)).arrayBuffer()),F=new Uint32Array(await(await fetch('/payload/'+r.f)).arrayBuffer());
   if(await sha1730(P)!==r.vSHA||await sha1730(F)!==r.fSHA)throw Error('payload identity');
   const key=r.angle+'-'+r.mode;
   if(!qa1430Indices){qa1430Indices=F;qa1430Raw=new Float64Array(P.length);qa1430Normals=new Float32Array(P.length)}
   if(await sha1730(qa1430Indices)!==r.fSHA)throw Error('index identity');
   const t=performance.now(),typed=qa1430TypedNormal(P,F).slice(),typedMs=performance.now()-t;
   // Legacy exactly same source-array construction and face accumulation.
   const t1=performance.now(),points=Array.from({length:r.vertices},(_,i)=>[P[3*i],P[3*i+1],P[3*i+2]]),legacy=mesh(points,Array.from(F)),legacyN=new Float32Array(legacy.normals.flat()),legacyMs=performance.now()-t1;
   const th=await sha1730(typed),lh=await sha1730(legacyN);
   if(th!==lh)throw Error('typed normal does not exactly match legacy '+key);
   const box=qa1430Box(P);
   qa1430Payload.set(key,{P,F,typed,box,positionSHA:r.vSHA,normalSHA:th});
   result.push({key,typedSHA:th,legacySHA:lh,typedMs,legacyMs,positionSHA:r.vSHA,indexSHA:r.fSHA});
  }
  const first=qa1430Payload.values().next().value;
  const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,first.P.byteLength,gl.DYNAMIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,nbo);gl.bufferData(gl.ARRAY_BUFFER,first.typed.byteLength,gl.DYNAMIC_DRAW);
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,qa1430Indices,gl.STATIC_DRAW);
  qa1430Dyn={vbo,nbo,ibo,count:qa1430Indices.length,indexType:gl.UNSIGNED_INT,box:first.box};
  if(gl.getError()!==0)throw Error('dynamic allocation error');
  const timing=[],rows=[...qa1430Payload.values()];let last;
  for(let i=0;i<32;i++){const row=rows[i%rows.length];let t=performance.now();const n=qa1430TypedNormal(row.P,qa1430Indices);const normalMs=performance.now()-t;const upload=qa1430Upload(row.P,n);if(i>=4)timing.push({normalMs,...upload,combinedMs:normalMs+upload.finishMs});last=row}
  if(await sha1730(qa1430Normals)!==last.normalSHA)throw Error('normal buffer identity after repeat');
  return {rows:result,timing,indexUploadCount:1,positionBufferCount:1,normalBufferCount:1,normalAndPositionBytes:first.P.byteLength*2,releaseReady:false};
 },
 async compare(view,mode,angle){
  const row=qa1430Payload.get(angle+'-'+mode);if(!row)throw Error('no validated endpoint row');
  const a=await __qa0730.frame(view,mode,angle,90);
  const t=performance.now(),n=qa1430TypedNormal(row.P,qa1430Indices);const normalMs=performance.now()-t;
  if(await sha1730(n)!==row.normalSHA)throw Error('normal identity');
  const upload=qa1430Upload(row.P,n);qa1430Dyn.box=row.box;
  qa0730Meshes.set(angle+'-dynamic-lat',qa1430Dyn);
  const b=await __qa0730.frame(view,'dynamic',angle,90);
  return {angle,mode,view,a,b,normalMs,upload,positionSHA:row.positionSHA,normalSHA:row.normalSHA};
 }
};
