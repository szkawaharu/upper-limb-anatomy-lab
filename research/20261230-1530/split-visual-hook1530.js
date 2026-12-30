// Research-only GPU two-buffer coordinate representation, not a
// release implementation. This test splits existing exact F32 sample
// positions into a truncated high component and exact low residual.
// It deliberately exercises nonzero residual at verified actual rig
// samples without altering the mathematical sample geometry.
const qa1530ResidualLoc=gl.getAttribLocation(program,'qa1530Residual');
if(qa1530ResidualLoc<0)throw Error('split attr absent');
const qa1530OldDraw=drawPart;
drawPart=function(g,q,p,c,a,k,skin=null){
 if(gl.getParameter(gl.CURRENT_PROGRAM)===program){
  if(g?.residualBuffer){
   if(skin)throw Error('split precision on skinned draw is out of scope');
   gl.bindBuffer(gl.ARRAY_BUFFER,g.residualBuffer);gl.enableVertexAttribArray(qa1530ResidualLoc);gl.vertexAttribPointer(qa1530ResidualLoc,3,gl.FLOAT,false,0,0);
  }else{gl.disableVertexAttribArray(qa1530ResidualLoc);gl.vertexAttrib3f(qa1530ResidualLoc,0,0,0)}
 }
 return qa1530OldDraw(g,q,p,c,a,k,skin);
};
let qa1530Low=null,qa1530High=null,qa1530Rbo=null;
window.__qa1530Split={
 async load(){const r=await __qa1430Sequence.load(),v=qa1430Payload.values().next().value.P;
  qa1530High=new Float32Array(v.length);qa1530Low=new Float32Array(v.length);qa1530Rbo=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,qa1530Rbo);gl.bufferData(gl.ARRAY_BUFFER,v.byteLength,gl.DYNAMIC_DRAW);if(gl.getError())throw Error('residual allocation');
  return {...r,residualBufferCount:1,extraBytes:v.byteLength,shaderSplit:true};
 },
 async compare(angle,mode,view){
  const v=qa1430Payload.get(angle+'-'+mode);if(!v)throw Error('missing sample');
  const n=qa1430TypedNormal(v.P,qa1430Indices);
  delete qa1430Dyn.residualBuffer;qa1430Upload(v.P,n);qa1430Dyn.box=v.box;qa0730Meshes.set(angle+'-dynamic-lat',qa1430Dyn);
  const a=await __qa0730.frame(view,'dynamic',angle,90);
  const t=performance.now(),u=new Uint32Array(v.P.buffer,v.P.byteOffset,v.P.length),h=new Uint32Array(qa1530High.buffer);
  let nz=0,maxResidual=0;
  for(let i=0;i<u.length;i++){h[i]=u[i]&0xfffff000;qa1530Low[i]=v.P[i]-qa1530High[i];if(qa1530High[i]+qa1530Low[i]!==v.P[i])throw Error('split sample not exact');if(qa1530Low[i]!==0)nz++;maxResidual=Math.max(maxResidual,Math.abs(qa1530Low[i]))}
  const splitMs=performance.now()-t,highSHA=await sha1730(qa1530High),lowSHA=await sha1730(qa1530Low),received=[];
  const old=gl.bufferSubData;
  gl.bufferSubData=function(target,offset,data,...rest){if(ArrayBuffer.isView(data))received.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,offset,data,...rest)};
  let upload;try{
   upload=qa1430Upload(qa1530High,n);
   const t1=performance.now();gl.bindBuffer(gl.ARRAY_BUFFER,qa1530Rbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,qa1530Low);gl.finish();upload.residualMs=performance.now()-t1;
  }finally{gl.bufferSubData=old}
  if(received.length!==3||await sha1730(received[0])!==highSHA||await sha1730(received[2])!==lowSHA||await sha1730(received[1])!==await sha1730(n)||gl.getError())throw Error('split upload identity');
  qa1430Dyn.residualBuffer=qa1530Rbo;
  const b=await __qa0730.frame(view,'dynamic',angle,90);
  delete qa1430Dyn.residualBuffer;qa1430Upload(v.P,n);
  const c=await __qa0730.frame(view,'dynamic',angle,90);
  return {angle,mode,view,positionSHA:v.positionSHA,indexSHA:v.indexSHA,normalSHA:await sha1730(n),highSHA,lowSHA,nonzeroResidual:nz,maxResidual,exactReconstruction:true,splitMs,upload,a,b,c};
 }
};
