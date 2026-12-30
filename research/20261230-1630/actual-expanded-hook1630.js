// Research-only same-body split high+low direct actual field rendering.
// Actual sampled source rig pose guard; no unsupported interpolation.
const qa1600ResLoc=gl.getAttribLocation(program,'qa1530Residual');if(qa1600ResLoc<0)throw Error('residual attr absent');
const qa1600OrigDraw=drawPart;
drawPart=function(g,q,p,c,a,k,skin=null){
 if(gl.getParameter(gl.CURRENT_PROGRAM)===program){
  if(g?.residualBuffer){if(skin)throw Error('unexpected skinned split draw');gl.bindBuffer(gl.ARRAY_BUFFER,g.residualBuffer);gl.enableVertexAttribArray(qa1600ResLoc);gl.vertexAttribPointer(qa1600ResLoc,3,gl.FLOAT,false,0,0);}
  else {gl.disableVertexAttribArray(qa1600ResLoc);gl.vertexAttrib3f(qa1600ResLoc,0,0,0);}
 }
 return qa1600OrigDraw(g,q,p,c,a,k,skin);
};
const qa1600Payload=new Map();let qa1600Low=null;
window.__qa1600={
 async load(){
  if(SOFTWARE||!gl.getExtension('OES_element_index_uint'))throw Error('native WebGL1 required');
  qa0730Manifest=await(await fetch('/payload/manifest.json')).json();
  for(const row of qa0730Manifest.rows){
   const hi=new Float32Array(await(await fetch('/payload/'+row.hi)).arrayBuffer()),lo=new Float32Array(await(await fetch('/payload/'+row.lo)).arrayBuffer());
   if(await sha1730(hi)!==row.highSHA||await sha1730(lo)!==row.lowSHA||hi.length!==lo.length)throw Error('split payload hash');
   if(!qa1430Indices){qa1430Indices=new Uint32Array(await(await fetch('/payload/'+row.f)).arrayBuffer());qa1430Raw=new Float64Array(hi.length);qa1430Normals=new Float32Array(hi.length);}
   if(await sha1730(qa1430Indices)!==row.fSHA)throw Error('index identity');
   const Z=new Float64Array(hi.length);for(let i=0;i<hi.length;i++){Z[i]=hi[i]+lo[i];if(lo[i]-(Z[i]-hi[i])!==0)throw Error('decoded sum changed');}
   if(await sha1730(Z)!==row.decodedSHA)throw Error('decoded exact geometry mismatch');
   const k=row.mode+'-'+row.angle;if(qa1600Payload.has(k))throw Error('duplicate');qa1600Payload.set(k,{row,hi,lo,Z,box:qa1430Box(Z)});
  }
  const first=qa1600Payload.values().next().value,bytes=first.hi.byteLength,vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer();qa1600Low=gl.createBuffer();
  for(const b of [vbo,nbo,qa1600Low]){gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferData(gl.ARRAY_BUFFER,bytes,gl.DYNAMIC_DRAW);}
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,qa1430Indices,gl.STATIC_DRAW);
  qa1430Dyn={vbo,nbo,ibo,count:qa1430Indices.length,indexType:gl.UNSIGNED_INT,box:first.box,residualBuffer:qa1600Low};if(gl.getError())throw Error('allocation');
  return {rows:qa1600Payload.size,indexUploadCount:1,positionBufferCount:1,normalBufferCount:1,residualBufferCount:1,bytesPerPosition:bytes,releaseReady:false};
 },
 async step(mode,angle,view,split=true){
  const p=qa1600Payload.get(mode+'-'+angle);if(!p)throw Error('unsupported payload');
  const t=performance.now(),N=qa1430TypedNormal(p.Z,qa1430Indices),normalMs=performance.now()-t,old=gl.bufferSubData,uploads=[];
  gl.bufferSubData=function(target,off,data,...rest){if(ArrayBuffer.isView(data))uploads.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,off,data,...rest)};
  let upload;
  try{upload=qa1430Upload(p.hi,N);const t1=performance.now();gl.bindBuffer(gl.ARRAY_BUFFER,qa1600Low);gl.bufferSubData(gl.ARRAY_BUFFER,0,p.lo);gl.finish();upload.residualMs=performance.now()-t1;}finally{gl.bufferSubData=old}
  const normalSHA=await sha1730(N);if(uploads.length!==3||await sha1730(uploads[0])!==p.row.highSHA||await sha1730(uploads[1])!==normalSHA||await sha1730(uploads[2])!==p.row.lowSHA||gl.getError())throw Error('actual split upload');
  if(split)qa1430Dyn.residualBuffer=qa1600Low;else delete qa1430Dyn.residualBuffer;qa1430Dyn.box=p.box;
  qa0730Meshes.set(angle+'-dynamic-lat',qa1430Dyn);
  const r=await __qa0730.frame(view,'dynamic',angle,90);return{mode,angle,view,split,highSHA:p.row.highSHA,lowSHA:p.row.lowSHA,decodedSHA:p.row.decodedSHA,normalSHA,indexSHA:p.row.fSHA,normalMs,upload,r};
 }
};
