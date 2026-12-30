// Research-only sample sequence, one persistent buffer and single index.
// No continuous interpolation and no product code modification.
window.__qa1430Sequence={
 async load(){
  if(SOFTWARE||!gl.getExtension('OES_element_index_uint'))throw Error('native WebGL1 required');
  const m=await(await fetch('/payload/manifest.json')).json();qa0730Manifest=m;
  const found=new Set();for(const r of m.rows){
   const key=r.angle+'-'+r.mode;const P=new Float32Array(await(await fetch('/payload/'+r.v)).arrayBuffer());
   if(await sha1730(P)!==r.vSHA||found.has(key))throw Error('exact sequence position identity');found.add(key);
   if(!qa1430Indices){qa1430Indices=new Uint32Array(await(await fetch('/payload/'+r.f)).arrayBuffer());qa1430Raw=new Float64Array(P.length);qa1430Normals=new Float32Array(P.length)}
   if(await sha1730(qa1430Indices)!==r.fSHA)throw Error('exact common index');
   qa1430Payload.set(key,{P,box:qa1430Box(P),positionSHA:r.vSHA,indexSHA:r.fSHA});
  }
  const first=qa1430Payload.values().next().value;const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,first.P.byteLength,gl.DYNAMIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,nbo);gl.bufferData(gl.ARRAY_BUFFER,first.P.byteLength,gl.DYNAMIC_DRAW);
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,qa1430Indices,gl.STATIC_DRAW);
  qa1430Dyn={vbo,nbo,ibo,count:qa1430Indices.length,indexType:gl.UNSIGNED_INT,box:first.box};
  if(gl.getError()!==0)throw Error('native allocation');
  return {payloads:found.size,indexUploadCount:1,positionBufferCount:1,normalBufferCount:1,indexSHA:await sha1730(qa1430Indices),releaseReady:false};
 },
 async step(view,mode,angle){
  const v=qa1430Payload.get(angle+'-'+mode);if(!v)throw Error('sample not present');
  const t=performance.now(),n=qa1430TypedNormal(v.P,qa1430Indices),normalMs=performance.now()-t;
  const positionSHA=await sha1730(v.P),normalSHA=await sha1730(n);if(positionSHA!==v.positionSHA)throw Error('position identity before upload');
  const upload=qa1430Upload(v.P,n);qa1430Dyn.box=v.box;qa0730Meshes.set(angle+'-dynamic-lat',qa1430Dyn);
  const r=await __qa0730.frame(view,'dynamic',angle,90);return {angle,mode,view,positionSHA,normalSHA,indexSHA:v.indexSHA,normalMs,upload,r};
 }
};
