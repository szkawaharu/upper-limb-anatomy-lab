
const qaP53AltOrig=v73DrawMuscle;let qaP53AltMode='ordinary',qaP53AltBuffers={},qaP53AltHits=[];
v73DrawMuscle=function(spec,m){
 if(qaP53AltMode!=='ordinary'&&spec.id==='v60DeltPost'&&!v56DrawMirror&&v56Side==='right'){
  const g=qaP53AltBuffers[qaP53AltMode];if(!g)throw Error('missing diagnostic geometry');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qaP53AltHits.push(qaP53AltMode);return true
 }return qaP53AltOrig(spec,m)
};
const qaP53AltSha=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new Uint8Array(a.buffer,a.byteOffset,a.byteLength))),x=>x.toString(16).padStart(2,'0')).join('');
function qaP53AltGPU(raw,faces){
 const vertices=Array.from({length:raw.length/3},(_,i)=>Array.from(raw.subarray(i*3,i*3+3))),meshData=mesh(vertices,Array.from(faces));let uploads=[];
 const old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))uploads.push({target,raw:new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice(),type:data.constructor.name});return old.call(this,target,data,...args)};
 let g;try{g=gpu(meshData)}finally{gl.bufferData=old}
 const pos=uploads[0],index=uploads[2];if(uploads.length!==3||pos.target!==gl.ARRAY_BUFFER||index.target!==gl.ELEMENT_ARRAY_BUFFER)throw Error('unexpected upload order');
 const uploaded=new Float32Array(pos.raw.buffer),idx=index.type==='Uint16Array'?Uint32Array.from(new Uint16Array(index.raw.buffer)):new Uint32Array(index.raw.buffer);
 if(uploaded.length!==raw.length||!uploaded.every((x,i)=>Object.is(x,raw[i]))||idx.length!==faces.length||!idx.every((x,i)=>x===faces[i]))throw Error('source GPU upload mismatch');
 return {g,positionCount:uploaded.length,faceCount:idx.length/3,exact:true}
}
window.__qaP53Alt={
 async prepare(expected){
  qaP53AltMode='ordinary';
  const spec=V60_ALL.find(x=>x.id==='v60DeltPost'),m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right'),B=f.binding;
  if(f.originAt)throw Error('unexpected posterior origin function');
  const stock=MuscleDeformation.deform(f),linear=new Float32Array(stock.length);const M=AnatomyMath;
  for(let i=0;i<B.weights.length;i++){
   const w=B.weights[i],p=B.rest.subarray(3*i,3*i+3),q=M.mix(M.apply(f.a,p),M.apply(f.b,p),w),v=ContactConstraint.project(p,q,w,f.contact);
   linear.set(w===0||w===1?stock.subarray(i*3,i*3+3):v,i*3)
  }
  const hashes={positions:await qaP53AltSha(stock),rest:await qaP53AltSha(B.rest),faces:await qaP53AltSha(B.faces),weights:await qaP53AltSha(B.weights),linear:await qaP53AltSha(linear)};
  for(const k of ['positions','rest','faces','weights'])if(hashes[k]!==expected[k])throw Error('actual p53 source mismatch '+k+' '+hashes[k]);
  if(JSON.stringify(qaP53Bones())!==JSON.stringify(expected.bones))throw Error('actual bone mismatch');
  for(const g of Object.values(qaP53AltBuffers)){gl.deleteBuffer(g.vbo);gl.deleteBuffer(g.nbo);gl.deleteBuffer(g.ibo)}qaP53AltBuffers={};
  const aa=qaP53AltGPU(stock,B.faces),bb=qaP53AltGPU(linear,B.faces);qaP53AltBuffers.stock=aa.g;qaP53AltBuffers.linear=bb.g;delete aa.g;delete bb.g;
  return {hashes,stockUpload:aa,linearUpload:bb,contact:f.contact,fixedCount:Array.from(B.weights).filter(x=>x===0||x===1).length,raw:qaP53B64(linear),bone:qaP53Bones()}
 },
 async capture(mode,tint){
  qaP53AltMode=mode;qaP53AltHits=[];const result=await __qaP53.capture(tint);const hits=qaP53AltHits.slice();return {mode,tint,hits,result}
 }
};
