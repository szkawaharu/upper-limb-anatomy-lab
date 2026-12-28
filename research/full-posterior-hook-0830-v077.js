
/* Closed raw source binding comparison with source geometry and coupling mask
 * fixed before pose. Draw only this posterior candidate in the same body. */
let qaRawOriginMode='ordinary',qaRawOriginDraws=[];const qaRawOldDraw=v73DrawMuscle,qaRawOriginBuffers={};
function qaRawExactGpu(raw,faces){
 const verts=Array.from({length:raw.length/3},(_,i)=>Array.from(raw.subarray(i*3,i*3+3))),m=mesh(verts,Array.from(faces));let up=[];const old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))up.push({target,raw:new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice(),type:data.constructor.name});return old.call(this,target,data,...args)};
 let g;try{g=gpu(m)}finally{gl.bufferData=old}
 if(up.length!==3||up[0].target!==gl.ARRAY_BUFFER||up[2].target!==gl.ELEMENT_ARRAY_BUFFER)throw Error('unexpected raw upload')
 const V=new Float32Array(up[0].raw.buffer),F=up[2].type==='Uint16Array'?Uint32Array.from(new Uint16Array(up[2].raw.buffer)):new Uint32Array(up[2].raw.buffer);
 if(V.length!==raw.length||!V.every((v,i)=>Object.is(v,raw[i]))||F.length!==faces.length||!F.every((v,i)=>v===faces[i]))throw Error('exact raw buffer upload mismatch');
 return {g,exact:true}
}
v73DrawMuscle=function(spec,m){
 if(spec.id==='v60DeltPost'&&qaRawOriginMode!=='ordinary'&&!v56DrawMirror&&v56Side==='right'){
  const g=qaRawOriginBuffers[qaRawOriginMode];if(!g)throw Error('missing raw research buffer');gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qaRawOriginDraws.push(qaRawOriginMode);return true;
 }
 return qaRawOldDraw(spec,m)
};

window.__qaFascialRaw={
 async prepare(rows){
  for(const g of Object.values(qaRawOriginBuffers)){gl.deleteBuffer(g.vbo);gl.deleteBuffer(g.nbo);gl.deleteBuffer(g.ibo)}
  const results=[];
  for(const row of rows){
   const raw=new Float32Array(Uint8Array.from(atob(row.v),c=>c.charCodeAt(0)).buffer),faces=new Uint32Array(Uint8Array.from(atob(row.f),c=>c.charCodeAt(0)).buffer);
   const H=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),x=>x.toString(16).padStart(2,'0')).join('');
   if(await H(raw)!==row.vSha||await H(faces)!==row.fSha||faces.some(i=>i>=raw.length/3))throw Error('payload mismatch');
   const u=qaRawExactGpu(raw,faces);qaRawOriginBuffers[row.mode]=u.g;results.push({mode:row.mode,vertices:raw.length/3,faces:faces.length/3,vSha:row.vSha,fSha:row.fSha,exactUpload:u.exact});
  }return results
 },
 async capture(mode,tint){qaRawOriginMode=mode;qaRawOriginDraws=[];const result=await __qaP53.capture(tint);qaRawOriginMode='ordinary';return {mode,tint,draws:qaRawOriginDraws.slice(),result}}
};