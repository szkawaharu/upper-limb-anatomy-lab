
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
 async prepare(def){
  const spec=V60_ALL.find(x=>x.id==='v60DeltPost'),m=v58Meshes.get(spec.id),orig=m.common;
  const raw=new Float32Array(qaOriginDecode(def.rawRestB64)),faces=new Uint32Array(qaOriginDecode(def.facesB64)),map=new Uint32Array(qaOriginDecode(def.mappingB64));
  if(await qaOriginHash(raw)!==def.rawRestSha||await qaOriginHash(faces)!==def.rawFacesSha||await qaOriginHash(map)!==def.clusterMapSha||map.length!==raw.length/3)throw Error('raw source mismatch');
  const rows=[];
  try{for(const name of ['legacy','core2','core5']){
   m.common=qaOriginModes[name];const f=v73MuscleState(spec,m,'right'),B=f.binding,M=AnatomyMath;const linear=new Float32Array(raw.length),rawWeights=new Float32Array(map.length);
   let origin=0,insertion=0,eo=0,ei=0;
   for(let i=0;i<map.length;i++){const p=raw.subarray(3*i,3*i+3),k=map[i],w=B.weights[k];if(k>=B.weights.length)throw Error('map index');rawWeights[i]=w;
    const fixed=w===0||w===1;const v=fixed?MuscleDeformation.point(f,p,w,B.lane[k],B.material[k]):ContactConstraint.project(p,M.mix(M.apply(f.a,p),M.apply(f.b,p),w),w,f.contact);linear.set(v,i*3);
    if(fixed){const rigid=M.apply(w===0?f.a:f.b,p);const d=Math.hypot(...Array.from(rigid,(v,j)=>v-linear[3*i+j]))/atlasScale;if(w===0){origin++;eo=Math.max(eo,d)}else{insertion++;ei=Math.max(ei,d)}}
   }const upload=qaRawExactGpu(linear,faces);qaRawOriginBuffers[name]=upload.g;const sha=await qaOriginHash(linear);
   rows.push({mode:name,sha,origin,insertion,maxOriginRigidErrorMm:eo,maxInsertionRigidErrorMm:ei,shape:qaOriginShape(raw,linear,faces),weightsSHA:await qaOriginHash(rawWeights),uploadExact:upload.exact,positionsB64:qaP53B64(linear),rawWeightsB64:qaP53B64(rawWeights)})
  }}finally{m.common=orig}return rows
 },
 async capture(mode,tint){qaRawOriginMode=mode;qaRawOriginDraws=[];const result=await __qaP53.capture(tint);qaRawOriginMode='ordinary';return {mode,tint,draws:qaRawOriginDraws.slice(),result}}
};
