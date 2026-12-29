/* Research-only actual same-body injection of exact alternative material arrays. */
const qaFieldOrig=v73DrawMuscle;let qaFieldMode=null;const qaFieldGeoms=new Map();
v73DrawMuscle=function(spec,m){
 if(!qaFieldMode||v56DrawMirror||!qaGapPec.has(spec.id)||(qaGapIsSolo()&&!qaGapSelected(spec.id)))return qaFieldOrig(spec,m);
 const g=qaFieldGeoms.get(qaFieldMode+'/'+spec.id);if(!g)throw Error('unavailable field '+qaFieldMode+' '+spec.id);
 gl.useProgram(program);qaGapOldPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);return true
};
window.__qaField={
 async install(payload){
  const records=[],H=async x=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',x)),v=>v.toString(16).padStart(2,'0')).join('');
  for(const [key,info] of Object.entries(payload)){
   const [variant,id]=key.split('/'),spec=V60_ALL.find(s=>s.id===id),m=v58Meshes.get(id),state=v73MuscleState(spec,m,'right'),b=state.binding;
   const a=await (await fetch('/__qa_field/'+info.file)).arrayBuffer(),u=new Uint8Array(a);if(await H(u)!==info.sha256)throw Error('candidate hash '+key);
   const pos=new Float32Array(a);if(pos.length!==b.rest.length)throw Error('source length '+key);
   if(variant==='stock'){qa83EqualBits(pos,MuscleDeformation.deform(state))}
   const original=MuscleDeformation.deform(state),w=b.weights;for(let j=0;j<w.length;j++)if(w[j]===0||w[j]===1){for(let k=0;k<3;k++)if(pos[3*j+k]!==original[3*j+k])throw Error('pin changed '+key+' '+j)}
   const v=Array.from({length:pos.length/3},(_,i)=>Array.from(pos.subarray(3*i,3*i+3))),f=Array.from(b.faces);
   const bt=gl.bufferData,uploads=[];
   gl.bufferData=function(t,d,usage){if(ArrayBuffer.isView(d))uploads.push(new Uint8Array(d.buffer,d.byteOffset,d.byteLength).slice());return bt.call(this,t,d,usage)};
   let g;try{g=qa83OriginalGpu(qa83OriginalMesh(v,f))}finally{gl.bufferData=bt}
   const posSHA=await H(uploads[0]);if(posSHA!==info.sha256||uploads.length!==3)throw Error('actual upload mismatch '+key);
   const expectFace=new (v.length>65535?Uint32Array:Uint16Array)(f);qa83EqualBits(expectFace,uploads[2]);if(g.count!==b.faces.length)throw Error('faces changed '+key);
   qaFieldGeoms.set(key,g);records.push({variant,id,positionSHA:posSHA,facesExact:true,pinsExact:true,vertices:v.length,faces:f.length/3})
  }return records
 },
 async capture(variant,mode){qaFieldMode=variant;try{return await __qaGap.capture(mode)}finally{qaFieldMode=null}}
};
