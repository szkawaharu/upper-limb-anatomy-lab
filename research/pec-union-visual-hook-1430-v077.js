/* Research-only shared principal chest outline with all raw minor components.
   No normal product geometry is overwritten; variants use exact payload bytes. */
const qaUnionOriginalDraw=v73DrawMuscle;let qaUnionMode=null;const qaUnionGeom=new Map();
v73DrawMuscle=function(spec,m){
 if(!qaUnionMode||v56DrawMirror||!qaGapPec.has(spec.id)||(qaGapIsSolo()&&!qaGapSelected(spec.id)))return qaUnionOriginalDraw(spec,m);
 const g=qaUnionGeom.get(qaUnionMode+'/'+spec.id);if(!g)throw Error('missing union variant '+qaUnionMode+' '+spec.id);
 gl.useProgram(program);qaGapOldPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);return true
};
window.__qaUnion={
 async install(payload){
  const rows=[],H=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),v=>v.toString(16).padStart(2,'0')).join('');
  for(const [key,it] of Object.entries(payload)){
   const pos=await (await fetch('/__qa_field/'+it.pos)).arrayBuffer(),face=await (await fetch('/__qa_field/'+it.face)).arrayBuffer();
   if(await H(pos)!==it.posSHA||await H(face)!==it.faceSHA)throw Error('candidate bytes '+key);
   const P=new Float32Array(pos),F=new Uint32Array(face);if(P.length!==3*it.vertices||F.length!==3*it.faces)throw Error('array counts '+key);
   const v=Array.from({length:it.vertices},(_,i)=>Array.from(P.subarray(3*i,3*i+3))),f=Array.from(F);if(f.some(i=>i>=v.length))throw Error('bad index '+key);
   const bt=gl.bufferData,up=[];gl.bufferData=function(t,d,use){if(ArrayBuffer.isView(d))up.push(new Uint8Array(d.buffer,d.byteOffset,d.byteLength).slice());return bt.call(this,t,d,use)};
   let g;try{g=qa83OriginalGpu(qa83OriginalMesh(v,f))}finally{gl.bufferData=bt}
   if(up.length!==3||await H(up[0])!==it.posSHA)throw Error('actual position transfer '+key);
   qa83EqualBits(new (v.length>65535?Uint32Array:Uint16Array)(f),up[2]);if(g.count!==f.length)throw Error('actual face transfer '+key);
   qaUnionGeom.set(key,g);rows.push({key,vertices:v.length,faces:f.length/3,actualPositionSHA:it.posSHA,facesExact:true,minorIncluded:it.minorIncluded})
  }return rows
 },
 async capture(variant,mode){qaUnionMode=variant;try{return await __qaGap.capture(mode)}finally{qaUnionMode=null}}
};