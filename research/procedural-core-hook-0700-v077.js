
/* Actual rendered procedural geometry, research-only readback. No new geometry,
 * no shader modification. Read only after the ordinary draw has finished. */
const qaProcDraw=drawPart;let qaProcCollect=false,qaProcRows=[];
drawPart=function(g,q,p,color,alpha,kind,skin=null){
 if(qaProcCollect&&g&&!v56DrawMirror&&v56Side==='right'){
  for(const name of [...MUSCLE_PARTS,...TENDON_PARTS]){
   if(g===geomDynamic[name]){qaProcRows.push({name,g,q:[...q],p:[...p],skin:!!skin,kind,alpha});break}
  }
 }
 return qaProcDraw(g,q,p,color,alpha,kind,skin)
};

const qaProcOldDynamic=gdynamic,qaProcUploads=new WeakMap();
gdynamic=function(name,geom){
 if(SOFTWARE||!MUSCLE_ALL.includes(name))return qaProcOldDynamic(name,geom);
 const old=gl.bufferData,up=[];gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))up.push({target,bytes:new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice(),type:data.constructor.name});return old.call(this,target,data,...args)};
 try{qaProcOldDynamic(name,geom)}finally{gl.bufferData=old}
 const g=geomDynamic[name];if(!g||up.length!==3||up[0].target!==gl.ARRAY_BUFFER||up[2].target!==gl.ELEMENT_ARRAY_BUFFER)throw Error('procedural upload count mismatch '+name);
 const V=new Float32Array(up[0].bytes.buffer),F=up[2].type==='Uint16Array'?Uint32Array.from(new Uint16Array(up[2].bytes.buffer)):new Uint32Array(up[2].bytes.buffer);
 const expected=new Float32Array(geom.vertices.flat());if(V.length!==expected.length||!V.every((x,i)=>Object.is(x,expected[i]))||F.length!==geom.faces.length||!F.every((x,i)=>x===geom.faces[i]))throw Error('procedural exact upload mismatch '+name);
 qaProcUploads.set(g,{V,F,exact:true});
};

const qaProcSha=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),v=>v.toString(16).padStart(2,'0')).join('');
window.__qaProc={
 async source(){
  qaProcRows=[];qaProcCollect=true;const capture=await __qaP53.capture('none');qaProcCollect=false;gl.finish();
  const rows=[],seen=new Set();
  for(const row of qaProcRows){
   if(seen.has(row.name))throw Error('duplicate actual right procedural draw '+row.name);seen.add(row.name);
   const g=row.g,up=qaProcUploads.get(g);if(!up?.exact)throw Error('missing observed upload '+row.name);
   if(row.skin||row.q.some((v,i)=>Math.abs(v-ID[i])>1e-8)||row.p.some(v=>Math.abs(v)>1e-8))throw Error('non-world procedural draw '+row.name);
   const V=up.V,faces=up.F;if(g.count!==faces.length||g.count%3||faces.some(i=>i>=V.length/3))throw Error('invalid exact upload '+row.name);
   rows.push({name:row.name,vertices:V.length/3,facesCount:faces.length/3,positionsSHA:await qaProcSha(V),facesSHA:await qaProcSha(faces),positionsB64:qaP53B64(V),facesB64:qaP53B64(faces),q:row.q,p:row.p,skin:row.skin,uploadExact:true});
  }
  const err=gl.getError();if(err)throw Error('GL error after procedural readback '+err);const after=await __qaP53.capture('none');if(capture.capture.sha!==after.capture.sha)throw Error('readback changed visible geometry');
  return {rows,captureSHA:capture.capture.sha,returnSHA:after.capture.sha,meta:__qaP53.meta(),scapular:window.__labScapular?.()}
 }
};
