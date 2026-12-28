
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
const qaProcSha=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),v=>v.toString(16).padStart(2,'0')).join('');
window.__qaProc={
 async source(){
  if(typeof gl.getBufferSubData!=='function')throw Error('WebGL2 buffer readback unavailable');
  qaProcRows=[];qaProcCollect=true;const capture=await __qaP53.capture('none');qaProcCollect=false;gl.finish();
  const rows=[],seen=new Set(),oldA=gl.getParameter(gl.ARRAY_BUFFER_BINDING),oldE=gl.getParameter(gl.ELEMENT_ARRAY_BUFFER_BINDING);
  try{for(const row of qaProcRows){
   if(seen.has(row.name))throw Error('duplicate actual right procedural draw '+row.name);seen.add(row.name);
   const g=row.g;if(!gl.isBuffer(g.vbo)||!gl.isBuffer(g.ibo))throw Error('actual buffer missing '+row.name)
   if(row.skin||row.q.some((v,i)=>Math.abs(v-ID[i])>1e-8)||row.p.some(v=>Math.abs(v)>1e-8))throw Error('non-world procedural draw '+row.name);
   gl.bindBuffer(gl.ARRAY_BUFFER,g.vbo);const nv=gl.getBufferParameter(gl.ARRAY_BUFFER,gl.BUFFER_SIZE);if(nv%12)throw Error('vertex byte count');const V=new Float32Array(nv/4);gl.getBufferSubData(gl.ARRAY_BUFFER,0,V);
   gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,g.ibo);const ni=gl.getBufferParameter(gl.ELEMENT_ARRAY_BUFFER,gl.BUFFER_SIZE);const type=g.indexType||gl.UNSIGNED_SHORT;const F=type===gl.UNSIGNED_INT?new Uint32Array(ni/4):new Uint16Array(ni/2);gl.getBufferSubData(gl.ELEMENT_ARRAY_BUFFER,0,F);
   if(g.count>F.length||g.count%3)throw Error('triangle count');const faces=Uint32Array.from(F.slice(0,g.count));if(faces.some(i=>i>=V.length/3))throw Error('index out of range');
   rows.push({name:row.name,vertices:V.length/3,facesCount:faces.length/3,positionsSHA:await qaProcSha(V),facesSHA:await qaProcSha(faces),positionsB64:qaP53B64(V),facesB64:qaP53B64(faces),q:row.q,p:row.p,skin:row.skin});
  }}finally{gl.bindBuffer(gl.ARRAY_BUFFER,oldA);gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,oldE)}
  const err=gl.getError();if(err)throw Error('GL error after procedural readback '+err);const after=await __qaP53.capture('none');if(capture.capture.sha!==after.capture.sha)throw Error('readback changed visible geometry');
  return {rows,captureSHA:capture.capture.sha,returnSHA:after.capture.sha,meta:__qaP53.meta(),scapular:window.__labScapular?.()}
 }
};
