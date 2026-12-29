// Research-only second original render mesh, exact calibrated high native poses.
// Guard both native muscles so an ineligible pose never draws stale coordinates.
let qa0500TrapCfg=null,qa0500Trap=null,qa0500Mode='stock',qa0500Draw=[],qa0500Hashes={},qa0500Positions=new Map(),qa0500NormalFn=null,qa0500Scratch=null,qa0500Calls={alloc:0,sub:0};
async function qa0500LoadTrap(){
 const m=await (await fetch('/payload/trap-manifest.json')).json();
 const buf=await (await fetch('/payload/trap-faces.u32')).arrayBuffer();
 if(await sha1730(buf)!==m.faceSHA)throw Error('face hash mismatch');
 qa0500TrapCfg=m;qa0500TrapCfg.faces=new Uint32Array(buf);const rows=m.rows;
 for(const row of rows){const b=await(await fetch('/payload/trap-'+row.angle+'.f32')).arrayBuffer();if(await sha1730(b)!==row.sha)throw Error('trap frame hash mismatch');qa0500Positions.set(row.angle,new Float32Array(b))}
 qa0500NormalFn=(await import('./payload/native_lat_field_unrolled0200.mjs')).nativeLatNormals;
 return {frames:rows.length,faces:m.faceSHA,vertices:qa0500Positions.get(90).length/3};
}
function qa0500Match(){
 const p=qa0230Pose(),b=qa2230Bones();if(!p.sync||p.side!=='right'||p.mirror||p.plane!==90||!qa0500Positions.has(p.elev))return false;
 const e=qa0230Data.expectedBones[String(p.elev)];
 return !!e&&Object.keys(e).every(n=>Object.keys(e[n]).every(k=>e[n][k].every((v,i)=>Math.abs(v-b[n][k][i])<=1e-12)));
}
function qa0500TrapMesh(angle){
 const p=qa0500Positions.get(angle),faces=qa0500TrapCfg.faces;
 if(qa0500Trap?.angle===angle)return qa0500Trap.mesh;

 qa0500Scratch=qa0500NormalFn(p,faces,qa0500Scratch);
 const n=qa0500Scratch.normals,lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<p.length;i+=3)for(let j=0;j<3;j++){lo[j]=Math.min(lo[j],p[i+j]);hi[j]=Math.max(hi[j],p[i+j])}
 if(!qa0500Trap){
  const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer(),long=p.length/3>65535;
  if(long&&!gl.getExtension('OES_element_index_uint'))throw Error('missing uint32 index extension');
  if(!vbo||!nbo||!ibo)throw Error('allocation failed');
  const indices=long?faces:new Uint16Array(faces),sent=new Uint8Array(indices.buffer,indices.byteOffset,indices.byteLength).slice();
  qa0500Calls.alloc+=3;
  gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,p.byteLength,gl.DYNAMIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,nbo);gl.bufferData(gl.ARRAY_BUFFER,n.byteLength,gl.DYNAMIC_DRAW);
  const old=gl.bufferData;let actual;
  gl.bufferData=function(...args){if(ArrayBuffer.isView(args[1]))actual=new Uint8Array(args[1].buffer,args[1].byteOffset,args[1].byteLength).slice();return old.apply(this,args)};
  try{gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,indices,gl.STATIC_DRAW)}finally{gl.bufferData=old}
  if(!actual||actual.some((x,i)=>x!==sent[i]))throw Error('index transfer mismatch');
  qa0500Trap={angle:null,mesh:{vbo,nbo,ibo,count:indices.length,indexType:long?gl.UNSIGNED_INT:gl.UNSIGNED_SHORT,box:[lo,hi]},index:actual};
 }
 const g=qa0500Trap.mesh,sent=[],old=gl.bufferSubData;
 gl.bufferSubData=function(...args){sent.push(new Uint8Array(args[2].buffer,args[2].byteOffset,args[2].byteLength).slice());return old.apply(this,args)};
 try{gl.bindBuffer(gl.ARRAY_BUFFER,g.vbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,p);gl.bindBuffer(gl.ARRAY_BUFFER,g.nbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,n)}finally{gl.bufferSubData=old}
 if(sent.length!==2||gl.getError()!==gl.NO_ERROR)throw Error('exact trap GPU transfer failure');
 if(angle===87||angle===90){
  const pts=Array.from({length:p.length/3},(_,i)=>[p[3*i],p[3*i+1],p[3*i+2]]);
  const reference=new Float32Array(mesh(pts,Array.from(faces)).normals.flat());if(reference.some((x,i)=>x!==n[i]))throw Error('normal not identical to ordinary mesh');
 }
 qa0500Calls.sub+=2;g.box=[lo,hi];qa0500Trap.angle=angle;qa0500Trap.sent=[...sent,qa0500Trap.index];return g

}
const qa0500Prior=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 if(qa0500Mode==='dual'&&spec.id==='v59TrapUpper'&&qa0500Match()){
  const a=qa0230Pose().elev,g=qa0500TrapMesh(a);gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);
  qa0500Draw.push({angle:a,faces:g.count});return true
 }
 return qa0500Prior(spec,m)
};
window.__qa0500={
 load:qa0500LoadTrap,
 async frame(angle,mode='dual',plane=90){
  qa0500Mode=mode;qa0500Draw=[];const r=await __qa0230.frame(angle,mode==='dual'?'native':'stock',false,plane);
  r.trapDraw=qa0500Draw.slice();const ok=qa0500Match();r.trapMatch=ok;
  if(mode==='dual'&&ok){
   if(qa0500Trap.angle!==angle)throw Error('stale trap frame');
   const [v,n,f]=qa0500Trap.sent,b=qa0500TrapCfg.faces;
   const a=qa0500Trap.mesh.indexType===gl.UNSIGNED_INT?new Uint32Array(f.buffer):new Uint16Array(f.buffer);
   if(a.length!==b.length||a.some((x,i)=>x!==b[i]))throw Error('trap index mismatch');
   r.trapCalls={...qa0500Calls};r.trapUpload={position:await sha1730(v),normal:await sha1730(n),index:await sha1730(b),indexExact:true};
  }
  return r;
 }
}
