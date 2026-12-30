// Instrumented research-only buffer substitutions by exact actual rig/angle.
// No normal source path or published code modified.
let qaTMode='stock',qaTManifest=null,qaTMeshes=new Map(),qaTUploads=[],qaTDraws=[];
async function qaTLoad(){
 const m=await(await fetch('/payload/manifest0830.json')).json();qaTManifest=m;
 for(const row of m.rows){
  const vb=await(await fetch('/payload/'+row.file)).arrayBuffer(),fb=await(await fetch('/payload/'+row.facesFile)).arrayBuffer();
  if(await sha1730(vb)!==row.positionSHA||await sha1730(fb)!==row.facesSHA)throw Error('source SHA mismatch');
  const p=new Float32Array(vb),f=new Uint32Array(fb);if(p.length!==row.vertices*3||f.length!==row.faces*3)throw Error('length mismatch');
  const v=Array.from({length:p.length/3},(_,i)=>[p[3*i],p[3*i+1],p[3*i+2]]),mm=mesh(v,Array.from(f)),n=new Float32Array(mm.normals.flat()),sent=[],old=gl.bufferData;
  gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mm)}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0])!==row.positionSHA||await sha1730(sent[1])!==await sha1730(n))throw Error('position/normal upload identity');
  const idx=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
  if(idx.length!==f.length||idx.some((x,i)=>x!==f[i]))throw Error('index transfer identity');
  for(const mode of row.modes)qaTMeshes.set(mode+':'+row.angle+':'+row.kind,g);
  qaTUploads.push({kind:row.kind,modes:row.modes,angle:row.angle,positionSHA:await sha1730(sent[0]),normalSHA:await sha1730(sent[1]),indexSHA:await sha1730(fb),indexExact:true,vertices:p.length/3,faces:f.length/3,indexType:g.indexType});
 }
 return qaTUploads;
}
function qaTGuard(){
 const p=v56ReadPose(),a=p.elev,e=qaGHData?.rows[0]?.bones,b=qa2230Bones();
 if(!qaGHData||v56Side!=='right'||v56DrawMirror||p.elev!==135||p.plane!==90||p.axial!==0||!$('sync').checked||!e)return false;
 return Object.keys(e).every(k=>Object.keys(e[k]).every(j=>e[k][j].every((v,i)=>Math.abs(v-b[k][j][i])<=1e-12)));
}
const qaTOriDraw=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 const a=v56ReadPose().elev,g=qaTMeshes.get(qaTMode+':'+a+':'+spec.id);
 if(g&&qaTGuard()){gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qaTDraws.push({angle:a,faces:g.count,kind:spec.id});return true;}
 return qaTOriDraw(spec,m);
};

window.__qaRaw0830={
 load:qaTLoad,
 async frame(mode,rigMode,yaw){
 qaTMode=mode;qaTDraws=[];__qaGH0800.setup(135,90,0,rigMode,yaw);
 const r=await __qaGH0800.capture(false);r.draws=qaTDraws.slice();r.guard=qaTGuard();r.mode=mode;r.rigMode=rigMode;r.angle=135;r.yaw=yaw;return r;
 }};
