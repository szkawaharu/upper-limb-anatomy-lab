// Research-only exact historical mesh at two measured angles; no change to normal app path.
let qaTMode='stock',qaTManifest=null,qaTMeshes=new Map(),qaTUploads=[],qaTDraws=[],qaFMeshes=new Map();
async function qaTLoad(){
 const m=await(await fetch('/payload/trap-compare-manifest.json')).json(),fb=await(await fetch('/payload/trap-faces.u32')).arrayBuffer();
 if(await sha1730(fb)!==m.facesSHA)throw Error('trap faces SHA');
 const faces=new Uint32Array(fb);qaTManifest=m;
 for(const row of m.rows){
  const vb=await(await fetch('/payload/trap-'+row.angle+'.f32')).arrayBuffer();if(await sha1730(vb)!==row.positionSHA)throw Error('trap vertex SHA');
  const p=new Float32Array(vb);if(p.length!==m.vertices*3||faces.length!==m.faces*3)throw Error('shape length');
  const v=Array.from({length:p.length/3},(_,i)=>[p[i*3],p[i*3+1],p[i*3+2]]),f=Array.from(faces);
  const mm=mesh(v,f),n=new Float32Array(mm.normals.flat()),sent=[],old=gl.bufferData;
  gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mm)}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0])!==row.positionSHA||await sha1730(sent[1])!==await sha1730(n))throw Error('position/normal upload identity');
  const idx=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
  if(idx.length!==faces.length||idx.some((x,i)=>x!==faces[i]))throw Error('index transfer identity');
  qaTMeshes.set(row.angle,g);qaTUploads.push({mode:'candidate',angle:row.angle,positionSHA:await sha1730(sent[0]),normalSHA:await sha1730(sent[1]),indexSHA:await sha1730(fb),indexExact:true,vertices:p.length/3,faces:faces.length/3,indexType:g.indexType});
 }
 const fm=await(await fetch('/payload/flow-manifest0330.json')).json();if(fm.facesSHA!==m.facesSHA)throw Error('flow topology mismatch');
 for(const row of fm.rows){
  const vb=await(await fetch('/payload/'+row.file)).arrayBuffer();if(await sha1730(vb)!==row.positionSHA)throw Error('flow vertex SHA');
  const p=new Float32Array(vb);if(p.length!==fm.vertices*3)throw Error('flow shape length');const v=Array.from({length:p.length/3},(_,i)=>[p[i*3],p[i*3+1],p[i*3+2]]),f=Array.from(faces),mm=mesh(v,f),n=new Float32Array(mm.normals.flat()),sent=[],old=gl.bufferData;
  gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mm)}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0])!==row.positionSHA||await sha1730(sent[1])!==await sha1730(n))throw Error('flow upload identity');
  const idx=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);if(idx.length!==faces.length||idx.some((x,i)=>x!==faces[i]))throw Error('flow index transfer identity');
  qaFMeshes.set(row.mode+':'+row.angle,g);qaTUploads.push({mode:row.mode,angle:row.angle,positionSHA:await sha1730(sent[0]),normalSHA:await sha1730(sent[1]),indexSHA:await sha1730(fb),indexExact:true,vertices:p.length/3,faces:faces.length/3,indexType:g.indexType});
 }
 return qaTUploads;
}
function qaTGuard(){
 const p=v56ReadPose(),a=p.elev,e=qaTManifest?.rig[String(a)],b=qa2230Bones();if(!qaTManifest||!(qaTMeshes.has(a)||qaFMeshes.has('dynamic:'+a))||v56Side!=='right'||v56DrawMirror||p.plane!==90||!$('sync').checked||!e)return false;
 return Object.keys(e).every(k=>Object.keys(e[k]).every(j=>e[k][j].every((v,i)=>Math.abs(v-b[k][j][i])<=1e-12)));
}
const qaTOriDraw=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 if(qaTMode!=='stock'&&spec.id==='v59TrapUpper'&&qaTGuard()){
  const a=v56ReadPose().elev,g=qaTMode==='candidate'?qaTMeshes.get(a):qaFMeshes.get(qaTMode+':'+a);if(!g)return qaTOriDraw(spec,m);gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qaTDraws.push({angle:a,faces:g.count,kind:spec.id});return true;
 }
 return qaTOriDraw(spec,m);
};
window.__qaT0230={
 load:qaTLoad,
 async frame(angle,mode,yaw){
  qaTMode=mode;qaTDraws=[];__qa2330.setup(angle,'oblique');state.yaw=yaw*Math.PI/180;render();gl.finish();
  const r=await __qa2330.capture();r.draws=qaTDraws.slice();r.guard=qaTGuard();r.mode=mode;r.angle=angle;r.yaw=yaw;return r;
 }
};
