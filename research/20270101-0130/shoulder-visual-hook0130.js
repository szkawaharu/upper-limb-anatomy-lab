// Research exact-source upper trapezius split display on same human model.
// No ordinary draw path or actual user control changed; exact angle/rig guard.
let qt1400Manifest,qt1400Mode='stock',qt1400Meshes=new Map(),qt1400Draws=[];
const qt1400ResLoc=gl.getAttribLocation(program,'qa1530Residual');if(qt1400ResLoc<0)throw Error('missing split residual attrib');
const qt1400OrigPart=drawPart;
drawPart=function(g,q,p,c,a,k,skin=null){
 if(gl.getParameter(gl.CURRENT_PROGRAM)===program){
  if(g?.residualBuffer){if(skin)throw Error('unexpected skinned split draw');gl.bindBuffer(gl.ARRAY_BUFFER,g.residualBuffer);gl.enableVertexAttribArray(qt1400ResLoc);gl.vertexAttribPointer(qt1400ResLoc,3,gl.FLOAT,false,0,0)}
  else{gl.disableVertexAttribArray(qt1400ResLoc);gl.vertexAttrib3f(qt1400ResLoc,0,0,0)}
 }
 return qt1400OrigPart(g,q,p,c,a,k,skin)
};
function qt1400Guard(){
 const p=v56ReadPose(),e=qt1400Manifest?.rig[String(p.elev)],b=qa2230Bones();
 return ((qt1400Mode==='pose-'+String(p.elev).replace('.','p')&&p.elev===135)||(qt1400Mode==='new-135'&&p.elev===135))&&v56Side==='right'&&!v56DrawMirror&&p.plane===90&&settings.sync&&!!e&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))&&Object.keys(e).every(n=>Object.keys(e[n]).every(k=>e[n][k].every((v,i)=>Math.abs(v-b[n][k][i])<=1e-12)))
}
const qt1400Orig=v73DrawMuscle;v73DrawMuscle=function(spec,m){
 const qaMode=['pose-135','new-135'].includes(qt1400Mode)?(['v59TrapUpper','v59TrapMiddle'].includes(spec.id)?(qt1400Mode==='new-135'?'new':'base'):['v60DeltMid','v60DeltPost'].includes(spec.id)?'pose-135':'stock'):'stock';
 if(qt1400Mode!=='stock'&&qt1400Guard()&&qt1400Meshes.has(qaMode+'/'+spec.id)){
  const g=qt1400Meshes.get(qaMode+'/'+spec.id);if(!g)throw Error('missing trap payload');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qt1400Draws.push({kind:spec.id,mode:qt1400Mode,indexCount:g.count});return true
 }
 return qt1400Orig(spec,m)
};
window.__qa1400={
 async load(){
  if(SOFTWARE||!gl.getExtension('OES_element_index_uint'))throw Error('native GL1 required');
  qt1400Manifest=await(await fetch('/payload/manifest.json')).json();const receipts=[];
  for(const row of qt1400Manifest.rows){
   const hi=new Float32Array(await(await fetch('/payload/'+row.hi)).arrayBuffer()),lo=new Float32Array(await(await fetch('/payload/'+row.lo)).arrayBuffer()),F=new Uint32Array(await(await fetch('/payload/'+row.f)).arrayBuffer());if(await sha1730(hi)!==row.highSHA||await sha1730(lo)!==row.lowSHA||await sha1730(F)!==row.facesSHA||hi.length!==row.vertices*3||lo.length!==hi.length||F.length!==row.faces*3)throw Error('payload mismatch');
   const Z=new Float64Array(hi.length);for(let i=0;i<hi.length;i++){Z[i]=hi[i]+lo[i];if(lo[i]-(Z[i]-hi[i])!==0)throw Error('split precision')}
   if(await sha1730(Z)!==row.decodedSHA)throw Error('decoded identity');
   qa1430Raw=new Float64Array(Z.length);qa1430Normals=new Float32Array(Z.length);const calculated=qa1430TypedNormal(Z,F).slice();const normal=row.normal?new Float32Array(await(await fetch('/payload/'+row.normal)).arrayBuffer()):calculated;const normalSHA=await sha1730(normal);if(normal.length!==hi.length||row.normal&&normalSHA!==row.normalSHA)throw Error('preserved normal identity');
   const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer(),res=gl.createBuffer(),uploads=[],old=gl.bufferData;
   gl.bufferData=function(target,data,...rest){if(ArrayBuffer.isView(data))uploads.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...rest)}
   try{for(const [buffer,data]of [[vbo,hi],[nbo,normal],[res,lo]]){gl.bindBuffer(gl.ARRAY_BUFFER,buffer);gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW)}gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,F,gl.STATIC_DRAW);gl.finish()}finally{gl.bufferData=old}
   if(gl.getError()||uploads.length!==4||await sha1730(uploads[0])!==row.highSHA||await sha1730(uploads[1])!==normalSHA||await sha1730(uploads[2])!==row.lowSHA||await sha1730(uploads[3])!==row.facesSHA)throw Error('actual upload mismatch');
   qt1400Meshes.set(row.mode+'/'+row.kind,{vbo,nbo,ibo,count:F.length,indexType:gl.UNSIGNED_INT,box:qa1430Box(Z),residualBuffer:res});receipts.push({...row,actualNormalSHA:normalSHA,actualHighSHA:await sha1730(uploads[0]),actualLowSHA:await sha1730(uploads[2]),actualFacesSHA:await sha1730(uploads[3])})
  }return receipts
 },
 async frame(angle,yaw,mode,close){
  qt1400Mode='stock';__qa2330.setup(angle,'oblique');state.yaw=yaw*Math.PI/180;if(close){state.pitch=close.pitch;state.target=close.target.slice();state.zoom=close.zoom}qt1400Mode=mode;qt1400Draws=[];const pending=__qa2330.capture();const draws=qt1400Draws.slice();const r=await pending;r.draws=draws;r.guard=qt1400Guard();r.mode=mode;r.angle=angle;r.yaw=yaw;r.close=!!close;return r
 }
};

window.__qa0030={measureRig(angle){qt1400Mode='stock';__qa2330.setup(angle,'oblique');return {pose:v56ReadPose(),bones:qa2230Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id)}}};
