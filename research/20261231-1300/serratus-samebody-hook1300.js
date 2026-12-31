// Research-only separate raw serratus plus exact LAT rendered on SAME body.
// Uses the existing rig guard and split residual vertex shader; never
// operates outside actual measured 90 pose or changes original source mesh.
let qa1300Serratus=null,qa1300Active=false,qa1300Receipt=null;
const qa1300Prior=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 if(spec.id==='v58Serratus'&&qa1300Active&&qa0730Manifest&&qa0730Mode!=='stock'&&qa0730Guard()){
  if(!qa1300Serratus)throw Error('missing separate serratus chart');
  gl.useProgram(program);drawPart(qa1300Serratus,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa0730Draws.push({kind:'serratus',mode:qa0730Mode,indexCount:qa1300Serratus.count});return true;
 }
 return qa1300Prior(spec,m);
};
window.__qa1300={
 async load(){
  const lat=await __qa1600.load(),row=qa0730Manifest.serratus;if(!row)throw Error('no serratus manifest');
  const hi=new Float32Array(await(await fetch('/payload/'+row.hi)).arrayBuffer()),lo=new Float32Array(await(await fetch('/payload/'+row.lo)).arrayBuffer()),f=new Uint32Array(await(await fetch('/payload/'+row.f)).arrayBuffer());
  if(await sha1730(hi)!==row.highSHA||await sha1730(lo)!==row.lowSHA||await sha1730(f)!==row.fSHA||hi.length!==lo.length||hi.length!==row.vertices*3||f.length!==row.faces*3)throw Error('serratus source payload identity');
  const Z=new Float64Array(hi.length);for(let i=0;i<hi.length;i++){Z[i]=hi[i]+lo[i];if(lo[i]-(Z[i]-hi[i])!==0)throw Error('serratus split changed');}
  if(await sha1730(Z)!==row.decodedSHA)throw Error('serratus decoded mismatch');const rawSaved=qa1430Raw,normSaved=qa1430Normals;let normal;try{qa1430Raw=new Float64Array(Z.length);qa1430Normals=new Float32Array(Z.length);normal=qa1430TypedNormal(Z,f).slice();}finally{qa1430Raw=rawSaved;qa1430Normals=normSaved;}const normalSHA=await sha1730(normal);if(normal.length!==hi.length)throw Error('serratus normal size');
  const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer(),res=gl.createBuffer(),uploads=[],old=gl.bufferData;
  gl.bufferData=function(target,data,...rest){if(ArrayBuffer.isView(data))uploads.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...rest)};
  try{
   for(const [buffer,data] of [[vbo,hi],[nbo,normal],[res,lo]]){gl.bindBuffer(gl.ARRAY_BUFFER,buffer);gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW)}
   gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,f,gl.STATIC_DRAW);gl.finish();
  }finally{gl.bufferData=old}
  if(gl.getError()||uploads.length!==4||await sha1730(uploads[0])!==row.highSHA||await sha1730(uploads[1])!==normalSHA||await sha1730(uploads[2])!==row.lowSHA||await sha1730(uploads[3])!==row.fSHA)throw Error('actual serratus typed upload mismatch');
  qa1300Serratus={vbo,nbo,ibo,count:f.length,indexType:gl.UNSIGNED_INT,box:qa1430Box(Z),residualBuffer:res};
  qa1300Receipt={...row,actualHighSHA:await sha1730(uploads[0]),actualNormalSHA:normalSHA,actualLowSHA:await sha1730(uploads[2]),actualIndexSHA:await sha1730(uploads[3]),bufferCount:4,releaseReady:false};
  return {lat,serratus:qa1300Receipt,releaseReady:false};
 },
 async step(mode,angle,view,both=true){qa1300Active=both;const r=await __qa1600.step(mode,angle,view,true);return {...r,serratusActive:both,serratus:both?qa1300Receipt:null};}
};
