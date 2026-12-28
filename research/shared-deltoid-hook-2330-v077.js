// Static research comparison of exact prior individual and shared paired
// endpoint meshes, only at the verified 55-degree right p90 pose.
const qa2330DeltGPU=new Map();let qa2330DeltMode='stock';let qa2330DeltDraw=[];
async function qa2330LoadDelt(){
 const m=await(await fetch('./payload/deltoid-compare.json')).json(),receipts=[];
 for(const [mode,rows]of Object.entries(m))for(const r of rows){
  const v=await(await fetch('./payload/'+r.v)).arrayBuffer(),f=await(await fetch('./payload/'+r.f)).arrayBuffer();
  if(await sha1730(v)!==r.vSHA||await sha1730(f)!==r.fSHA)throw Error('deltoid payload mismatch');
  const a=new Float32Array(v),b=new Uint32Array(f),pts=Array.from({length:r.vertices},(_,i)=>[a[3*i],a[3*i+1],a[3*i+2]]);
  const sent=[],old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mesh(pts,Array.from(b)))}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0])!==r.vSHA)throw Error('deltoid position upload mismatch');
  const ix=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
  if(ix.length!==b.length||ix.some((x,i)=>x!==b[i]))throw Error('deltoid index mismatch');
  qa2330DeltGPU.set(mode+'-'+r.kind,g);receipts.push({mode,kind:r.kind,positionSHA:r.vSHA,faceSHA:r.fSHA,vertices:r.vertices,faces:r.faces,indexExact:true});
 }
 return receipts;
}
const qa2330DeltPrev=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 const k=spec.id==='v60DeltMid'?'mid':spec.id==='v60DeltPost'?'post':null;
 if(k&&qa2330DeltMode!=='stock'&&qa2230Applicability().applicable&&settings.elev===55){
  const g=qa2330DeltGPU.get(qa2330DeltMode+'-'+k);if(!g)throw Error('missing candidate');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa2330DeltDraw.push({mode:qa2330DeltMode,kind:k,angle:settings.elev,indexCount:g.count});return true
 }
 return qa2330DeltPrev(spec,m)
};
window.__qa2330.loadDelt=qa2330LoadDelt;
window.__qa2330.compareDelt=async function(view,mode,tint){
 this.setup(55,view);qa2330DeltMode=mode;
 if(view==='oblique315'){state.yaw=315*Math.PI/180;state.target=[.67,1.48,.10];state.zoom=2.20}
 if(view==='front'){state.yaw=Math.PI;state.target=[.67,1.48,.10];state.zoom=2.20}
 qa2330DeltDraw=[];const pending=this.capture(tint);const exactDraws=qa2330DeltDraw.slice();const c=await pending;c.deltoidDraw=exactDraws;return c
};
