/* Exact static candidate replay from original live source. Research only. */
const qa0300Draw3=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 if((qa2330DeltMode==='all-plus'||qa2330DeltMode==='all-replay')&&qa0030Own90()){
  const k=({v60PecAbd:'pec',v59Lat:'lat',v60DeltMid:'mid',v60DeltPost:'post',v59TrapUpper:'trap'})[spec.id];
  if(k){const g=qa2330DeltGPU.get((qa2330DeltMode==='all-replay'&&['pec','lat'].includes(k)?'exact-stock':'repaired')+'-'+k);if(!g)throw Error('missing exact '+k);
   gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa2330DeltDraw.push({mode:qa2330DeltMode,kind:k,angle:settings.elev,indexCount:g.count});return true}
 }
 return qa0300Draw3(spec,m)
};
window.__qa2330.loadLocal=async function(rows){
 this.setup(90,'front-oblique');if(!qa0030Own90())throw Error('pose mismatch');
 const out=[];
 for(const r of rows){
  const spec=V60_ALL.find(s=>s.id===r.id),m=v58Meshes.get(r.id),f=v73MuscleState(spec,m,'right'),b=f.binding,p=MuscleDeformation.deform(f);
  const arr=a=>new Uint8Array(a.buffer,a.byteOffset,a.byteLength).slice();
  for(const [name,a,h]of [['positions',p,r.baseSHA],['rest',b.rest,r.restSHA],['faces',b.faces,r.facesSHA],['weights',b.weights,r.weightsSHA]]){
    const got=await sha1730(arr(a).buffer);if(got!==h)throw Error('exact source mismatch '+r.id+' '+name+' '+got+' '+h)
  }
  const a=arr(p),u=new Uint32Array(a.buffer),original=u.slice();
  for(const [i,x,y,z]of r.deltaUint32){u[i*3]=x;u[i*3+1]=y;u[i*3+2]=z}
  if(await sha1730(a.buffer)!==r.candidateSHA)throw Error('candidate hash');
  for(const [mode,bb,hash]of [['repaired',a.buffer,r.candidateSHA],['exact-stock',original.buffer,r.baseSHA]]){const pos=new Float32Array(bb),inds=Array.from(b.faces),pts=Array.from({length:r.vertices},(_,i)=>[pos[i*3],pos[i*3+1],pos[i*3+2]]);
  const sent=[],old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(arr(data));return old.call(this,target,data,...args)};
  let g;try{g=gpu(mesh(pts,inds))}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0].buffer)!==hash)throw Error('GPU source mismatch');
  const ix=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
  if(ix.length!==inds.length||ix.some((x,i)=>x!==inds[i]))throw Error('GPU faces mismatch');
  const k=r.id==='v60PecAbd'?'pec':'lat';qa2330DeltGPU.set(mode+'-'+k,g);
  out.push({id:r.id,kind:k,verifiedSource:true,mode,positionSHA:hash,faceSHA:r.facesSHA,vertices:r.vertices,faces:r.faces,indexExact:true})
  }
 }return out
};
