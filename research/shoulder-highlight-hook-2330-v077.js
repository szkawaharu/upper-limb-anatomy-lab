// Diagnostic color-only view rendered by the original application and exact
// CPU source export from the same current pose. No product changes.
const qa2330Color0=highlightColor;let qa2330Tint=false;
const qa2330Colors={v60DeltMid:[.05,1,.05],v60DeltPost:[1,.04,1],v60DeltAnt:[.04,.95,1],v59TrapUpper:[1,.85,.06],v59Lat:[.05,.24,1]};
highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){
 if(!qa2330Tint||side!=='right')return qa2330Color0(id,base,side);
 if(qa2330Colors[id])return qa2330Colors[id];
 if(V60_ALL.some(x=>x.id===id))return [.50,.49,.48];
 return qa2330Color0(id,base,side);
};
const qa2330B64=a=>{const u=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let t='';for(let i=0;i<u.length;i+=16384)t+=String.fromCharCode(...u.subarray(i,i+16384));return btoa(t)};
window.__qa2330={
 setup(angle,view){
  qa2330Tint=false;const mode=[50,55].includes(angle)?'both':'stock';__qa2230.setup(angle,view==='lateral'?270:0,mode);
  state.pitch=.075;state.target=[.80,1.61,-.21];state.zoom=view==='lateral'?1.45:.75;
  __qa91.mode('ordinary');__qa91.moving(false);
  return {angle,view,camera:this.camera(),pose:v56ReadPose(),native:__qa2230.status().app};
 },
 camera(){return {yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,w:canvas.width,h:canvas.height}},
 async capture(tinted){
  qa2330Tint=tinted;__qa2230.clearDrawn();const c=await __qa83.capture();
  return {capture:c,camera:this.camera(),fullPose:v56ReadPose(),bones:qa2230Bones(),native:__qa2230.status().app,visible:__qa2230.status().visible};
 },
 source(){
  const rows=[];
  for(const spec of V60_ALL){const m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right');if(!f)throw Error('missing state '+spec.id);
   const b=f.binding,p=MuscleDeformation.deform(f);
   const def=b.definition;rows.push({id:spec.id,positions:qa2330B64(p),rest:qa2330B64(b.rest),faces:qa2330B64(b.faces),weights:qa2330B64(b.weights),lane:qa2330B64(b.lane),material:qa2330B64(b.material),vertices:p.length/3,facesCount:b.faces.length/3,definition:{originBones:def.originBones,insertionBones:def.insertionBones,attachments:def.attachments.map(a=>({bone:a.bone,kind:a.kind,indices:Array.from(a.indices),confidence:a.confidence,blendedBones:a.blend?.bones}))}});
  }
  return {fullPose:v56ReadPose(),bones:qa2230Bones(),rows};
 }
};
