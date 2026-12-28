
const qaP53OriginalColor=highlightColor;let qaP53Tint='none';
const qaP53Pal={
 shoulder:{v60DeltMid:[.05,1,.05],v60DeltPost:[1,.04,1],v60DeltAnt:[.04,.95,1],v59TrapUpper:[1,.85,.06],v59Lat:[.05,.24,1]},
 chest:{v60PecClav:[.05,1,.05],v60PecStern:[1,.75,.03],v60PecAbd:[1,.04,1],v60PecMinor:[.04,.95,1],v58Subscap:[.05,.24,1]}
};
highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){
 if(qaP53Tint==='none'||side!=='right')return qaP53OriginalColor(id,base,side);
 if(qaP53Pal[qaP53Tint][id])return qaP53Pal[qaP53Tint][id];
 if(V60_ALL.some(x=>x.id===id))return [.50,.49,.48];
 return qaP53OriginalColor(id,base,side)
};
function qaP53Bones(){const o={};for(const k of ['clavicle','scapula','humerus']){const a=v58Anchor(k);o[k]={q:[...a.q],p:[...a.p],rest:[...a.rest]}}return o}
const qaP53B64=a=>{const u=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let t='';for(let i=0;i<u.length;i+=16384)t+=String.fromCharCode(...u.subarray(i,i+16384));return btoa(t)};
window.__qaP53={
 setup(elev,plane,camera){
  qaP53Tint='none';setEdgeWorkspace(true);if(v56Side!=='right')v56ChooseSide('right');
  for(const m of V60_ALL)$(m.id).checked=true;
  for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;
  $('v62Mode').value='common';$('v572Quality').value='auto';$('scapulaDisplay').value='opaque';
  $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;
  for(const [k,v] of Object.entries({elev,plane,axial:0,elbow:0,pronation:0,wristFlex:0,fingerCurl:0})){$(k).step='any';$(k).value=String(v)}
  v572Moving=false;v572Pending=false;update();state.yaw=camera.yaw;state.pitch=camera.pitch;state.target=[...camera.target];state.zoom=camera.zoom;render();gl.finish();
  return this.meta()
 },
 meta(){return {camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,w:canvas.width,h:canvas.height},fullPose:v56ReadPose(),side:v56Side,bones:qaP53Bones(),pv:Array.from(pv),scale:atlasScale,visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),backend:v73Renderer?.backend,auto:$('cameraAuto').checked,protect:$('v572Fit').checked}},
 async capture(mode){
  qaP53Tint=mode;const capture=await __qa83.capture();return {capture,...this.meta()}
 },
 source(){
  const rows=[];
  for(const spec of V60_ALL){const m=v58Meshes.get(spec.id),f=v73MuscleState(spec,m,'right');if(!f)throw Error('missing state '+spec.id);
   const b=f.binding,p=MuscleDeformation.deform(f),def=b.definition;
   rows.push({id:spec.id,positions:qaP53B64(p),rest:qaP53B64(b.rest),faces:qaP53B64(b.faces),weights:qaP53B64(b.weights),lane:qaP53B64(b.lane),material:qaP53B64(b.material),vertices:p.length/3,facesCount:b.faces.length/3,definition:{originBones:def.originBones,insertionBones:def.insertionBones,attachments:def.attachments.map(a=>({bone:a.bone,kind:a.kind,indices:Array.from(a.indices),confidence:a.confidence,blendedBones:a.blend?.bones}))}});
  }return {meta:this.meta(),rows}
 }
};
