// Research-only static 90-degree combined endpoint. Original product shaders, same body.
const qa0330Hash=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
const qa0330Kinds={v59Lat:'lat',v59TrapUpper:'trap',v60DeltMid:'mid',v60DeltPost:'post'};
const qa0330Modes={stock:[],four:['trap','mid','post','lat'],guarded:['trapG','midG','postG','lat'],target:['trapT','midG','postG','lat']};
const qa0330Colors={v59Lat:[.05,.24,1],v59TrapUpper:[1,.85,.06],v59TrapMiddle:[.7,.3,1],v59TrapLower:[.9,.4,.05],v60DeltMid:[.05,1,.05],v60DeltPost:[1,.04,1],v60DeltAnt:[.04,.95,1],v58Levator:[1,.35,.05],v58Serratus:[.05,.8,1],v58RhomboidMajor:[.6,.3,.1]};
const qa0330Meshes=new Map;let qa0330Rig=null,qa0330Mode='stock',qa0330Tint='ordinary',qa0330Draw=[];
const qa0330OrigDraw=v73DrawMuscle,qa0330OrigColor=highlightColor;
function qa0330Bones(){return Object.fromEntries(['clavicle','scapula','humerus'].map(k=>{const x=v58Anchor(k);return[k,{q:x.q,p:x.p,rest:x.rest}]}))}
function qa0330Match(){
 const p=v56ReadPose(),b=qa0330Bones(),e=qa0330Rig;
 return v56Side==='right'&&!v56DrawMirror&&settings.sync&&p.elev===90&&p.plane===90&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))&&Object.keys(e).every(n=>Object.keys(e[n]).every(k=>e[n][k].every((v,i)=>Math.abs(v-b[n][k][i])<=1e-12)))
}
highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){
 if(side==='right'&&qa0330Tint==='identify'&&qa0330Colors[id])return qa0330Colors[id];
 return qa0330OrigColor(id,base,side)
};
v73DrawMuscle=function(spec,m){
 const k0=qa0330Kinds[spec.id];const k=k0&&qa0330Mode!=='stock'?(k0==='lat'?k0:qa0330Mode==='guarded'?k0+'G':qa0330Mode==='target'?(k0==='trap'?'trapT':k0+'G'):k0):k0;
 if(k&&qa0330Modes[qa0330Mode].includes(k)&&qa0330Match()){
  const g=qa0330Meshes.get(k);if(!g)throw Error('missing exact endpoint '+k);
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);
  qa0330Draw.push({kind:k,angle:settings.elev,count:g.count});return true
 }
 return qa0330OrigDraw(spec,m)
};
window.__qa0330={
 async load(){
  if(SOFTWARE||typeof gl.getBufferSubData==='function')throw Error('original actual WebGL1 required');
  const cfg=await(await fetch('/payload/four90.json')).json();qa0330Rig=cfg.rig;const uploads=[];
  for(const m of cfg.rows){
   const v=await(await fetch('/payload/'+m.v)).arrayBuffer(),f=await(await fetch('/payload/'+m.f)).arrayBuffer();
   if(await qa0330Hash(v)!==m.vSHA||await qa0330Hash(f)!==m.fSHA)throw Error('source hash mismatch '+m.kind);
   const a=new Float32Array(v),b=new Uint32Array(f),pts=Array.from({length:m.vertices},(_,i)=>[a[3*i],a[3*i+1],a[3*i+2]]),sent=[],old=gl.bufferData;
   gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
   let g;try{g=gpu(mesh(pts,Array.from(b)))}finally{gl.bufferData=old}
   if(sent.length!==3||await qa0330Hash(sent[0])!==m.vSHA)throw Error('position upload mismatch '+m.kind);
   const iu=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
   if(iu.length!==b.length||iu.some((x,i)=>x!==b[i]))throw Error('index upload mismatch '+m.kind);
   qa0330Meshes.set(m.kind,g);uploads.push({kind:m.kind,vertices:m.vertices,faces:m.faces,position:m.vSHA,index:m.fSHA,normal:await qa0330Hash(sent[1]),actualIndexType:g.indexType,indexExact:true});
  }
  return {backend:gl.getParameter(gl.VERSION),uploads};
 },
 setup(view,angle=90,plane=90){
  qa0330Mode='stock';qa0330Tint='ordinary';
  if(v56Side!=='right')v56ChooseSide('right');setEdgeWorkspace(false);if(document.body.classList.contains('full-3d'))setImmersive(false);
  for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('normalLevatorEnable').checked=false;$('v62Mode').value='common';medicalFocus=null;$('v572Quality').value='auto';$('cameraAuto').checked=false;$('v572Fit').checked=false;$('sync').checked=true;
  for(const [k,v]of Object.entries(v56ReadPose())){const el=$(k);if(!el)continue;if(typeof v==='boolean')el.checked=false;else{el.step='any';el.value='0'}}
  $('elev').value=String(angle);$('plane').value=String(plane);v572Moving=false;v572Pending=false;update();state.pitch=.075;
  if(view==='oblique315'){state.yaw=315*Math.PI/180;state.target=[.67,1.48,.10];state.zoom=2.20}
  if(view==='right-lateral'){state.yaw=Math.PI/2;state.target=[.78,1.22,.05];state.zoom=2.4}
  if(view==='right-oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}
  render();gl.finish();
  if(qa0330Match()!==(angle===90&&plane===90))throw Error('pose guard failed '+JSON.stringify({p:v56ReadPose(),b:qa0330Bones()}))
 },
 async frame(mode,tint){
  qa0330Mode=mode;qa0330Tint=tint;qa0330Draw=[];const c=await __qa83.capture();
  return {capture:c,camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,w:canvas.width,h:canvas.height},fullPose:v56ReadPose(),bones:qa0330Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),draws:qa0330Draw.slice(),match:qa0330Match()}
 }
};
