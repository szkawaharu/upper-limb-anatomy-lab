// Exact 86-degree diagnostic in original WebGL1 ordinary app shaders.
const sha0300=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
function qa0300Bones(){return Object.fromEntries(['clavicle','scapula','humerus'].map(k=>{const x=v58Anchor(k);return[k,{q:x.q,p:x.p,rest:x.rest}]}))}
let qa0300Mesh=null,qa0300Expected=null,qa0300Mode='stock',qa0300Draw=[],qa0300Tint='ordinary';
const qa0300OrigDraw=v73DrawMuscle,qa0300OrigColor=highlightColor;
const qa0300Colors={v59Lat:[.05,.24,1],v59TrapUpper:[1,.85,.06],v59TrapMiddle:[.7,.3,1],v59TrapLower:[.9,.4,.05],v60DeltMid:[.05,1,.05],v60DeltPost:[1,.04,1],v60DeltAnt:[.04,.95,1],v58Levator:[1,.35,.05],v58Serratus:[.05,.8,1],v58RhomboidMajor:[.6,.3,.1]};
highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){
 if(side==='right'&&qa0300Tint==='lat'&&id==='v59Lat')return [.28,.52,.75];
 if(side==='right'&&qa0300Tint==='identify'&&qa0300Colors[id])return qa0300Colors[id];
 return qa0300OrigColor(id,base,side)
};
function qa0300Match(){
 const p=v56ReadPose(),b=qa0300Bones(),e=qa0300Expected;return v56Side==='right'&&!v56DrawMirror&&settings.sync&&p.elev===86&&p.plane===90&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))&&Object.keys(e).every(n=>Object.keys(e[n]).every(k=>e[n][k].every((v,i)=>Math.abs(v-b[n][k][i])<=1e-12)))
}
v73DrawMuscle=function(spec,m){
 if(spec.id==='v59Lat'&&qa0300Mode==='native'&&qa0300Match()){
  gl.useProgram(program);drawPart(qa0300Mesh,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa0300Draw.push({kind:'lat',angle:settings.elev,count:qa0300Mesh.count});return true
 }return qa0300OrigDraw(spec,m)
};
window.__qa0300={
 async load(){
   if(SOFTWARE||typeof gl.getBufferSubData==='function')throw Error('actual original WebGL1 required');
   const m=await(await fetch('/payload/receipt.json')).json(),e=await(await fetch('/payload/lat86-display0300.json')).json();qa0300Expected=e.rig;
   const v=await(await fetch('/payload/'+m.v)).arrayBuffer(),f=await(await fetch('/payload/'+m.f)).arrayBuffer();if(await sha0300(v)!==m.vSHA||await sha0300(f)!==m.fSHA)throw Error('payload SHA mismatch');const a=new Float32Array(v),b=new Uint32Array(f),pts=Array.from({length:m.vertices},(_,i)=>[a[3*i],a[3*i+1],a[3*i+2]]),sent=[];
   const old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
   try{qa0300Mesh=gpu(mesh(pts,Array.from(b)))}finally{gl.bufferData=old}
   if(sent.length!==3||await sha0300(sent[0])!==m.vSHA||await sha0300(sent[2])!==m.fSHA)throw Error('actual position/index upload mismatch');
   return {vertices:m.vertices,faces:m.faces,position:m.vSHA,index:m.fSHA,normal:await sha0300(sent[1]),backend:gl.getParameter(gl.VERSION)}
 },
 setup(view){
  qa0300Mode='stock';qa0300Tint='ordinary';
  if(v56Side!=='right')v56ChooseSide('right');setEdgeWorkspace(false);if(document.body.classList.contains('full-3d'))setImmersive(false);
  for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('normalLevatorEnable').checked=false;$('v62Mode').value='common';medicalFocus=null;$('v572Quality').value='auto';$('cameraAuto').checked=false;$('v572Fit').checked=false;$('sync').checked=true;
  for(const [k,v]of Object.entries(v56ReadPose())){const el=$(k);if(!el)continue;if(typeof v==='boolean')el.checked=false;else{el.step='any';el.value='0'}}
  $('elev').value='86';$('plane').value='90';v572Moving=false;v572Pending=false;update();state.pitch=.075;
  if(view==='oblique315'){state.yaw=315*Math.PI/180;state.target=[.67,1.48,.10];state.zoom=2.20}
  if(view==='right-lateral'){state.yaw=Math.PI/2;state.target=[.78,1.22,.05];state.zoom=2.4}
  if(view==='right-oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}
  render();gl.finish();if(!qa0300Match())throw Error('exact 86 bone guard failed '+JSON.stringify({p:v56ReadPose(),b:qa0300Bones()}))
 },
 async frame(mode,tint){qa0300Mode=mode;qa0300Tint=tint;qa0300Draw=[];const c=await __qa83.capture();return {capture:c,camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,w:canvas.width,h:canvas.height},fullPose:v56ReadPose(),bones:qa0300Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),draws:qa0300Draw.slice(),match:qa0300Match()}}
};
