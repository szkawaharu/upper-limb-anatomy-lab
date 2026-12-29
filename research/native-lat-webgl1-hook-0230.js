// Unmodified WebGL1 shader/display route; diagnostic injection only.
const sha1730=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
function qa2230Bones(){const q={};for(const k of ['clavicle','scapula','humerus']){const x=v58Anchor(k);q[k]={q:x.q,p:x.p,rest:x.rest}}return q}
window.__qa2330={
 setup(angle,view){
  if(v56Side!=='right')v56ChooseSide('right');
  setEdgeWorkspace(false);if(document.body.classList.contains('full-3d'))setImmersive(false);
  for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('normalLevatorEnable').checked=false;$('v62Mode').value='common';medicalFocus=null;
  $('v572Quality').value='auto';$('cameraAuto').checked=false;$('v572Fit').checked=false;$('sync').checked=true;
  for(const [k,v]of Object.entries(v56ReadPose())){const el=$(k);if(!el)continue;if(typeof v==='boolean')el.checked=false;else{el.step='any';el.value='0'}}
  $('elev').value=String(angle);$('plane').value='90';v572Moving=false;v572Pending=false;update();
  state.yaw=315*Math.PI/180;state.pitch=.075;state.target=[.67,1.48,.10];state.zoom=2.20;render();gl.finish();
 },
 camera(){return {yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,w:canvas.width,h:canvas.height}},
 async capture(tint){const c=await __qa83.capture();return {capture:c,camera:this.camera(),fullPose:v56ReadPose(),bones:qa2230Bones(),visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id)}}
};
