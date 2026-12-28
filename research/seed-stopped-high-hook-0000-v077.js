// Research: retain a fully rendered ordinary high frame already presented
// to the user, without extra geometry work or speculative future poses.
// The progressive high cache has the same complete source/pose/camera key.
// Never capture scaled low preview, changed view, or stale async result.
let qa0000SeedEnabled=false,qa0000SeedGeneration=0,qa0000SeedPending=null,qa0000SeedTrace=[];
const qa0000SeedBase=render;
function qa0000SeedEligible(){return qa0000SeedEnabled&&qa2130HighOn&&!qa1930Enabled&&!qa2100Pending&&!qa2100PreviewFlag&&!pointers.size&&qaStageReady()&&$('v572Quality').value==='auto'&&canvas.width>0&&canvas.height>0}
render=function(){
 const hadPending=!!qa2100Pending,possible=qa0000SeedEligible();
 const r=qa0000SeedBase();
 if(hadPending||!possible||!qa0000SeedEligible()||gl.getParameter(gl.FRAMEBUFFER_BINDING)!==null)return r;
 const key=qa2130HighKey();if(qa2130HighMap.has(key)||qa0000SeedPending)return r;
 const w=canvas.width,h=canvas.height,bytes=w*h*4;if(bytes>qa2130HighLimit)return r;
 const g=qa0000SeedGeneration,t=performance.now(),raw=new Uint8Array(bytes);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),readMs=performance.now()-t;
 if(err){qa0000SeedTrace.push({kind:'read-error',err});return r}
 const z={key,g,angle:settings.elev,readMs,started:t,w,h};qa0000SeedPending=z;
 crypto.subtle.digest('SHA-256',raw).then(d=>{
  const sha=Array.from(new Uint8Array(d),x=>x.toString(16).padStart(2,'0')).join('');
  const valid=g===qa0000SeedGeneration&&qa0000SeedPending===z&&qa0000SeedEligible()&&qa2130HighKey()===key;
  if(qa0000SeedPending===z)qa0000SeedPending=null;
  if(!valid){qa0000SeedTrace.push({kind:'discard',angle:z.angle,readMs,sha,ms:performance.now()-t});return}
  const stored=qa2130HighSave(key,{w,h,raw,sha,err});qa0000SeedTrace.push({kind:'seed',angle:z.angle,readMs,sha,stored,ms:performance.now()-t,w,h,bytes})
 }).catch(e=>{if(qa0000SeedPending===z)qa0000SeedPending=null;qa0000SeedTrace.push({kind:'error',error:String(e)})});
 return r;
};
window.__qa0000Seed={
 mode(on){qa0000SeedEnabled=!!on;qa0000SeedGeneration++;qa0000SeedPending=null;qa0000SeedTrace=[]},
 status(){return {on:qa0000SeedEnabled,pending:!!qa0000SeedPending,events:qa0000SeedTrace.slice(),keys:qa2130HighMap.size,bytes:qa2130HighBytes}},
 frameCamera(){
  // Previously captured full-frame camera from the genuine 50↔55 pointer test.
  // Fixed across the compared operations, not a user-facing default.
  state.yaw=Math.PI;state.pitch=.075;state.target=[-.2676475950176378,.7069858546202128,-.26060073035764353];state.zoom=6.936414659371818;
  $('cameraAuto').checked=false;$('v572Fit').checked=false;v572ManualFraming=true;v572OrbitNeedsFit=false;render();gl.finish();
  return {yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom};
 }
};
