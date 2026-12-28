/* Research: render one complete native high-resolution same-pose frame in
   bounded ordered stages into an independent native MSAA framebuffer.
   Yield between stages; if the exact scene key changes, abandon the work
   without presenting a stale frame. No manual sample / geometry reduction. */
let qaStageSeq=0;
const qaStagePause=()=>new Promise(r=>setTimeout(r,0));
function qaStageReady(){return !v572Moving&&!v572Pending&&!SOFTWARE&&realReady&&handReady&&v58Meshes.size===17&&v73HeadParts.size===22&&settings.scapulaDisplay==='opaque'&&!medicalFocus&&!highlightState.ids.size&&!highlightOnly&&!$('normalLevatorEnable').checked&&!$('rigAxes').checked&&!$('rigLandmarks').checked&&!$('rigAttachments').checked&&!$('rigSurface').checked}
function qaStageSteps(){
 const steps=[{name:'clear',draw(){v76NormalRendered=false;gl.clearColor(.053,.091,.145,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);gl.enable(gl.DEPTH_TEST);gl.disable(gl.CULL_FACE);gl.disable(gl.BLEND);gl.depthMask(true);v56DrawMirror=false}}];
 if(settings.rib){
  const items=v57VisibleTorso();
  for(let i=0;i<items.length;i+=10){const rows=items.slice(i,i+10);steps.push({name:'torso-'+i,draw(){for(const {g,color,id} of rows){const a=v73TorsoPose(id);drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0)}}})}
 }
 steps.push({name:'head',draw(){v56RefreshOther();v73DrawHead();v76DrawSurfaceDiagnostics()}});
 if($('v56Both').checked){steps.push({name:'inactive-arm',draw(){try{v56DrawMirror=v56Inactive()==='left';v56WithOther(()=>{drawArm();v76DrawRigDiagnostics()})}finally{v56DrawMirror=false}}})}
 steps.push({name:'active-arm',draw(){try{v56DrawMirror=v56Side==='left';drawArm();v76DrawRigDiagnostics()}finally{v56DrawMirror=false}}});
 return steps
}
async function qaStageRun(opts={}){
 if(!qaStageReady())return {eligible:false};
 const id=++qaStageSeq,w=canvas.width,h=canvas.height,c=qa2030Info(),fmt=qa2030Formats(c);
 if(!fmt)return {eligible:false,reason:'native format unsupported',native:c};
 const q=qa2030Ensure(w,h,c,fmt);if(!q)return {eligible:false,reason:'memory limit'};
 v56RefreshOther();const key=qa1930Key(),steps=qaStageSteps(),times=[],heart=[],start=performance.now();let beats=0,presented=false;let t0=start;
 const interval=setInterval(()=>{heart.push(performance.now()-t0);t0=performance.now();beats++},20);
 let abortReason=null;const oldHighlight=highlightDrawn;highlightDrawn=0;
 try{
  for(let i=0;i<steps.length;i++){
   if(qaStageSeq!==id||!qaStageReady()||qa1930Key()!==key||canvas.width!==w||canvas.height!==h){abortReason='scene-changed';break}
   const a=performance.now();gl.bindFramebuffer(gl.FRAMEBUFFER,q.fb);gl.viewport(0,0,w,h);steps[i].draw();gl.finish();let e=gl.getError();if(e)throw Error('stage '+steps[i].name+' GL '+e);
   gl.bindFramebuffer(gl.FRAMEBUFFER,null);times.push({name:steps[i].name,ms:performance.now()-a});
   // Test-only callback: update the same real controls at a known yield.
   if(opts.interruptAfter===i){$('elev').value=String(opts.interruptPose);$('elev').dispatchEvent(new Event('input',{bubbles:true}));}
   await qaStagePause();
  }
  if(abortReason===null&&(qaStageSeq!==id||!qaStageReady()||qa1930Key()!==key||canvas.width!==w||canvas.height!==h))abortReason='scene-changed-before-resolve';
  if(abortReason)return {eligible:true,id,aborted:true,reason:abortReason,presented:false,times,beats,heart,maxStage:Math.max(0,...times.map(x=>x.ms)),total:performance.now()-start,angle:settings.elev,requested:+$('elev').value};
  let a=performance.now();q.highlight=highlightDrawn;gl.bindFramebuffer(gl.READ_FRAMEBUFFER,q.fb);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,q.resolve);gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);if(gl.getError())throw Error('stage resolve failed');gl.bindFramebuffer(gl.FRAMEBUFFER,null);qa1930Replay(q);gl.finish();times.push({name:'resolve-present',ms:performance.now()-a});presented=true;
  const raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),png=canvas.toDataURL('image/png'),done=performance.now();
  const sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),x=>x.toString(16).padStart(2,'0')).join('');
  return {eligible:true,id,aborted:false,presented,w,h,sha,png,err,times,beats,heart,maxStage:Math.max(...times.map(x=>x.ms)),total:done-start,angle:settings.elev,requested:+$('elev').value,native:c,bytes:q.bytes}
 }finally{clearInterval(interval);if(!presented)highlightDrawn=oldHighlight;v56DrawMirror=false;gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.bindRenderbuffer(gl.RENDERBUFFER,null)}
}
window.__qaStage={run:qaStageRun,cancel(){qaStageSeq++}};
