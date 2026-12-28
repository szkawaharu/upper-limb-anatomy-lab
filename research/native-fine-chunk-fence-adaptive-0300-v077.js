/* Research high refinement with exact source-derived per-mesh draw yields.
   No production code changed. Native multisample color/depth, 4 draws per
   slice maximum, scene-key cancellation and actual trusted pointer test. */
let qaFineSeq=0,qaFineLive=null,qa0230FenceMode=0;
window.__qaFenceMode=n=>{if(qaFineLive?.running)throw Error('live stage');if(n!==0&&n!==1&&n!==2)throw Error('mode');qa0230FenceMode=n};
function* qaFineAll(){
 v76NormalRendered=false;gl.clearColor(.053,.091,.145,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);gl.enable(gl.DEPTH_TEST);gl.disable(gl.CULL_FACE);gl.disable(gl.BLEND);gl.depthMask(true);v56DrawMirror=false;
 if(settings.rib)for(const {g,color,id} of v57VisibleTorso()){const a=v73TorsoPose(id);yield* qa0200Chunk('torso:'+id,()=>drawPart(g,a?.q||ID,a?sub(a.p,qr(a.q,a.rest)):OR,color,1,0))}
 v56RefreshOther();const head=qaFineHead();for(let k=head.next();!k.done;k=head.next())yield k.value||{name:'head',heavy:false};v76DrawSurfaceDiagnostics();
 if($('v56Both').checked){
  const iter=qaFineArm();
  for(;;){let k;try{v56DrawMirror=v56Inactive()==='left';k=v56WithOther(()=>iter.next())}finally{v56DrawMirror=false}if(k.done)break;yield {...(k.value||{name:'unnamed',heavy:false}),name:'inactive:'+(k.value?.name||'unnamed')}}
  v56DrawMirror=v56Inactive()==='left';try{v56WithOther(()=>v76DrawRigDiagnostics())}finally{v56DrawMirror=false}
 }
 const iter=qaFineArm();for(;;){let k;try{v56DrawMirror=v56Side==='left';k=iter.next()}finally{v56DrawMirror=false}if(k.done)break;yield {...(k.value||{name:'unnamed',heavy:false}),name:'active:'+(k.value?.name||'unnamed')}}
 v56DrawMirror=v56Side==='left';try{v76DrawRigDiagnostics()}finally{v56DrawMirror=false}
}
async function qaFineRun(opts={}){
 if(!qaStageReady())return {eligible:false};const id=++qaFineSeq,w=canvas.width,h=canvas.height,c=qa2030Info(),fmt=qa2030Formats(c);if(!fmt)return {eligible:false};
 const q=qa2030Ensure(w,h,c,fmt);if(!q)return {eligible:false};v56RefreshOther();const key=qa1930Key(),iter=qaFineAll(),times=[],heart=[],start=performance.now();let t0=start,beats=0,presented=false,done=false,draws=0;qaFineLive={id,running:true,slices:0,draws:0,seenHeavy:false,last:[]};const oldHighlight=highlightDrawn;highlightDrawn=0;
 const interval=setInterval(()=>{heart.push(performance.now()-t0);t0=performance.now();beats++},20);
 try{
  while(!done){
   if(qaFineSeq!==id||!qaStageReady()||qa1930Key()!==key||canvas.width!==w||canvas.height!==h)return {eligible:true,id,aborted:true,presented:false,times,draws,beats,heart,maxStage:Math.max(0,...times.map(x=>x.ms)),total:performance.now()-start,angle:settings.elev,requested:+$('elev').value};
   const a=performance.now(),labels=[];gl.bindFramebuffer(gl.FRAMEBUFFER,q.fb);gl.viewport(0,0,w,h);
   for(let i=0;i<(qa0230FenceMode===2?12:4);i++){const k=iter.next();if(k.done){done=true;break}labels.push(k.value);draws++;if(k.value?.heavy||qa0230FenceMode===2&&performance.now()-a>=5)break}
   if(!qa0230FenceMode){
    gl.finish();if(gl.getError())throw Error('fine stage GL failure');gl.bindFramebuffer(gl.FRAMEBUFFER,null);times.push({labels,ms:performance.now()-a});qaFineLive={id,running:true,slices:times.length,draws,seenHeavy:!!qaFineLive?.seenHeavy||labels.some(z=>z?.name==='active:deep:v59TrapUpper'),last:labels,inFlight:false};
   }else{
    // Fence only the current ordered offscreen slice; never present partial
    // work. Actual input may cancel while GPU work is outstanding.
    const fence=gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE,0);if(!fence)throw Error('fence unavailable');gl.flush();gl.bindFramebuffer(gl.FRAMEBUFFER,null);
    const submitMs=performance.now()-a;let polls=0,pollMaxMs=0,aborted=false;
    qaFineLive={id,running:true,slices:times.length+1,draws,seenHeavy:!!qaFineLive?.seenHeavy||labels.some(z=>z?.name==='active:deep:v59TrapUpper'),last:labels,inFlight:true};
    try{
     for(;;){
      if(qaFineSeq!==id||!qaStageReady()||qa1930Key()!==key||canvas.width!==w||canvas.height!==h){aborted=true;break}
      const t=performance.now(),status=gl.clientWaitSync(fence,0,0);polls++;pollMaxMs=Math.max(pollMaxMs,performance.now()-t);
      if(status===gl.ALREADY_SIGNALED||status===gl.CONDITION_SATISFIED)break;
      if(status!==gl.TIMEOUT_EXPIRED)throw Error('fence wait failed '+status);
      await new Promise(r=>setTimeout(r,opts.pauseMs||0))
     }
    }finally{gl.deleteSync(fence)}
    times.push({labels,ms:performance.now()-a,submitMs,pollMaxMs,polls,aborted});
    if(aborted)return {eligible:true,id,aborted:true,presented:false,times,draws,beats,heart,maxStage:Math.max(0,...times.map(x=>x.ms)),total:performance.now()-start,angle:settings.elev,requested:+$('elev').value};
    if(gl.getError())throw Error('fine stage GL failure');
    qaFineLive={id,running:true,slices:times.length,draws,seenHeavy:!!qaFineLive?.seenHeavy||labels.some(z=>z?.name==='active:deep:v59TrapUpper'),last:labels,inFlight:false};
   }
   await new Promise(r=>setTimeout(r,opts.pauseMs||0))
  }
  if(qaFineSeq!==id||!qaStageReady()||qa1930Key()!==key||canvas.width!==w||canvas.height!==h)return {eligible:true,id,aborted:true,presented:false,times,draws,beats,heart,requested:+$('elev').value};
  const a=performance.now();q.highlight=highlightDrawn;gl.bindFramebuffer(gl.READ_FRAMEBUFFER,q.fb);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,q.resolve);gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);if(gl.getError())throw Error('fine resolve failed');gl.bindFramebuffer(gl.FRAMEBUFFER,null);qa1930Replay(q);gl.finish();times.push({labels:['resolve'],ms:performance.now()-a});presented=true;
  const raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),png=canvas.toDataURL('image/png'),end=performance.now();if(window.__qaHighCapture)window.__qaHighCapture({raw,w,h,err});const sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),x=>x.toString(16).padStart(2,'0')).join('');
  return {eligible:true,id,aborted:false,presented,w,h,sha,png,err,times,draws,beats,heart,maxStage:Math.max(...times.map(x=>x.ms)),total:end-start,angle:settings.elev,requested:+$('elev').value,bytes:q.bytes}
 }finally{clearInterval(interval);if(!presented)highlightDrawn=oldHighlight;v56DrawMirror=false;gl.bindFramebuffer(gl.FRAMEBUFFER,null);qaFineLive={id,running:false,slices:times.length,draws}}
}
window.__qaFine={run:qaFineRun,status(){return qaFineLive},cancel(){qaFineSeq++}};
