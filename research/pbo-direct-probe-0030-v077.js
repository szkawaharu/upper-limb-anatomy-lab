/* Research-only default-framebuffer PBO and framebuffer blit probe.
   Exact independent source frame. No application cache insertion. */
window.__qaDirectProbe=async function(kind){
 const w=canvas.width,h=canvas.height,bytes=w*h*4,drain=()=>{let a=[];for(let i=0;i<8;i++){let e=gl.getError();if(!e)break;a.push(e)}return a},digest=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),x=>x.toString(16).padStart(2,'0')).join('');
 const prevRead=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING),prevDraw=gl.getParameter(gl.DRAW_FRAMEBUFFER_BINDING),prevPbo=gl.getParameter(gl.PIXEL_PACK_BUFFER_BINDING),prevRender=gl.getParameter(gl.RENDERBUFFER_BINDING);
 const r={kind,w,h,angle:settings.elev,visible:__qa2230.status().visible,beforeErrors:drain(),sampleCount:gl.getParameter(gl.SAMPLES),heart:[]};let pbo=null,fence=null,fb=null,rb=null,raw=null;
 const restore=()=>{gl.bindFramebuffer(gl.READ_FRAMEBUFFER,prevRead);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,prevDraw);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,prevPbo);gl.bindRenderbuffer(gl.RENDERBUFFER,prevRender)};
 try{
  // For blit variants build the destination before starting the source draw.
  if(kind.startsWith('blit')){fb=gl.createFramebuffer();rb=gl.createRenderbuffer();gl.bindRenderbuffer(gl.RENDERBUFFER,rb);gl.renderbufferStorage(gl.RENDERBUFFER,kind==='blit-rgb'?gl.RGB8:gl.RGBA8,w,h);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,fb);gl.framebufferRenderbuffer(gl.DRAW_FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.RENDERBUFFER,rb);r.destStatus=gl.checkFramebufferStatus(gl.DRAW_FRAMEBUFFER);r.allocErrors=drain();restore()}
  const start=performance.now();render();r.renderJs=performance.now()-start;r.renderErrors=drain();r.readDefault=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING)===null;r.drawDefault=gl.getParameter(gl.DRAW_FRAMEBUFFER_BINDING)===null;
  if(!r.readDefault||!r.drawDefault)throw Error('not default framebuffer');
  if(kind==='reference'){raw=new Uint8Array(bytes);let t=performance.now();gl.bindBuffer(gl.PIXEL_PACK_BUFFER,null);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);r.readMs=performance.now()-t;r.readErrors=drain();}
  else if(kind==='pbo'){pbo=gl.createBuffer();gl.bindBuffer(gl.PIXEL_PACK_BUFFER,pbo);let t=performance.now();gl.bufferData(gl.PIXEL_PACK_BUFFER,bytes,gl.STREAM_READ);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,0);r.queueErrors=drain();fence=gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE,0);gl.flush();r.queueMs=performance.now()-t;restore();let last=performance.now(),ended=null;
   if(fence&&!r.queueErrors.length){for(let i=0;i<240;i++){const status=gl.clientWaitSync(fence,0,0);if(status!==gl.TIMEOUT_EXPIRED){ended=status;break}await new Promise(y=>setTimeout(y,16));const now=performance.now();r.heart.push(now-last);last=now}r.waitMs=performance.now()-last+r.heart.reduce((a,b)=>a+b,0);r.fenceStatus=ended;
    if(ended===gl.ALREADY_SIGNALED||ended===gl.CONDITION_SATISFIED){raw=new Uint8Array(bytes);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,pbo);t=performance.now();gl.getBufferSubData(gl.PIXEL_PACK_BUFFER,0,raw);r.readMs=performance.now()-t;r.readErrors=drain()}
   }
  }else if(r.destStatus===gl.FRAMEBUFFER_COMPLETE&&!r.allocErrors.length){
   gl.bindFramebuffer(gl.READ_FRAMEBUFFER,null);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,fb);let t=performance.now();gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);r.blitMs=performance.now()-t;r.blitErrors=drain();if(!r.blitErrors.length){gl.bindFramebuffer(gl.READ_FRAMEBUFFER,fb);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,null);raw=new Uint8Array(bytes);t=performance.now();gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);r.readMs=performance.now()-t;r.readErrors=drain()}
  }
 }catch(e){r.error=String(e)}finally{restore();if(fence)gl.deleteSync(fence);if(pbo)gl.deleteBuffer(pbo);if(fb)gl.deleteFramebuffer(fb);if(rb)gl.deleteRenderbuffer(rb);r.cleanupErrors=drain()}
 if(raw)r.sha=await digest(raw);r.maxHeartbeat=r.heart.length?Math.max(...r.heart):null;return r;
};