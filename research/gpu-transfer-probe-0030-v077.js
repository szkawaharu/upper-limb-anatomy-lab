/* Research-only actual default framebuffer transfer probe. Tests independent exact pixels; no cache insertion or application change. */
window.__qaSeedProbe=async function(kind){
 const trace=[],drain=()=>{let es=[];for(let k=0;k<8;k++){const e=gl.getError();if(!e)break;es.push(e)}return es};
 const w=canvas.width,h=canvas.height,bytes=w*h*4,digest=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),v=>v.toString(16).padStart(2,'0')).join('');
 const active=gl.getParameter(gl.ACTIVE_TEXTURE),prevRead=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING),prevDraw=gl.getParameter(gl.DRAW_FRAMEBUFFER_BINDING),prevPbo=gl.getParameter(gl.PIXEL_PACK_BUFFER_BINDING);let tex=null,fb=null,pbo=null,sync=null,prevTex=null,raw=null,copy=null,asyncRaw=null;const report={kind,w,h,angle:settings.elev,trace,attributes:gl.getContextAttributes(),version:gl.getParameter(gl.VERSION),visible:__qa2230.status().visible,eligible:qaStageReady(),beforeErrors:drain()};
 try{
  const started=performance.now();render();report.renderJs=performance.now()-started;report.renderErrors=drain();report.readDefault=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING)===null;report.drawDefault=gl.getParameter(gl.DRAW_FRAMEBUFFER_BINDING)===null;
  if(!report.readDefault||!report.drawDefault)throw Error('ordinary default framebuffer not bound');
  gl.activeTexture(gl.TEXTURE0);prevTex=gl.getParameter(gl.TEXTURE_BINDING_2D);tex=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,tex);for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);
  let t=performance.now();
  if(kind==='unsized')gl.copyTexImage2D(gl.TEXTURE_2D,0,gl.RGBA,0,0,w,h,0);
  else {gl.texStorage2D(gl.TEXTURE_2D,1,gl.RGBA8,w,h);report.allocErrors=drain();gl.copyTexSubImage2D(gl.TEXTURE_2D,0,0,0,0,0,w,h)}
  report.copyMs=performance.now()-t;report.copyErrors=drain();
  // Reference read of the actual ordinary source, same draw and same call.
  t=performance.now();raw=new Uint8Array(bytes);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,null);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);report.referenceReadMs=performance.now()-t;report.referenceErrors=drain();
  if(!report.copyErrors.length){
   fb=gl.createFramebuffer();gl.bindFramebuffer(gl.READ_FRAMEBUFFER,fb);gl.framebufferTexture2D(gl.READ_FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,tex,0);report.fbo=gl.checkFramebufferStatus(gl.READ_FRAMEBUFFER);report.fboErrors=drain();
   if(report.fbo===gl.FRAMEBUFFER_COMPLETE){copy=new Uint8Array(bytes);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,copy);report.copyReadErrors=drain();let changed=0,max=0;for(let i=0;i<bytes;i++){const d=Math.abs(raw[i]-copy[i]);if(d)changed++;if(d>max)max=d}report.changedBytes=changed;report.maxDifference=max}
   if(copy&&!report.copyReadErrors.length){
    pbo=gl.createBuffer();gl.bindBuffer(gl.PIXEL_PACK_BUFFER,pbo);t=performance.now();gl.bufferData(gl.PIXEL_PACK_BUFFER,bytes,gl.STREAM_READ);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,0);report.pboErrors=drain();sync=gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE,0);gl.flush();report.pboQueueMs=performance.now()-t;gl.bindBuffer(gl.PIXEL_PACK_BUFFER,null);gl.bindFramebuffer(gl.READ_FRAMEBUFFER,prevRead);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,prevDraw);gl.activeTexture(gl.TEXTURE0);gl.bindTexture(gl.TEXTURE_2D,prevTex);gl.activeTexture(active);
    if(sync&&!report.pboErrors.length){for(let i=0;i<120;i++){const s=gl.clientWaitSync(sync,0,0);if(s===gl.ALREADY_SIGNALED||s===gl.CONDITION_SATISFIED){report.fenceStatus=s;break}if(s===gl.WAIT_FAILED){report.fenceStatus=s;break}await new Promise(r=>setTimeout(r,16))}
     if(report.fenceStatus===gl.ALREADY_SIGNALED||report.fenceStatus===gl.CONDITION_SATISFIED){t=performance.now();asyncRaw=new Uint8Array(bytes);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,pbo);gl.getBufferSubData(gl.PIXEL_PACK_BUFFER,0,asyncRaw);report.bufferReadMs=performance.now()-t;report.bufferReadErrors=drain();gl.bindBuffer(gl.PIXEL_PACK_BUFFER,null)}
    }
   }
  }
 }catch(e){report.error=String(e)}finally{gl.bindBuffer(gl.PIXEL_PACK_BUFFER,prevPbo);gl.bindFramebuffer(gl.READ_FRAMEBUFFER,prevRead);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,prevDraw);if(prevTex!==null||tex){gl.activeTexture(gl.TEXTURE0);gl.bindTexture(gl.TEXTURE_2D,prevTex)}gl.activeTexture(active);if(sync)gl.deleteSync(sync);if(pbo)gl.deleteBuffer(pbo);if(fb)gl.deleteFramebuffer(fb);if(tex)gl.deleteTexture(tex);report.cleanupErrors=drain()}
 if(raw)report.refSHA=await digest(raw);if(copy)report.copySHA=await digest(copy);if(asyncRaw)report.pboSHA=await digest(asyncRaw);report.exact=!!report.refSHA&&report.refSHA===report.copySHA&&report.changedBytes===0;report.pboExact=report.exact&&report.pboSHA===report.refSHA;return report
};