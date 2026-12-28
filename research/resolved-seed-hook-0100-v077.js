/* Research only: own the texture already resolved by the exact native
   offscreen high frame, instead of forcing a default framebuffer copy.
   A fence precedes offscreen verification; invalid scene keys discard it.
   No production change or speculative poses. */
let qa0100Enabled=false,qa0100Generation=0,qa0100Pending=null,qa0100Trace=[],qa0100Initial=null;
function qa0100Eligible(){return qa0100Enabled&&qa2130HighOn&&!qa1930Enabled&&!qa2100Pending&&!qa2100PreviewFlag&&!pointers.size&&qaStageReady()&&$('v572Quality').value==='auto'&&canvas.width>0&&canvas.height>0}
const qa0100Digest=async raw=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),x=>x.toString(16).padStart(2,'0')).join('');
function qa0100Cleanup(z,keep=false){if(!z)return;if(z.fence){gl.deleteSync(z.fence);z.fence=null}if(z.tex&&!keep){gl.deleteTexture(z.tex);z.tex=null}if(qa0100Pending===z)qa0100Pending=null;}
function qa0100Valid(z){return qa0100Pending===z&&z.g===qa0100Generation&&qa0100Eligible()&&qa2130HighKey()===z.key}
function qa0100Store(z,sha){const bytes=z.w*z.h*4;if(bytes>qa2130HighLimit)return false;while(qa2130HighMap.size>=3||qa2130HighBytes+bytes>qa2130HighLimit){const [k,v]=qa2130HighMap.entries().next().value;gl.deleteTexture(v.tex);qa2130HighMap.delete(k);qa2130HighBytes-=v.bytes}
 if(qa2130HighMap.has(z.key)){const old=qa2130HighMap.get(z.key);gl.deleteTexture(old.tex);qa2130HighMap.delete(z.key);qa2130HighBytes-=old.bytes}
 qa2130HighMap.set(z.key,{tex:z.tex,w:z.w,h:z.h,bytes,highlight:z.highlight,sha});qa2130HighBytes+=bytes;return true}
function qa0100Poll(z){
 if(!qa0100Valid(z)){qa0100Trace.push({kind:'discard',angle:z.angle,phase:'fence',ms:performance.now()-z.started});qa0100Cleanup(z);return}
 const status=gl.clientWaitSync(z.fence,0,0);if(status===gl.TIMEOUT_EXPIRED){if(performance.now()-z.started>15000){qa0100Trace.push({kind:'error',phase:'fence-timeout'});qa0100Cleanup(z);return}setTimeout(()=>qa0100Poll(z),16);return}
 if(status!==gl.ALREADY_SIGNALED&&status!==gl.CONDITION_SATISFIED){qa0100Trace.push({kind:'error',phase:'fence',status});qa0100Cleanup(z);return}
 gl.deleteSync(z.fence);z.fence=null;
 const t=performance.now(),f=gl.createFramebuffer(),read=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING),pack=gl.getParameter(gl.PIXEL_PACK_BUFFER_BINDING),raw=new Uint8Array(z.w*z.h*4);
 let err=0,complete=0;
 try{gl.bindFramebuffer(gl.READ_FRAMEBUFFER,f);gl.framebufferTexture2D(gl.READ_FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,z.tex,0);complete=gl.checkFramebufferStatus(gl.READ_FRAMEBUFFER);if(complete===gl.FRAMEBUFFER_COMPLETE){gl.bindBuffer(gl.PIXEL_PACK_BUFFER,null);gl.readPixels(0,0,z.w,z.h,gl.RGBA,gl.UNSIGNED_BYTE,raw);err=gl.getError()}}
 finally{gl.bindBuffer(gl.PIXEL_PACK_BUFFER,pack);gl.bindFramebuffer(gl.READ_FRAMEBUFFER,read);gl.deleteFramebuffer(f)}
 const readMs=performance.now()-t;
 if(complete!==gl.FRAMEBUFFER_COMPLETE||err){qa0100Trace.push({kind:'error',phase:'read',err,complete});qa0100Cleanup(z);return}
 qa0100Digest(raw).then(sha=>{if(!qa0100Valid(z)){qa0100Trace.push({kind:'discard',angle:z.angle,phase:'sha'});qa0100Cleanup(z);return}const stored=qa0100Store(z,sha);qa0100Cleanup(z,stored);qa0100Trace.push({kind:'seed',angle:z.angle,sha,stored,detachMs:z.detachMs,readMs,ms:performance.now()-z.started,w:z.w,h:z.h,bytes:raw.byteLength,method:'owned resolved texture'})}).catch(e=>{qa0100Trace.push({kind:'error',error:String(e)});qa0100Cleanup(z)})
}
function qa0100Detach(q,key){
 if(!qa0100Eligible()||qa0100Pending||qa2130HighMap.has(key)||!q?.tex||q.w*q.h*4>qa2130HighLimit)return false;
 const start=performance.now(),active=gl.getParameter(gl.ACTIVE_TEXTURE),prevRead=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING),prevDraw=gl.getParameter(gl.DRAW_FRAMEBUFFER_BINDING),oldTex=q.tex,newTex=gl.createTexture();gl.activeTexture(gl.TEXTURE0);const prevTex=gl.getParameter(gl.TEXTURE_BINDING_2D);let ok=false,err=0,status=0;
 try{gl.bindTexture(gl.TEXTURE_2D,newTex);for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,q.w,q.h,0,gl.RGBA,gl.UNSIGNED_BYTE,null);
  gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,q.resolve);gl.framebufferTexture2D(gl.DRAW_FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,newTex,0);status=gl.checkFramebufferStatus(gl.DRAW_FRAMEBUFFER);err=gl.getError();ok=status===gl.FRAMEBUFFER_COMPLETE&&err===0;
  if(!ok)gl.framebufferTexture2D(gl.DRAW_FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,oldTex,0);
 }finally{gl.bindFramebuffer(gl.READ_FRAMEBUFFER,prevRead);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,prevDraw);gl.bindTexture(gl.TEXTURE_2D,prevTex);gl.activeTexture(active)}
 if(!ok){gl.deleteTexture(newTex);qa0100Trace.push({kind:'error',phase:'detach',err,status});return false}
 const fence=gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE,0);gl.flush();q.tex=newTex;
 if(!fence){gl.deleteTexture(oldTex);qa0100Trace.push({kind:'error',phase:'fence-create'});return false}
 const z={g:qa0100Generation,key,tex:oldTex,angle:settings.elev,w:q.w,h:q.h,highlight:q.highlight,fence,started:start,detachMs:performance.now()-start};qa0100Pending=z;setTimeout(()=>qa0100Poll(z),0);return true
}
window.__qa0000Seed={
 mode(on){qa0100Generation++;qa0100Cleanup(qa0100Pending);qa0100Enabled=!!on;qa0100Trace=[];qa0100Initial=null},
 status(){return {on:qa0100Enabled,pending:!!qa0100Pending,events:qa0100Trace.slice(),keys:qa2130HighMap.size,bytes:qa2130HighBytes}},
 frameCamera(){const start=performance.now();state.yaw=Math.PI;state.pitch=.075;state.target=[-.2676475950176378,.7069858546202128,-.26060073035764353];state.zoom=6.936414659371818;$('cameraAuto').checked=false;$('v572Fit').checked=false;v572ManualFraming=true;v572OrbitNeedsFit=false;
  const old=qa2030Enabled,frames=qa2030Stat.frames;qa2030Enabled=qa0100Enabled&&qa0100Eligible();try{render()}finally{qa2030Enabled=old}const renderMs=performance.now()-start,nativeUsed=qa2030Stat.frames>frames,seeded=nativeUsed&&qa0100Detach(qa2030Target,qa2130HighKey()),jsMs=performance.now()-start;gl.finish();const finishMs=performance.now()-start,t=performance.now(),raw=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError();qa0100Initial={raw,err};return {yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,renderMs,jsMs,finishMs,readMs:performance.now()-t,nativeUsed,seeded,resourceBytes:qa2030Target?.bytes||0};
 },
 async initialProof(){const q=qa0100Initial;if(!q)throw Error('no initial actual frame');qa0100Initial=null;return {sha:await qa0100Digest(q.raw),err:q.err,bytes:q.raw.byteLength}}
};