// Research-only ordinary presented high frame GPU copy, async PBO readback
// and exact SHA verification. No speculative poses or extra body renders.
// Never retain a pending copy after real input or a scene key change.
let qa0000SeedEnabled=false,qa0000SeedGeneration=0,qa0000SeedPending=null,qa0000SeedTrace=[];
const qa0000SeedBase=render;
function qa0000SeedEligible(){return qa0000SeedEnabled&&qa2130HighOn&&!qa1930Enabled&&!qa2100Pending&&!qa2100PreviewFlag&&!pointers.size&&qaStageReady()&&$('v572Quality').value==='auto'&&canvas.width>0&&canvas.height>0}
function qa0000Valid(z){return qa0000SeedPending===z&&z.g===qa0000SeedGeneration&&qa0000SeedEligible()&&qa2130HighKey()===z.key}
function qa0000Clean(z,keepTexture=false){
 if(!z)return;if(z.sync){gl.deleteSync(z.sync);z.sync=null}if(z.pbo){gl.deleteBuffer(z.pbo);z.pbo=null}if(z.tex&&!keepTexture){gl.deleteTexture(z.tex);z.tex=null}if(qa0000SeedPending===z)qa0000SeedPending=null;
}
function qa0000Store(z,sha){
 const bytes=z.w*z.h*4;if(bytes>qa2130HighLimit)return false;
 while(qa2130HighMap.size>=3||qa2130HighBytes+bytes>qa2130HighLimit){const [k,v]=qa2130HighMap.entries().next().value;gl.deleteTexture(v.tex);qa2130HighMap.delete(k);qa2130HighBytes-=v.bytes}
 if(qa2130HighMap.has(z.key)){const old=qa2130HighMap.get(z.key);gl.deleteTexture(old.tex);qa2130HighMap.delete(z.key);qa2130HighBytes-=old.bytes}
 qa2130HighMap.set(z.key,{tex:z.tex,w:z.w,h:z.h,bytes,highlight:z.highlight,sha});qa2130HighBytes+=bytes;return true
}
function qa0000Poll(z){
 if(!qa0000Valid(z)){qa0000SeedTrace.push({kind:'discard',angle:z.angle,phase:'fence',ms:performance.now()-z.started});qa0000Clean(z);return}
 const status=gl.clientWaitSync(z.sync,0,0);if(status===gl.TIMEOUT_EXPIRED){setTimeout(()=>qa0000Poll(z),16);return}
 if(status!==gl.ALREADY_SIGNALED&&status!==gl.CONDITION_SATISFIED){qa0000SeedTrace.push({kind:'error',phase:'fence',status});qa0000Clean(z);return}
 const t=performance.now(),raw=new Uint8Array(z.w*z.h*4),prev=gl.getParameter(gl.PIXEL_PACK_BUFFER_BINDING);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,z.pbo);gl.getBufferSubData(gl.PIXEL_PACK_BUFFER,0,raw);gl.bindBuffer(gl.PIXEL_PACK_BUFFER,prev);const err=gl.getError(),readMs=performance.now()-t;gl.deleteSync(z.sync);z.sync=null;gl.deleteBuffer(z.pbo);z.pbo=null;
 if(err){qa0000SeedTrace.push({kind:'error',phase:'read',err});qa0000Clean(z);return}
 crypto.subtle.digest('SHA-256',raw).then(d=>{
  const sha=Array.from(new Uint8Array(d),x=>x.toString(16).padStart(2,'0')).join(''),valid=qa0000Valid(z);
  if(!valid){qa0000SeedTrace.push({kind:'discard',angle:z.angle,phase:'sha',ms:performance.now()-z.started});qa0000Clean(z);return}
  const stored=qa0000Store(z,sha);qa0000Clean(z,stored);qa0000SeedTrace.push({kind:'seed',angle:z.angle,copyMs:z.copyMs,queueMs:z.queueMs,readMs,sha,stored,ms:performance.now()-z.started,w:z.w,h:z.h,bytes:raw.byteLength})
 }).catch(e=>{qa0000SeedTrace.push({kind:'error',error:String(e)});qa0000Clean(z)})
}
render=function(){
 const possible=qa0000SeedEligible(),hadPending=!!qa2100Pending,r=qa0000SeedBase();
 if(hadPending||!possible||!qa0000SeedEligible()||gl.getParameter(gl.FRAMEBUFFER_BINDING)!==null)return r;
 const key=qa2130HighKey();if(qa2130HighMap.has(key)||qa0000SeedPending)return r;
 const w=canvas.width,h=canvas.height,bytes=w*h*4;if(bytes>qa2130HighLimit)return r;
 const z={key,g:qa0000SeedGeneration,angle:settings.elev,started:performance.now(),w,h,highlight:highlightDrawn,tex:gl.createTexture(),pbo:gl.createBuffer(),sync:null};
 let active=gl.getParameter(gl.ACTIVE_TEXTURE);gl.activeTexture(gl.TEXTURE0);const old=gl.getParameter(gl.TEXTURE_BINDING_2D);gl.bindTexture(gl.TEXTURE_2D,z.tex);
 for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);
 gl.copyTexImage2D(gl.TEXTURE_2D,0,gl.RGBA,0,0,w,h,0);const ce=gl.getError();z.copyMs=performance.now()-z.started;gl.bindTexture(gl.TEXTURE_2D,old);gl.activeTexture(active);
 if(ce){qa0000SeedTrace.push({kind:'error',phase:'texture-copy',err:ce});qa0000Clean(z);return r}
 const pbo=gl.getParameter(gl.PIXEL_PACK_BUFFER_BINDING),t=performance.now();gl.bindBuffer(gl.PIXEL_PACK_BUFFER,z.pbo);gl.bufferData(gl.PIXEL_PACK_BUFFER,bytes,gl.STREAM_READ);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,0);const err=gl.getError();gl.bindBuffer(gl.PIXEL_PACK_BUFFER,pbo);z.sync=gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE,0);gl.flush();z.queueMs=performance.now()-t;
 if(err||!z.sync){qa0000SeedTrace.push({kind:'error',phase:'pbo',err});qa0000Clean(z);return r}
 qa0000SeedPending=z;setTimeout(()=>qa0000Poll(z),0);return r;
};
window.__qa0000Seed={
 mode(on){qa0000SeedGeneration++;qa0000Clean(qa0000SeedPending);qa0000SeedEnabled=!!on;qa0000SeedTrace=[]},
 status(){return {on:qa0000SeedEnabled,pending:!!qa0000SeedPending,events:qa0000SeedTrace.slice(),keys:qa2130HighMap.size,bytes:qa2130HighBytes}},
 frameCamera(){const t=performance.now();state.yaw=Math.PI;state.pitch=.075;state.target=[-.2676475950176378,.7069858546202128,-.26060073035764353];state.zoom=6.936414659371818;$('cameraAuto').checked=false;$('v572Fit').checked=false;v572ManualFraming=true;v572OrbitNeedsFit=false;render();const jsMs=performance.now()-t;gl.finish();return {yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom,jsMs,finishMs:performance.now()-t}}
};
