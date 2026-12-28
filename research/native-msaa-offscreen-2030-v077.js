/* Research: keep hardware/native multisample rasterization and resolve
   to a same-size RGBA8 texture; no manual shifted sample reconstruction.
   Identical source/draw calls and normal high-resolution pixel comparison.
   Offscreen resource use capped; no production changes. */
let qa2030Enabled=false,qa2030Target=null,qa2030Stat={frames:0,fallback:0,allocations:0,drawMs:0,resolveMs:0,copyMs:0},qa2030Probe=null;
const qa2030Base=drawScene,qa2030Limit=48*1024*1024;
function qa2030Info(){
 const caps={samples:gl.getParameter(gl.SAMPLES),sampleBuffers:gl.getParameter(gl.SAMPLE_BUFFERS),color:['RED_BITS','GREEN_BITS','BLUE_BITS','ALPHA_BITS'].map(k=>gl.getParameter(gl[k])),depth:gl.getParameter(gl.DEPTH_BITS),stencil:gl.getParameter(gl.STENCIL_BITS)};
 return caps;
}
function qa2030Formats(c){
 if(c.color.slice(0,3).some(x=>x!==8)||c.samples<2||c.sampleBuffers!==1)return null;
 const depth=c.depth===24&&c.stencil===0?gl.DEPTH_COMPONENT24:c.depth===16&&c.stencil===0?gl.DEPTH_COMPONENT16:c.depth===24&&c.stencil===8?gl.DEPTH24_STENCIL8:null;
 if(!depth)return null;
 const ca=Array.from(gl.getInternalformatParameter(gl.RENDERBUFFER,gl.RGBA8,gl.SAMPLES)),da=Array.from(gl.getInternalformatParameter(gl.RENDERBUFFER,depth,gl.SAMPLES));
 if(!ca.includes(c.samples)||!da.includes(c.samples))return null;
 return {color:gl.RGBA8,depth,attachment:c.stencil?gl.DEPTH_STENCIL_ATTACHMENT:gl.DEPTH_ATTACHMENT};
}
function qa2030Msaa(w,h,c,fmt){
 const fb=gl.createFramebuffer(),color=gl.createRenderbuffer(),depth=gl.createRenderbuffer();
 gl.bindFramebuffer(gl.FRAMEBUFFER,fb);gl.bindRenderbuffer(gl.RENDERBUFFER,color);gl.renderbufferStorageMultisample(gl.RENDERBUFFER,c.samples,fmt.color,w,h);gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.RENDERBUFFER,color);
 gl.bindRenderbuffer(gl.RENDERBUFFER,depth);gl.renderbufferStorageMultisample(gl.RENDERBUFFER,c.samples,fmt.depth,w,h);gl.framebufferRenderbuffer(gl.FRAMEBUFFER,fmt.attachment,gl.RENDERBUFFER,depth);
 if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('native MSAA FBO incomplete');
 return {fb,color,depth};
}
function qa2030Dispose(){
 const q=qa2030Target;if(!q)return;
 gl.deleteFramebuffer(q.fb);gl.deleteFramebuffer(q.resolve);gl.deleteRenderbuffer(q.color);gl.deleteRenderbuffer(q.depth);gl.deleteTexture(q.tex);qa2030Target=null;
}
function qa2030Ensure(w,h,c,fmt){
 const bytes=w*h*(8*c.samples+4),key=JSON.stringify([w,h,c,fmt]);if(bytes>qa2030Limit)return null;if(qa2030Target?.key===key)return qa2030Target;
 qa2030Dispose();const a=qa2030Msaa(w,h,c,fmt),resolve=gl.createFramebuffer(),tex=gl.createTexture();
 gl.bindFramebuffer(gl.FRAMEBUFFER,resolve);gl.bindTexture(gl.TEXTURE_2D,tex);
 for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);
 gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,null);gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,tex,0);
 if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('native resolve FBO incomplete');gl.bindTexture(gl.TEXTURE_2D,null);gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.bindRenderbuffer(gl.RENDERBUFFER,null);
 qa2030Stat.allocations++;return qa2030Target={...a,resolve,tex,w,h,bytes,key,c};
}
function qa2030CanUse(){
 return qa2030Enabled&&!v572Moving&&!v572Pending&&!SOFTWARE&&realReady&&handReady&&v58Meshes.size===17&&v73HeadParts.size===22&&settings.scapulaDisplay==='opaque'&&!medicalFocus&&!highlightState.ids.size&&!highlightOnly&&!$('normalLevatorEnable').checked&&!$('rigAxes').checked&&!$('rigLandmarks').checked&&!$('rigAttachments').checked&&!$('rigSurface').checked&&!gl.isContextLost()&&gl.getParameter(gl.FRAMEBUFFER_BINDING)===null;
}
function qa2030TestNativeBlit(){
 if(qa2030Probe)return qa2030Probe;
 const c=qa2030Info(),f=qa2030Formats(c);if(!f)return qa2030Probe={supported:false,c,reason:'unsupported default format'};
 const a=qa2030Msaa(4,4,c,f),b=qa2030Msaa(4,4,c,f);gl.bindFramebuffer(gl.READ_FRAMEBUFFER,a.fb);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,b.fb);gl.blitFramebuffer(0,0,4,4,0,0,4,4,gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT,gl.NEAREST);const err=gl.getError();
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.bindRenderbuffer(gl.RENDERBUFFER,null);for(const q of [a,b]){gl.deleteFramebuffer(q.fb);gl.deleteRenderbuffer(q.color);gl.deleteRenderbuffer(q.depth)}return qa2030Probe={supported:err===0,error:err,c,scope:'native multisample to multisample blit from private 4×4 FBOs'};
}
drawScene=function(){
 if(!qa2030CanUse()){if(qa2030Enabled&&!v572Moving)qa2030Stat.fallback++;return qa2030Base()}
 const c=qa2030Info(),fmt=qa2030Formats(c),w=canvas.width,h=canvas.height;if(!fmt||w*h*(8*c.samples+4)>qa2030Limit){qa2030Stat.fallback++;return qa2030Base()}
 const q=qa2030Ensure(w,h,c,fmt),t=performance.now();if(!q){qa2030Stat.fallback++;return qa2030Base()}
 try{
  gl.bindFramebuffer(gl.FRAMEBUFFER,q.fb);gl.viewport(0,0,w,h);qa2030Base();qa2030Stat.drawMs+=performance.now()-t;
  q.highlight=highlightDrawn;let z=performance.now();gl.bindFramebuffer(gl.READ_FRAMEBUFFER,q.fb);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,q.resolve);gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);
  let err=gl.getError();if(err)throw Error('native resolve error '+err);qa2030Stat.resolveMs+=performance.now()-z;gl.bindFramebuffer(gl.FRAMEBUFFER,null);z=performance.now();qa1930Replay(q);qa2030Stat.copyMs+=performance.now()-z;qa2030Stat.frames++;
 }finally{gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.bindRenderbuffer(gl.RENDERBUFFER,null)}
};
window.__qa2030={mode(on,clear=false){qa2030Enabled=!!on;if(clear){qa2030Dispose();qa2030Stat={frames:0,fallback:0,allocations:0,drawMs:0,resolveMs:0,copyMs:0}}},status(){return {...qa2030Stat,eligible:qa2030CanUse(),native:qa2030Info(),bytes:qa2030Target?.bytes||0,limit:qa2030Limit}},probe:qa2030TestNativeBlit};
