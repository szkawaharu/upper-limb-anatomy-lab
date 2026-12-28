/* Research only: retain default framebuffer actual multisample count and
 depth precision when rendering into a separate multisample framebuffer.
 No reduction of antialiasing or ordinary application source. */
let qa90Mode='ordinary',qa90Resources=null,qa90PresentProgram=null,qa90VAO=null,qa90Stats=null;
function qa90DefaultInfo(){
 const rb=gl.getParameter(gl.READ_FRAMEBUFFER_BINDING),db=gl.getParameter(gl.DRAW_FRAMEBUFFER_BINDING);
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);
 const info={samples:gl.getParameter(gl.SAMPLES),sampleBuffers:gl.getParameter(gl.SAMPLE_BUFFERS),color:[gl.getParameter(gl.RED_BITS),gl.getParameter(gl.GREEN_BITS),gl.getParameter(gl.BLUE_BITS),gl.getParameter(gl.ALPHA_BITS)],depth:gl.getParameter(gl.DEPTH_BITS),stencil:gl.getParameter(gl.STENCIL_BITS),maxSamples:gl.getParameter(gl.MAX_SAMPLES),attributes:gl.getContextAttributes()};
 gl.bindFramebuffer(gl.READ_FRAMEBUFFER,rb);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,db);return info;
}
function qa90MakeMsaa(w,h,info){
 const f=gl.createFramebuffer(),col=gl.createRenderbuffer(),depth=gl.createRenderbuffer();
 const format=info.depth>=24?gl.DEPTH_COMPONENT24:gl.DEPTH_COMPONENT16;
 gl.bindFramebuffer(gl.FRAMEBUFFER,f);gl.bindRenderbuffer(gl.RENDERBUFFER,col);gl.renderbufferStorageMultisample(gl.RENDERBUFFER,info.samples,gl.RGBA8,w,h);
 gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.RENDERBUFFER,col);
 gl.bindRenderbuffer(gl.RENDERBUFFER,depth);gl.renderbufferStorageMultisample(gl.RENDERBUFFER,info.samples,format,w,h);
 gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.DEPTH_ATTACHMENT,gl.RENDERBUFFER,depth);
 if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('multisample FBO incomplete');
 const samples=gl.getParameter(gl.SAMPLES);if(samples!==info.samples)throw Error('FBO sample mismatch '+samples+' vs '+info.samples);
 return {f,col,depth,samples,depthBits:gl.getParameter(gl.DEPTH_BITS),format};
}
function qa90ResolveTarget(w,h){
 const f=gl.createFramebuffer(),texture=gl.createTexture();gl.bindFramebuffer(gl.FRAMEBUFFER,f);gl.bindTexture(gl.TEXTURE_2D,texture);
 gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
 gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
 gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,null);gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,texture,0);
 if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('resolve FBO incomplete');
 gl.bindTexture(gl.TEXTURE_2D,null);return {f,texture};
}
function qa90Dispose(){
 const r=qa90Resources;if(!r)return;gl.deleteRenderbuffer(r.ms.col);gl.deleteRenderbuffer(r.ms.depth);gl.deleteFramebuffer(r.ms.f);
 gl.deleteTexture(r.res.texture);gl.deleteFramebuffer(r.res.f);qa90Resources=null;
}
function qa90Create(w,h,info){
 if(qa90Resources?.w===w&&qa90Resources?.h===h&&qa90Resources?.ms.samples===info.samples&&qa90Resources.info.depth===info.depth)return qa90Resources;
 if(info.samples<=0||info.stencil!==0||!info.attributes.antialias||info.depth<16)throw Error('ordinary multisample/format unavailable');
 const colSamples=Array.from(gl.getInternalformatParameter(gl.RENDERBUFFER,gl.RGBA8,gl.SAMPLES)),depthFmt=info.depth>=24?gl.DEPTH_COMPONENT24:gl.DEPTH_COMPONENT16;
 const depthSamples=Array.from(gl.getInternalformatParameter(gl.RENDERBUFFER,depthFmt,gl.SAMPLES));
 if(!colSamples.includes(info.samples)||!depthSamples.includes(info.samples))throw Error('ordinary count unsupported offscreen');
 qa90Dispose();const ms=qa90MakeMsaa(w,h,info),res=qa90ResolveTarget(w,h);if(ms.depthBits!==info.depth)throw Error('depth precision changed');
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.bindRenderbuffer(gl.RENDERBUFFER,null);
 return qa90Resources={w,h,info,ms,res,colSamples,depthSamples};
}
function qa90Present(r){
 if(!qa90PresentProgram){
  const compile=(kind,src)=>{const sh=gl.createShader(kind);gl.shaderSource(sh,src);gl.compileShader(sh);if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(sh));return sh};
  const vs=compile(gl.VERTEX_SHADER,'#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}');
  const fs=compile(gl.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform sampler2D tex;out vec4 frag;void main(){frag=texelFetch(tex,ivec2(gl_FragCoord.xy),0);}');
  qa90PresentProgram=gl.createProgram();gl.attachShader(qa90PresentProgram,vs);gl.attachShader(qa90PresentProgram,fs);gl.linkProgram(qa90PresentProgram);if(!gl.getProgramParameter(qa90PresentProgram,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(qa90PresentProgram));
  gl.deleteShader(vs);gl.deleteShader(fs);qa90VAO=gl.createVertexArray();
 }
 const dith=gl.isEnabled(gl.DITHER),blend=gl.isEnabled(gl.BLEND),depth=gl.isEnabled(gl.DEPTH_TEST),cull=gl.isEnabled(gl.CULL_FACE),scissor=gl.isEnabled(gl.SCISSOR_TEST),mask=gl.getParameter(gl.DEPTH_WRITEMASK),active=gl.getParameter(gl.ACTIVE_TEXTURE),prior=gl.getParameter(gl.CURRENT_PROGRAM),vao=gl.getParameter(gl.VERTEX_ARRAY_BINDING);
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.viewport(0,0,r.w,r.h);gl.disable(gl.DEPTH_TEST);gl.depthMask(false);gl.disable(gl.BLEND);gl.disable(gl.CULL_FACE);gl.disable(gl.DITHER);gl.disable(gl.SCISSOR_TEST);
 gl.useProgram(qa90PresentProgram);gl.bindVertexArray(qa90VAO);gl.activeTexture(gl.TEXTURE0);const tex=gl.getParameter(gl.TEXTURE_BINDING_2D);gl.bindTexture(gl.TEXTURE_2D,r.res.texture);
 gl.uniform1i(gl.getUniformLocation(qa90PresentProgram,'tex'),0);gl.drawArrays(gl.TRIANGLES,0,3);
 gl.bindTexture(gl.TEXTURE_2D,tex);gl.activeTexture(active);gl.bindVertexArray(vao);gl.useProgram(prior||program);gl.depthMask(mask);
 for(const [k,x]of [[gl.DITHER,dith],[gl.BLEND,blend],[gl.DEPTH_TEST,depth],[gl.CULL_FACE,cull],[gl.SCISSOR_TEST,scissor]])x?gl.enable(k):gl.disable(k);
}
const qa90OrigRender=render;
render=function(){
 if(qa90Mode!=='msaa'||SOFTWARE||!(gl instanceof WebGL2RenderingContext)){qa90Stats={mode:'ordinary',info:qa90DefaultInfo()};return qa90OrigRender()}
 const info=qa90DefaultInfo(),pr=v572RenderScale(),w=Math.floor(canvas.clientWidth*pr),h=Math.floor(canvas.clientHeight*pr);
 if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
 const r=qa90Create(w,h,info);gl.bindFramebuffer(gl.FRAMEBUFFER,r.ms.f);
 try{
  qa90OrigRender();gl.bindFramebuffer(gl.READ_FRAMEBUFFER,r.ms.f);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,r.res.f);
  gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);
  const err=gl.getError();if(err)throw Error('MSAA resolve '+err);qa90Present(r);
  qa90Stats={mode:'msaa',info,samples:r.ms.samples,depth:r.ms.depthBits,colSamples:r.colSamples,depthSamples:r.depthSamples,w,h};
 }finally{gl.bindFramebuffer(gl.FRAMEBUFFER,null)}
};
window.__qa90={
 mode(m){if(!['ordinary','msaa'].includes(m))throw Error('mode');qa90Mode=m},
 moving(on){v572Moving=!!on},
 status(){return {stats:qa90Stats,info:qa90DefaultInfo(),moving:v572Moving,angle:settings.elev,backend:v73Renderer?.backend,reason:v73Renderer?.reason}},
 probe(){
  // Isolated 8x8 targets: does this actual browser permit copying color and
  // depth between equal multisample targets? Never use result as render proof.
  gl.bindFramebuffer(gl.FRAMEBUFFER,null);const info=qa90DefaultInfo(),vp=Array.from(gl.getParameter(gl.VIEWPORT)),cc=Array.from(gl.getParameter(gl.COLOR_CLEAR_VALUE)),cd=gl.getParameter(gl.DEPTH_CLEAR_VALUE);
  const a=qa90MakeMsaa(8,8,info),b=qa90MakeMsaa(8,8,info);let copyError=null,readError=null;
  try{
   gl.bindFramebuffer(gl.FRAMEBUFFER,a.f);gl.viewport(0,0,8,8);gl.clearColor(.125,.375,.625,1);gl.clearDepth(.3125);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
   gl.bindFramebuffer(gl.READ_FRAMEBUFFER,a.f);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,b.f);gl.blitFramebuffer(0,0,8,8,0,0,8,8,gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT,gl.NEAREST);copyError=gl.getError();
   if(!copyError){const t=qa90ResolveTarget(8,8);gl.bindFramebuffer(gl.READ_FRAMEBUFFER,b.f);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,t.f);gl.blitFramebuffer(0,0,8,8,0,0,8,8,gl.COLOR_BUFFER_BIT,gl.NEAREST);gl.bindFramebuffer(gl.FRAMEBUFFER,t.f);const p=new Uint8Array(4);gl.readPixels(2,2,1,1,gl.RGBA,gl.UNSIGNED_BYTE,p);readError=gl.getError();gl.deleteTexture(t.texture);gl.deleteFramebuffer(t.f);return {samples:info.samples,copyError,readError,pixel:Array.from(p)}}
   return {samples:info.samples,copyError,readError};
  }finally{gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.viewport(...vp);gl.clearColor(...cc);gl.clearDepth(cd);for(const t of [a,b]){gl.deleteRenderbuffer(t.col);gl.deleteRenderbuffer(t.depth);gl.deleteFramebuffer(t.f)}}
 }
};
